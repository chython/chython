# -*- coding: utf-8 -*-
#
#  Copyright 2027 Ramil Nugmanov <nougmanoff@protonmail.com>
#  This file is part of chython.
#
#  chython is free software; you can redistribute it and/or modify
#  it under the terms of the GNU Lesser General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public License
#  along with this program; if not, see <https://www.gnu.org/licenses/>.
#
"""Ketcher KET documents as read and written by Indigo."""

from copy import deepcopy
from dataclasses import dataclass
from math import hypot, isfinite
from re import fullmatch

from ._common import (MalformedStructureJson, UnsupportedStructureJson, array_at, atom_fields,
                      build_molecule, coordinates_and_wedges, dump_document, integer_at, load_document, loss,
                      number_at, object_at, r_index, read_atom, stereo_members, string_at)
from ._ket_query import build_query, has_atom_query, has_bond_query
from ..ctfile._ctab import Ctab, CtabBond, v2000_bond_stereo, WEDGE_FROM_V2000
from ..ctfile._hydrogens import StatedChannels, ZERO_VALENCE
from ...core import (MoleculeContainer, QueryContainer, ReactionContainer, STEREO_ABS, STEREO_AND, STEREO_OR,
                     SU_TETRA, WEDGE_DOWN, WEDGE_EITHER, WEDGE_UP)
from ...core.wedge import wedge_in_file_order


_ORDERS = {1: 1, 2: 2, 3: 3, 4: 4, 9: 8, 10: 8}
_STEREO_PREFIX = {STEREO_AND: '&', STEREO_OR: 'or'}
_CHANNELS = StatedChannels('an `implicitHCount`', 'an `explicitValence`', prefer_explicit_valence=True)
_ATOM_CIP = frozenset(('R', 'S', 'r', 's', 'M', 'P', 'm', 'p'))
_BOND_CIP = frozenset(('E', 'Z', 'M', 'P'))


@dataclass(frozen=True)
class KetReactionQuery:
    """The mapped query fragments in each role of a KET reaction."""

    reactants: tuple[QueryContainer, ...]
    agents: tuple[QueryContainer, ...]
    products: tuple[QueryContainer, ...]


class KetDocument:
    """A KET sketch that can be exported with its query and R-group fields intact."""

    __slots__ = ('_data', '_molecules', '_arrow', '_r_groups', '_notes', '_ignore_stereo')

    def __init__(self, source, *, ignore_stereo=False):
        self._data = deepcopy(load_document(source, 'KET'))
        self._molecules, self._arrow, self._r_groups, self._notes = _read_canvas(self._data)
        self._ignore_stereo = ignore_stereo
        for node in self._molecules:
            _graph(node)
        for group in self._r_groups:
            if 'atoms' in group:
                _graph(group)
            for fragment in array_at(group.get('fragments', []), 'KET R-group fragments'):
                _graph(object_at(fragment, 'KET R-group fragment'))
        if self._arrow is not None:
            _reaction_sides(self._molecules, self._arrow)

    @property
    def data(self):
        """Return a detached dict suitable for Ketcher or for editing as JSON."""
        return deepcopy(self._data)

    @property
    def r_groups(self):
        """Copies of the R-group definition nodes, in canvas order."""
        return deepcopy(tuple(self._r_groups))

    def scaffold(self, *, log=None):
        """Read the structures on the canvas with R sites as molecule markers."""
        out = [] if log is None else log
        notes = self._notes.copy()
        if self._r_groups:
            loss(notes, 'ket', 'rgroup-definitions', 'KET R-group definitions omitted from the scaffold')
        return _read_structure(self._molecules, self._arrow, out, self._ignore_stereo, notes)

    def as_query(self):
        """Compile a molecule query or the participant queries of a single-arrow reaction."""
        if self._r_groups or any(_has_attachment_data(node) for node in self._molecules):
            raise UnsupportedStructureJson('KET R-group definitions and attachments require Markush matching')
        if self._arrow is None:
            return build_query((_graph(node) for node in self._molecules), self._ignore_stereo)
        roles = _reaction_sides(self._molecules, self._arrow)
        return KetReactionQuery(*(tuple(build_query([_graph(node)], self._ignore_stereo) for node in side)
                                  for side in roles))


def read_ket(source, *, log=None, ignore_stereo=False, as_document=False):
    """Read KET as a molecule, a reaction, or a document with query or R-group data."""
    doc = load_document(source, 'KET')
    if as_document:
        return KetDocument(doc, ignore_stereo=ignore_stereo)
    nodes, arrow, groups, notes = _read_canvas(doc)
    if groups or any(_needs_document(node) for node in nodes):
        return KetDocument(doc, ignore_stereo=ignore_stereo)
    return _read_structure(nodes, arrow, [] if log is None else log, ignore_stereo, notes)


def _read_canvas(doc):
    root = object_at(doc.get('root'), 'KET root')
    if root.get('connections'):
        raise UnsupportedStructureJson('KET connections between nodes cannot be represented')
    nodes, arrow, groups, notes, references = [], None, [], [], set()
    has_reaction_data = False
    for index, node in enumerate(array_at(root.get('nodes'), 'KET root.nodes')):
        where = f'KET node {index}'
        node = object_at(node, where)
        if '$ref' in node:
            name = string_at(node['$ref'], f'{where} reference')
            if name in references:
                raise MalformedStructureJson(f'{where}: duplicate node reference {name!r}')
            references.add(name)
            node = object_at(doc.get(name), f'KET referenced node {name!r}')
        kind = string_at(node.get('type'), f'{where} type')
        if kind == 'molecule':
            nodes.append(node)
        elif kind == 'arrow':
            if arrow is not None:
                raise UnsupportedStructureJson('KET documents with multiple reaction arrows cannot be represented')
            arrow = node
        elif kind == 'reaction':
            has_reaction_data = True
        elif kind in ('multi-tailed-arrow', 'multitail-arrow', 'monomer', 'ambiguousMonomer'):
            raise UnsupportedStructureJson(f'KET node type {kind!r} cannot be represented')
        elif kind == 'rgroup':
            groups.append(node)
        elif kind != 'plus':
            loss(notes, 'ket', 'document-annotation', f'KET node type {kind!r} omitted')

    if arrow is None and has_reaction_data:
        raise UnsupportedStructureJson('KET reaction has no arrow to locate its participants')
    return nodes, arrow, groups, notes


def _needs_document(node):
    return (_has_attachment_data(node)
            or any(has_atom_query(atom) for atom in node['atoms'])
            or any(has_bond_query(bond) or bond.get('type') == 10 for bond in _bonds(node)))


def _bonds(node):
    return (object_at(bond, f'KET bond {index}')
            for index, bond in enumerate(array_at(node.get('bonds', []), 'KET bonds')))


def _has_attachment_data(node):
    if node.get('attachmentGroups'):
        return True
    for index, raw in enumerate(array_at(node.get('atoms'), 'KET atoms')):
        where = f'KET atom {index}'
        atom = object_at(raw, where)
        if atom.get('attachmentOrder') or atom.get('attachmentPoints'):
            return True
        if atom.get('type') == 'rg-label' and len(_r_refs(atom, where)) > 1:
            return True
    return False


def _read_structure(nodes, arrow, out, ignore_stereo, notes):
    if arrow is None:
        result = _read_molecules(nodes, out, ignore_stereo)
    else:
        reactants, agents, products = (
            [_read_molecules([node], out, ignore_stereo) for node in side]
            for side in _reaction_sides(nodes, arrow)
        )
        if arrow['data'].get('mode', 'open-angle') not in ('open-angle', 'filled-triangle', 'filled-bow'):
            loss(notes, 'ket', 'arrow-mode', 'KET arrow style omitted after determining reaction roles')
        result = ReactionContainer(reactants, products, agents)
    if notes:
        result.log.absorb('read', notes)
        out.extend(notes)
    return result


def _reaction_sides(nodes, arrow):
    data = object_at(arrow.get('data'), 'KET arrow data')
    positions = array_at(data.get('pos'), 'KET arrow positions')
    if len(positions) != 2:
        raise MalformedStructureJson('KET arrow requires a tail and a head')
    tail, head = [tuple(number_at(p.get(k), f'KET arrow {k}') for k in 'xy')
                  for p in (object_at(p, 'KET arrow position') for p in positions)]
    if data.get('mode') == 'retrosynthetic':
        tail, head = head, tail
    dx, dy = head[0] - tail[0], head[1] - tail[1]
    length = hypot(dx, dy)
    if not length or not isfinite(length):
        raise MalformedStructureJson('KET reaction arrow must have finite, nonzero length')
    ux, uy = dx / length, dy / length
    reactants, agents, products = [], [], []
    for node in nodes:
        atoms = array_at(node.get('atoms'), 'KET atoms')
        if not atoms or not all(isinstance(atom, dict) and atom.get('location') for atom in atoms):
            raise MalformedStructureJson('KET reaction molecules require coordinates on all atoms')
        offsets = [(x - tail[0]) * ux + (y - tail[1]) * uy
                   for x, y, _ in (_location(a['location'], 'KET reaction atom') for a in atoms)]
        position = (min(offsets) + max(offsets)) / 2
        if position <= 0:
            reactants.append(node)
        elif position >= length:
            products.append(node)
        else:
            agents.append(node)
    return reactants, agents, products


def _graph(node):
    atoms = []
    for index, atom in enumerate(array_at(node.get('atoms'), 'KET atoms')):
        where = f'KET atom {index}'
        atom = object_at(atom, where)
        if atom.get('type') == 'rg-label':
            _r_refs(atom, where)
        atoms.append(atom)
    bonds = []
    for index, data in enumerate(_bonds(node)):
        where = f'KET bond {index}'
        refs = array_at(data.get('atoms'), f'{where}.atoms')
        if len(refs) != 2:
            raise MalformedStructureJson(f'{where}: expected two atom indices')
        a, b = (integer_at(n, f'{where} atom index') for n in refs)
        if not (0 <= a < len(atoms) and 0 <= b < len(atoms)):
            raise MalformedStructureJson(f'{where}: atom index outside the molecule')
        bonds.append((a, b, data))
    return atoms, bonds


def _read_molecules(nodes, out, ignore_stereo):
    ctab = Ctab()
    ctab.channels = _CHANNELS
    atom_cip, bond_cip = {}, {}
    has_locations = False
    for node in nodes:
        if node.get('attachmentGroups'):
            loss(ctab.log, 'ket', 'attachment-groups', 'KET attachment groups omitted from the scaffold')
        if node.get('sgroups'):
            loss(ctab.log, 'ket', 'groups', 'KET structural group annotations omitted')
        atoms, bonds = _graph(node)
        offset = len(ctab.atoms)
        for index, data in enumerate(atoms):
            where = f'KET atom {index}'
            has_locations |= bool(data.get('location'))
            ctab.atoms.append(_read_atom(data, where, ctab.log))
            if 'stereoLabel' in data:
                group = _read_group(data['stereoLabel'], ctab.log, where)
                if group is not None:
                    ctab.groups[offset + index] = group
            if 'cip' in data:
                atom_cip[offset + index] = _read_cip(data['cip'], _ATOM_CIP, ctab.log, where)
        for index, (a, b, data) in enumerate(bonds):
            where = f'KET bond {index}'
            bond = _read_bond(data, offset + a, offset + b, where, ctab.log)
            ctab.bonds.append(bond)
            if 'cip' in data:
                bond_cip[tuple(sorted((bond.a, bond.b)))] = _read_cip(data['cip'], _BOND_CIP, ctab.log, where)
        _read_properties(node, ctab)
    molecule = build_molecule(ctab, out, ignore_stereo, has_locations)
    if not ignore_stereo and (atom_cip or bond_cip):
        numbers = molecule.atom_numbers
        with molecule.edit():
            for pos, cip in atom_cip.items():
                if cip is not None:
                    molecule.set_atom_cip(numbers[pos], cip)
            for (a, b), cip in bond_cip.items():
                if cip is not None and a != b:
                    molecule.set_bond_cip(numbers[a], numbers[b], cip)
    return molecule


def _read_atom(data, where, log):
    if has_atom_query(data):
        raise UnsupportedStructureJson(f'{where}: query properties cannot be represented')
    atom_type = data.get('type')
    index = 0
    if atom_type == 'rg-label':
        refs = _r_refs(data, where)
        if len(refs) == 1:
            index = r_index(refs[0][3:], where)
        elif refs:
            loss(log, 'ket', 'rgroup-site', f'{where}: multiple R-group indices omitted from the scaffold')
        label = 'R'
    elif atom_type in (None, 'atom'):
        label = string_at(data.get('label'), f'{where}.label')
        numbered = fullmatch(r'R([1-9][0-9]*)', label)
        if numbered:
            index = r_index(numbered[1], where)
            label = 'R'
    else:
        raise UnsupportedStructureJson(f'{where}: atom type {atom_type!r} cannot be represented')
    if data.get('attachmentOrder') or data.get('attachmentPoints'):
        loss(log, 'ket', 'attachment-points', f'{where}: R-group attachment data omitted from the scaffold')
    xyz = _location(data['location'], where) if 'location' in data else (0., 0., 0.)
    if label == 'H+':
        data = {**data, 'charge': integer_at(data.get('charge', 0), f'{where}.charge') or 1}
        label = 'H'
    atom = read_atom(data, 'R' if label == 'R#' else label, xyz, where)
    atom.r_index = index
    if 'implicitHCount' in data:
        atom.stated_h = integer_at(data['implicitHCount'], f'{where}.implicitHCount')
    if 'explicitValence' in data:
        valence = integer_at(data['explicitValence'], f'{where}.explicitValence')
        if 0 <= valence <= ZERO_VALENCE:
            atom.valence = 0 if valence == ZERO_VALENCE else valence
        elif valence != -1:
            loss(log, 'ket', 'explicit-valence', f'{where}: explicit valence {valence} omitted')
    radical = integer_at(data.get('radical', 0), f'{where}.radical')
    atom.radical = radical != 0
    if radical not in (0, 2):
        loss(log, 'ket', 'radical', f'{where}: radical code {radical} reduced to a radical flag')
    return atom


def _r_refs(data, where):
    refs = array_at(data.get('$refs', []), f'{where}.$refs')
    for raw in refs:
        ref = string_at(raw, f'{where} R-group reference')
        if not fullmatch(r'rg-0*[1-9][0-9]*', ref):
            raise MalformedStructureJson(f'{where}: invalid R-group reference {ref!r}')
    return refs


def _read_bond(data, a, b, where, log):
    if has_bond_query(data):
        raise UnsupportedStructureJson(f'{where}: query bond cannot be represented')
    code = integer_at(data.get('type'), f'{where}.type')
    if code not in _ORDERS:
        raise UnsupportedStructureJson(f'{where}: bond type {code} cannot be represented')
    if code == 10:
        loss(log, 'ket', 'hydrogen-bond', f'{where}: hydrogen bond stored as a non-covalent contact')
    order = _ORDERS[code]
    stereo = integer_at(data.get('stereo', 0), f'{where}.stereo')
    wedge = WEDGE_EITHER if stereo == 3 and order == 2 else WEDGE_FROM_V2000.get(stereo, 0)
    if not wedge and stereo:
        loss(log, 'ket', 'wedge', f'{where}: stereo code {stereo} omitted')
    return CtabBond(a, b, order, wedge)


def _location(data, where):
    values = array_at(data, f'{where}.location')
    if not values:
        return 0., 0., 0.
    if len(values) != 3:
        raise MalformedStructureJson(f'{where}.location must hold x, y and z')
    return tuple(number_at(value, f'{where}.location') for value in values)


def _read_group(value, log, where):
    text = string_at(value, f'{where}.stereoLabel')
    if text == 'abs':
        return STEREO_ABS, 0
    match = fullmatch(r'(&|or)([1-9][0-9]{0,2})', text)
    if match is not None:
        prefix, number = match.groups()
        return (STEREO_AND if prefix == '&' else STEREO_OR), int(number)
    loss(log, 'ket', 'stereo-group', f'{where}: stereo label {text!r} omitted')


def _read_cip(value, allowed, log, where):
    text = string_at(value, f'{where}.cip')
    if text in allowed:
        return text
    loss(log, 'ket', 'cip', f'{where}: CIP descriptor {text!r} omitted')


def _read_properties(node, ctab):
    for item in array_at(node.get('properties', []), 'KET molecule properties'):
        item = object_at(item, 'KET molecule property')
        key = string_at(item.get('key'), 'KET property key')
        value = string_at(item.get('value'), 'KET property value')
        if ctab.meta.setdefault(key, value) != value:
            loss(ctab.log, 'ket', 'property-conflict', f'KET property {key!r} has multiple values across fragments')


def write_ket(data, *, log=None, indent=None):
    """Encode a molecule, single-arrow reaction or KET document as JSON text."""
    if isinstance(data, KetDocument):
        return dump_document(data._data, indent)
    out = [] if log is None else log
    nodes = []
    doc = {'root': {'nodes': nodes}}
    if isinstance(data, MoleculeContainer):
        _add_molecule(doc, nodes, _write_molecule(data, out))
    elif isinstance(data, ReactionContainer):
        _write_reaction(data, doc, nodes, out)
    else:
        raise TypeError('write_ket() requires a molecule, reaction, or KetDocument')
    return dump_document(doc, indent)


def _add_molecule(doc, nodes, molecule):
    ident = f'mol{len(doc) - 1}'
    doc[ident] = molecule
    nodes.append({'$ref': ident})


def _write_reaction(reaction, doc, nodes, log):
    roles = []
    for molecules in (reaction.reactants, reaction.agents, reaction.products):
        side = []
        for molecule in molecules:
            if not molecule:
                loss(log, 'ket', 'empty-participant', 'empty molecule omitted from the KET reaction')
                continue
            if not (molecule.has_coordinates or molecule.has_3d) and molecule.atom_count > 1:
                loss(log, 'ket', 'no-coordinates', 'a reaction molecule has no coordinates and is placed as a point')
            data = _write_molecule(molecule, log)
            side.append(data)
            _add_molecule(doc, nodes, data)
        roles.append(side)
    reactants, agents, products = roles
    tail = _place_side(reactants, 0., 0., nodes)
    agents_end = _place_side(agents, tail + 1.5, 1., nodes, add_pluses=False)
    head = max(tail + 3., agents_end)
    _place_side(products, head + 1.5, 0., nodes)
    nodes.append({'type': 'arrow', 'data': {'mode': 'open-angle',
                                           'pos': [{'x': x, 'y': 0., 'z': 0.} for x in (tail, head)]}})
    if reaction.title or reaction.meta:
        loss(log, 'ket', 'reaction-metadata-unwritten', 'KET reaction title and properties omitted')


def _place_side(molecules, start, y, nodes, add_pluses=True):
    gap = 1.5
    for index, molecule in enumerate(molecules):
        atoms = molecule['atoms']
        xyz = [atom.get('location', (0., 0., 0.)) for atom in atoms]
        xs, ys, _ = zip(*xyz)
        dx = start - min(xs)
        baseline = min(ys) if y else (min(ys) + max(ys)) / 2
        dy = y - baseline
        for atom, (x, original_y, z) in zip(atoms, xyz):
            atom['location'] = [x + dx, original_y + dy, z]
        end = max(xs) + dx
        if add_pluses and index + 1 < len(molecules):
            nodes.append({'type': 'plus', 'location': [end + gap / 2, y, 0.]})
        start = end + gap
    return start


def _write_molecule(mol, log):
    xyz, wedges = coordinates_and_wedges(mol, log, 'ket')
    aliases = mol.aliases
    groups = stereo_members(mol)
    if groups:
        _check_stereo_labels(mol, xyz, wedges, groups, log)
    positions = {n: i for i, n in enumerate(mol.atom_numbers)}
    atoms = []
    for atom in mol.atoms():
        n = atom.n
        if atom.r_index:
            data = {'type': 'rg-label', '$refs': [f'rg-{atom.r_index}']}
        else:
            data = {'label': 'R#' if atom.is_r else atom.atomic_symbol}
        data.update(atom_fields(atom, aliases))
        if atom.radical:
            data['radical'] = 2
        if atom.implicit_h is not None:
            data['implicitHCount'] = atom.implicit_h
        if n in xyz:
            data['location'] = list(xyz[n])
        if n in groups:
            kind, group = groups[n]
            data['stereoLabel'] = 'abs' if kind == STEREO_ABS else f'{_STEREO_PREFIX[kind]}{group}'
        cip = mol.atom_cip_of(n)
        if cip:
            data['cip'] = cip
        atoms.append(data)
    bonds = []
    for bond in mol.bonds():
        a, b, wedge = wedge_in_file_order(wedges, bond.n, bond.m)
        order = 9 if bond.order == 8 else bond.order
        data = {'type': order, 'atoms': [positions[a], positions[b]]}
        if wedge:
            data['stereo'] = v2000_bond_stereo(bond.order, wedge)
        cip = mol.bond_cip_of(a, b)
        if cip:
            data['cip'] = cip
        bonds.append(data)
    result = {'type': 'molecule', 'atoms': atoms, 'bonds': bonds}
    properties = [{'key': k, 'value': v} for k, v in mol.meta.items()
                  if isinstance(k, str) and isinstance(v, str)]
    if properties:
        result['properties'] = properties
    if len(properties) != len(mol.meta):
        loss(log, 'ket', 'properties-unwritten', 'KET properties require string keys and values')
    if mol.title or mol.sgroups:
        loss(log, 'ket', 'annotations-unwritten', 'molecule titles and S-groups are omitted from KET output')
    return result


def _check_stereo_labels(mol, xyz, wedges, groups, log):
    # Indigo requires a stereo label to accompany a configured tetrahedral center.
    wedged = {a for (a, _), code in wedges.items() if code in (WEDGE_UP, WEDGE_DOWN)}
    solid = any(z for _, _, z in xyz.values())
    for n in tuple(groups):
        unit = mol.unit_of(n)
        if unit is not None and unit['kind'] == SU_TETRA and unit['stereogenic'] and (solid or n in wedged):
            continue
        del groups[n]
        loss(log, 'ket', 'stereo-group-unwritten',
             f'atom {n}: a KET stereo label requires a configured tetrahedral drawing', (n,))
