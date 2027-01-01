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
"""ChemAxon Object Notation, https://docs.chemaxon.com/latest/formats_cxon-spec.html."""

from itertools import count
from math import isfinite

from ._common import (MalformedStructureJson, QUERY_ATOMS, UnsupportedStructureJson, array_at, atom_fields,
                      build_molecule, coordinates_and_wedges, dump_document, integer_at, load_document,
                      loss, number_at, object_at, r_index, read_atom, stereo_members, string_at)
from ..ctfile._ctab import Ctab, CtabBond
from ..ctfile._hydrogens import StatedChannels
from ...core import (MoleculeContainer, ReactionContainer, STEREO_ABS, STEREO_AND, STEREO_OR,
                     WEDGE_DOWN, WEDGE_EITHER, WEDGE_NONE, WEDGE_UP)
from ...core.wedge import wedge_in_file_order


_VERSION = '1.44.0'
_SCHEMA = f'https://chemaxon.com/schema/cxon/{_VERSION}/schema.json'
_ORDERS = {1: 'SINGLE', 2: 'DOUBLE', 3: 'TRIPLE', 4: 'AROMATIC', 8: 'COORDINATE'}
_WEDGES = {WEDGE_UP: 'UP', WEDGE_DOWN: 'DOWN', WEDGE_EITHER: 'UP_OR_DOWN'}
_BONDS = {name: (order, WEDGE_NONE) for order, name in _ORDERS.items()}
_BONDS.update({name: (1, code) for code, name in _WEDGES.items()})
_BONDS.update({'CIS_OR_TRANS': (2, WEDGE_EITHER), 'CIS_TRANS_OR_UNSPECIFIED': (2, WEDGE_EITHER)})
_STEREO = {STEREO_ABS: 'ABSOLUTE', STEREO_AND: 'AND', STEREO_OR: 'OR'}
_GROUPS = {name: kind for kind, name in _STEREO.items()}
_CHANNELS = StatedChannels('an `implicitHydrogenCount`', 'a `valence`')
_ROLES = ('reactants', 'agents', 'products')


def read_cxon(source, *, log=None, ignore_stereo=False):
    """Read a CXON document. Return one container for one record or a list of records."""
    out = [] if log is None else log
    doc = load_document(source, 'CXON')
    if not any(key in doc for key in ('molecules', 'reactions', 'markushStructures')):
        raise MalformedStructureJson('CXON document needs molecules, reactions or markushStructures')
    structures = []
    for key in ('molecules', 'reactions'):
        for item in array_at(doc.get(key, []), f'CXON {key}'):
            structures.append((key == 'reactions', object_at(item, f'CXON {key} entry')))
    for item in array_at(doc.get('markushStructures', []), 'CXON markushStructures'):
        item = object_at(item, 'CXON Markush structure')
        if item.get('definitions') or item.get('logic'):
            raise UnsupportedStructureJson('CXON Markush alternatives and logic cannot be represented')
        scaffold = object_at(item.get('scaffold'), 'CXON Markush scaffold')
        structures.append((any(role in scaffold for role in _ROLES), scaffold))

    notes = []
    title = string_at(doc.get('title', ''), 'CXON title')
    meta = dict(object_at(doc.get('properties', {}), 'CXON document properties'))
    if 'comment' in doc:
        meta.setdefault('comment', string_at(doc['comment'], 'CXON comment'))
    if len(structures) != 1 and (title or meta):
        loss(notes, 'cxon', 'document-metadata', 'document title and properties do not belong to a single record')
        title, meta = '', {}
    for key in ('attachedData', 'graphicalElectrons', 'graphicalObjects', 'calculationBoxes', 'highlight'):
        if doc.get(key):
            loss(notes, 'cxon', 'document-annotation', f'CXON {key} omitted')

    records = []
    for is_reaction, data in structures:
        if is_reaction:
            records.append(_read_reaction(data, out, ignore_stereo, title, meta))
        else:
            records.append(_read_molecule(data, out, ignore_stereo, title, meta))
    for record in records:
        if notes:
            record.log.absorb('read', notes)
    out.extend(notes)
    return records[0] if len(records) == 1 else records


def _read_reaction(data, out, ignore_stereo, title, meta):
    sides = {}
    for role in _ROLES:
        sides[role] = [_read_molecule(object_at(m, f'CXON {role} molecule'), out, ignore_stereo)
                       for m in array_at(data.get(role, []), f'CXON {role}')]
    direction = data.get('direction', 'FORWARD')
    if direction != 'FORWARD':
        meta = dict(meta, direction=string_at(direction, 'CXON reaction direction'))
    return ReactionContainer(**sides, title=title, meta=meta)


def _read_molecule(data, out, ignore_stereo, title='', meta=None):
    ctab = Ctab()
    ctab.channels = _CHANNELS
    ctab.title = title
    ctab.meta.update(meta or {})
    ctab.meta.update(object_at(data.get('properties', {}), 'CXON molecule properties'))
    if data.get('complexCoordinateBonds') or data.get('positionVariationBonds'):
        raise UnsupportedStructureJson('CXON multidentate or variable-attachment bonds cannot be represented')
    if data.get('groups'):
        loss(ctab.log, 'cxon', 'groups', 'CXON structural group annotations omitted')
    positions = {}
    has_locations = False
    for index, raw in enumerate(array_at(data.get('atoms'), 'CXON atoms')):
        where = f'CXON atom {index + 1}'
        raw = object_at(raw, where)
        ident = string_at(raw.get('id'), f'{where}.id')
        if ident in positions:
            raise MalformedStructureJson(f'{where}: duplicate atom id {ident!r}')
        positions[ident] = index
        symbol = string_at(raw.get('symbol'), f'{where}.symbol')
        if symbol in QUERY_ATOMS or raw.get('atomList') or raw.get('query') or raw.get('homology'):
            raise UnsupportedStructureJson(f'{where}: query atom cannot be represented')
        index_of_group = 0
        if raw.get('rGroupRef'):
            ref = string_at(raw['rGroupRef'], f'{where}.rGroupRef')
            index_of_group = r_index(ref.removeprefix('R'), where)
            if symbol in ('R#', '*', f'R{index_of_group}'):
                symbol = 'R'
        has_locations |= 'location' in raw
        xyz = _location(raw['location'], where) if 'location' in raw else (0., 0., 0.)
        atom = read_atom(raw, symbol, xyz, where)
        atom.r_index = index_of_group
        if 'implicitHydrogenCount' in raw:
            atom.stated_h = integer_at(raw['implicitHydrogenCount'], f'{where}.implicitHydrogenCount')
        if 'valence' in raw:
            atom.valence = integer_at(raw['valence'], f'{where}.valence')
        radical = string_at(raw.get('radical', 'NONE'), f'{where}.radical')
        atom.radical = radical != 'NONE'
        if radical not in ('NONE', 'MONOVALENT'):
            loss(ctab.log, 'cxon', 'radical', f'{where}: radical type {radical!r} reduced to a radical flag')
        ctab.atoms.append(atom)
        if 'stereo' in raw:
            _read_group(raw['stereo'], ctab, index, where)

    for index, raw in enumerate(array_at(data.get('bonds', []), 'CXON bonds'), 1):
        where = f'CXON bond {index}'
        raw = object_at(raw, where)
        name = string_at(raw.get('type'), f'{where}.type')
        if name not in _BONDS or raw.get('query'):
            raise UnsupportedStructureJson(f'{where}: bond type or query {name!r} cannot be represented')
        endpoints = [string_at(raw.get(key), f'{where}.{key}') for key in ('startAtom', 'endAtom')]
        try:
            a, b = (positions[n] for n in endpoints)
        except KeyError as exc:
            raise MalformedStructureJson(f'{where}: unknown atom {exc.args[0]!r}') from exc
        ctab.bonds.append(CtabBond(a, b, *_BONDS[name]))
    return build_molecule(ctab, out, ignore_stereo, has_locations)


def _location(value, where):
    location = object_at(value, f'{where}.location')
    return tuple(number_at(location.get(key, 0 if key == 'z' else None), f'{where}.location.{key}') for key in 'xyz')


def _read_group(value, ctab, index, where):
    stereo = object_at(value, f'{where}.stereo')
    if 'enhanced' not in stereo:
        return
    data = object_at(stereo['enhanced'], f'{where}.stereo.enhanced')
    label = string_at(data.get('type'), f'{where}.stereo.enhanced.type')
    kind = _GROUPS.get(label)
    if kind is None:
        loss(ctab.log, 'cxon', 'stereo-group', f'{where}: unknown stereo group type {label!r} omitted')
        return
    group = 0 if kind == STEREO_ABS else integer_at(data.get('group'), f'{where}.stereo.enhanced.group')
    ctab.groups[index] = (kind, group)


def write_cxon(data, *, log=None, indent=None):
    """Encode a molecule, a reaction, or a list or tuple of these as CXON JSON text."""
    records = data if isinstance(data, (list, tuple)) else (data,)
    if any(not isinstance(record, (MoleculeContainer, ReactionContainer)) for record in records):
        raise TypeError('write_cxon() requires molecules or reactions')
    out = [] if log is None else log
    doc = {'$schema': _SCHEMA, '$version': _VERSION, 'molecules': [], 'reactions': [], 'markushStructures': []}
    molecule_ids, atom_ids, bond_ids = count(1), count(1), count(1)
    for index, record in enumerate(records, 1):
        if isinstance(record, ReactionContainer):
            value = {'id': f'r{index}', 'direction': 'FORWARD'}
            has_rgroups = False
            for role in _ROLES:
                value[role] = []
                for molecule in getattr(record, role):
                    member, indexed = _write_molecule(molecule, molecule_ids, atom_ids, bond_ids, out)
                    value[role].append(member)
                    has_rgroups |= indexed
                    if molecule.title:
                        loss(out, 'cxon', 'title-unwritten', 'a CXON reaction molecule has no title field')
            meta = dict(record.meta)
            if meta.get('direction') in ('FORWARD', 'BACKWARD', 'EQUILIBRIUM'):
                value['direction'] = meta.pop('direction')
            if len(records) == 1:
                properties = _properties(meta, out)
                if properties:
                    doc['properties'] = properties
            elif meta:
                loss(out, 'cxon', 'properties-unwritten',
                     'a CXON reaction in a multi-record document has no properties field')
            key = 'reactions'
        else:
            value, has_rgroups = _write_molecule(record, molecule_ids, atom_ids, bond_ids, out)
            key = 'molecules'
        if has_rgroups:
            doc['markushStructures'].append({'id': f'rg{index}', 'scaffold': value, 'definitions': []})
        else:
            doc[key].append(value)
        if record.title:
            if len(records) == 1:
                doc['title'] = record.title
            else:
                loss(out, 'cxon', 'title-unwritten', 'CXON titles apply to the whole document')
    return dump_document(doc, indent)


def _properties(meta, log):
    data = {key: value for key, value in meta.items()
            if isinstance(key, str) and (type(value) in (str, int, bool)
                                         or isinstance(value, float) and isfinite(value))}
    if len(data) != len(meta):
        loss(log, 'cxon', 'properties-unwritten', 'CXON properties require string keys and scalar values')
    return data


def _write_molecule(mol, molecule_ids, atom_ids, bond_ids, log):
    data = {'id': f'm{next(molecule_ids)}', 'nature': 'PLAIN', 'atoms': [], 'bonds': [], 'groups': []}
    xyz, wedges = coordinates_and_wedges(mol, log, 'cxon')
    ids = {n: f'a{next(atom_ids)}' for n in mol.atom_numbers}
    groups = stereo_members(mol)
    aliases = mol.aliases
    has_rgroups = False
    for atom in mol.atoms():
        n = atom.n
        item = {'id': ids[n], 'symbol': 'R' if atom.is_r else atom.atomic_symbol}
        item.update(atom_fields(atom, aliases))
        if atom.r_index:
            has_rgroups = True
            item['rGroupRef'] = f'R{atom.r_index}'
        if atom.radical:
            item['radical'] = 'MONOVALENT'
        if atom.implicit_h is not None:
            item['implicitHydrogenCount'] = atom.implicit_h
        if n in xyz:
            item['location'] = dict(zip('xyz', xyz[n]))
        if n in groups:
            kind, group = groups[n]
            enhanced = {'type': _STEREO[kind]}
            if kind != STEREO_ABS:
                enhanced['group'] = group
            item['stereo'] = {'enhanced': enhanced}
        data['atoms'].append(item)
    for bond in mol.bonds():
        a, b, wedge = wedge_in_file_order(wedges, bond.n, bond.m)
        name = _ORDERS[bond.order]
        if bond.order == 1 and wedge in _WEDGES:
            name = _WEDGES[wedge]
        elif bond.order == 2 and wedge == WEDGE_EITHER:
            name = 'CIS_OR_TRANS'
        elif wedge:
            loss(log, 'cxon', 'wedge-unwritten', 'CXON cannot attach this wedge to a non-single bond', (a, b))
        if bond.order == 8 and mol.atom(a).is_metal and not mol.atom(b).is_metal:
            a, b = b, a
        data['bonds'].append({'id': f'b{next(bond_ids)}', 'type': name, 'startAtom': ids[a], 'endAtom': ids[b]})
    if any(bond['type'] in ('UP', 'DOWN') for bond in data['bonds']):
        data['chiralityInterpretation'] = 'ABSOLUTE'
    properties = _properties(mol.meta, log)
    if properties:
        data['properties'] = properties
    if mol.sgroups or mol.atom_cips() or mol.bond_cips():
        loss(log, 'cxon', 'annotations-unwritten', 'S-groups and stored CIP descriptors are omitted from CXON output')
    return data, has_rgroups
