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
"""JSON document I/O and connection-table fields shared by CXON and KET."""

from json import dumps, loads
from math import isfinite
from os import PathLike

from ..ctfile._ctab import CtabAtom
from ..ctfile._errors import MalformedCtfile
from ..ctfile._sgroup import groups_for_write
from ...core import LogRecord, LOST, R_INDEX_MAX, SU_CIS_TRANS, WEDGE_EITHER
from ...core._core import element_symbols
from ...core.wedge import cis_trans_parity, wedges_for_write


class StructureJsonError(ValueError):
    """Base for errors reading structure JSON."""


class MalformedStructureJson(StructureJsonError):
    """Invalid JSON or a malformed structure record."""


class UnsupportedStructureJson(StructureJsonError):
    """A structure that the molecule and reaction readers cannot represent."""


_ELEMENTS = frozenset(element_symbols())
QUERY_ATOMS = frozenset(('A', 'AH', 'Q', 'QH', 'X', 'XH', 'M', 'MH'))


def load_document(source, format_name):
    if isinstance(source, PathLike):
        with open(source, 'rb') as stream:
            source = stream.read()
    elif hasattr(source, 'read'):
        source = source.read()
    if isinstance(source, dict):
        return source
    if not isinstance(source, (str, bytes, bytearray)):
        raise TypeError(f'{format_name} source must be JSON text, bytes, a dict, a path or an open stream')
    if isinstance(source, str):
        source = source.removeprefix('\ufeff')
    try:
        document = loads(source, parse_constant=_reject_constant)
    except (ValueError, RecursionError) as exc:
        raise MalformedStructureJson(f'{format_name}: {exc}') from exc
    return object_at(document, format_name)


def _reject_constant(value):
    raise ValueError(f'{value} is not a JSON number')


def dump_document(document, indent):
    separators = (',', ':') if indent is None else None
    return dumps(document, indent=indent, separators=separators, allow_nan=False)


def object_at(value, where):
    if not isinstance(value, dict):
        raise MalformedStructureJson(f'{where} must be an object')
    return value


def array_at(value, where):
    if not isinstance(value, list):
        raise MalformedStructureJson(f'{where} must be an array')
    return value


def string_at(value, where):
    if not isinstance(value, str):
        raise MalformedStructureJson(f'{where} must be a string')
    return value


def number_at(value, where):
    if type(value) not in (int, float):
        raise MalformedStructureJson(f'{where} must be a finite number')
    try:
        if isfinite(value):
            return float(value)
    except OverflowError:
        pass
    raise MalformedStructureJson(f'{where} must be a finite number')


def integer_at(value, where):
    if type(value) is int:
        return value
    if isinstance(value, float) and value.is_integer():
        return int(value)
    raise MalformedStructureJson(f'{where} must be an integer')


def read_atom(data, symbol, xyz, where):
    """Read the atom fields spelled the same way by both dialects."""
    if not symbol:
        raise MalformedStructureJson(f'{where}: atom symbol is empty')
    isotope = integer_at(data.get('isotope', 0), f'{where}.isotope')
    if symbol in ('D', 'T'):
        isotope, symbol = (2 if symbol == 'D' else 3), 'H'
    atom = CtabAtom(symbol if symbol in _ELEMENTS else 'R', *xyz)
    if symbol not in _ELEMENTS and symbol != '*':
        atom.label = symbol
    if 'alias' in data:
        atom.label = string_at(data['alias'], f'{where}.alias')
    atom.charge = integer_at(data.get('charge', 0), f'{where}.charge')
    atom.isotope = isotope
    atom.map_number = integer_at(data.get('mapping', 0), f'{where}.mapping')
    return atom


def r_index(text, where):
    if not text or not text.isascii() or not text.isdecimal() or len(text) > len(str(R_INDEX_MAX)):
        raise UnsupportedStructureJson(f'{where}: unsupported R-group index {text!r}')
    index = int(text)
    if not 1 <= index <= R_INDEX_MAX:
        raise UnsupportedStructureJson(f'{where}: unsupported R-group index {text!r}')
    return index


def build_molecule(ctab, log, ignore_stereo, has_locations):
    try:
        molecule, _, records = ctab.build(ignore_stereo=ignore_stereo)
    except (MalformedCtfile, OverflowError) as exc:
        raise MalformedStructureJson(str(exc)) from exc
    if has_locations and ctab.atoms and not any(a.x or a.y or a.z for a in ctab.atoms):
        # JSON can state the origin explicitly or omit the location.
        molecule.set_xy(molecule.atom_numbers[0], 0., 0.)
    log.extend(records)
    return molecule


def loss(log, dialect, field, message, atoms=()):
    log.append(LogRecord(f'{dialect}:{field}', atoms, message, LOST))


def atom_fields(atom, aliases):
    data = {}
    for key, value in (('charge', atom.charge), ('isotope', atom.isotope), ('mapping', atom.map_number)):
        if value:
            data[key] = value
    if atom.n in aliases:
        data['alias'] = aliases[atom.n].decode('utf8', 'surrogateescape')
    return data


def stereo_members(mol):
    """The atom that carries each enhanced stereo label."""
    return {
        member if isinstance(member, int) else mol.stereo_group_anchor_of(member): (kind, group)
        for (kind, group), members in groups_for_write(mol).items()
        for member in members
    }


def coordinates_and_wedges(mol, log, dialect):
    """Choose the coordinate set and express stereo in that drawing."""
    xyz = {}
    if mol.has_3d:
        xyz = {n: mol.xyz_of(n) for n in mol.atom_numbers}
        if mol.has_coordinates and any(mol.xy_of(n) != p[:2] for n, p in xyz.items()):
            loss(log, dialect, 'conformers-unwritten', 'the 2D drawing was written and the 3D conformers omitted')
            xyz = {}
        elif len(mol.conformers) > 1:
            loss(log, dialect, 'conformers-unwritten', 'only the first conformer was written')
    plane = {n: p[:2] for n, p in xyz.items()} if xyz and not mol.has_coordinates else None
    wedges, _ = wedges_for_write(mol, log, plane=plane)
    if not xyz and mol.has_coordinates:
        xyz = {n: (*mol.xy_of(n), 0.) for n in mol.atom_numbers}
    wedges = {(a, b): code for a, b, code in wedges}
    if xyz:
        _double_bond_wedges(mol, plane, wedges, log, dialect)
    return xyz, wedges


def _double_bond_wedges(mol, plane, wedges, log, dialect):
    for unit in mol.stereo_units():
        if unit['kind'] != SU_CIS_TRANS or not unit['stereogenic']:
            continue
        drawn = cis_trans_parity(mol, unit, plane=plane)
        stated = unit['parity']
        if drawn == stated:
            continue
        a, b = unit['owners']
        if stated:
            loss(log, dialect, 'double-bond-stereo-unwritten',
                 'the drawing does not express the stored double-bond configuration', (a, b))
        if drawn and b in mol.neighbors_of(a) and mol.order_of(a, b) == 2:
            wedges.pop((b, a), None)
            wedges[a, b] = WEDGE_EITHER
