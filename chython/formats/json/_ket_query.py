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
"""Compile the KET constraints that the native query engine can express."""

from functools import partial
from re import compile as regex, fullmatch

from ._common import MalformedStructureJson, UnsupportedStructureJson, array_at, integer_at, object_at, string_at
from ...core import QueryContainer
from ...core._core import element_symbols, mdl_isotope_table


_ATOMIC_NUMBERS = {symbol: i for i, symbol in enumerate(element_symbols()) if i}
_ISOTOPES = mdl_isotope_table()
_HALOGENS = ('F', 'Cl', 'Br', 'I', 'At')
_NONMETALS = ('C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Se', 'Br', 'I', 'At', 'He', 'Ne', 'Ar', 'Kr', 'Xe', 'Rn')
_GENERIC = {
    '*': ((), False), 'AH': ((), False), 'A': (('H',), True),
    'Q': (('C', 'H'), True), 'QH': (('C',), True),
    'X': (_HALOGENS, False), 'XH': ((*_HALOGENS, 'H'), False),
    'M': ((*_NONMETALS, 'H'), True), 'MH': (_NONMETALS, True),
}
_MARKUSH = frozenset('G GH G* GH* ACY ACH ABC ABH AYL AYH ALK ALH AEL AEH AHC AHH AOX AOH '
                     'CYC CYH CXX CXH CBC CBH ARY ARH CAL CAH CEL CEH CHC CHH HAR HAH Pol'.split())
_QUERY_LABELS = frozenset(_GENERIC) | _MARKUSH
_ISOTOPIC_H = {'D': 2, 'T': 3}
_QUERY_COUNTS = ('hCount', 'substitutionCount', 'ringBondCount')
_ALTERNATIVES = {5: (1, 2), 6: (1, 4), 7: (2, 4)}
_BOND_PRIMITIVES = {
    1: ('bond_order', 1), 2: ('bond_order', 2), 3: ('bond_order', 3), 4: ('bond_aromatic', 0),
    9: ('bond_order', 8),
}
_CUSTOM_BOND = {'-': _BOND_PRIMITIVES[1], '=': _BOND_PRIMITIVES[2], '#': _BOND_PRIMITIVES[3],
                ':': _BOND_PRIMITIVES[4], '@': ('bond_ring', 0), '~': ('any', 0)}
_BOND_TOKEN = regex(r'!?[-=#:~@]')
_SYMBOLS = '|'.join(sorted(_ATOMIC_NUMBERS, key=len, reverse=True))
_ATOM_TOKEN = regex(rf'!?(?:#[0-9]+|[DHr][0-9]+|R[0-9]+|[+-](?:[0-9]+|[+-]*)|'
                    rf'(?:[0-9]+)?(?:{_SYMBOLS}|as|se|te|si|[abcnops])|[AR*])')


def has_atom_query(atom):
    label = atom.get('label')
    return (atom.get('type') == 'atom-list' or (isinstance(label, str) and label in _QUERY_LABELS)
            or atom.get('queryProperties') or atom.get('unsaturatedAtom')
            or any(field in atom for field in _QUERY_COUNTS)
            or atom.get('exactChangeFlag') or atom.get('invRet') or atom.get('stereoParity'))


def has_bond_query(bond):
    return ('customQuery' in bond or bond.get('topology') or bond.get('center')
            or bond.get('type') in (5, 6, 7, 8))


def build_query(graphs, ignore_stereo):
    query = QueryContainer()
    try:
        with query.edit():
            for atoms, bonds in graphs:
                degrees = [0] * len(atoms)
                hydrogens = [0] * len(atoms)
                drawn_h = [_drawn_hydrogen(atom) for atom in atoms]
                edges = set()
                for index, (a, b, _) in enumerate(bonds):
                    edge = min(a, b), max(a, b)
                    if a == b or edge in edges:
                        raise MalformedStructureJson(f'KET bond {index}: a query bond must connect distinct atoms once')
                    edges.add(edge)
                    degrees[a] += 1
                    degrees[b] += 1
                    hydrogens[a] += drawn_h[b]
                    hydrogens[b] += drawn_h[a]
                numbers = [query.add_atom() for _ in atoms]
                for index, (n, atom) in enumerate(zip(numbers, atoms)):
                    where = f'KET atom {index}'
                    _journal(_atom_expression(atom, degrees[index], hydrogens[index], where, ignore_stereo),
                             partial(query.atom_primitive, n), partial(query.atom_operator, n))
                    if 'mapping' in atom:
                        query.set_map_number(n, integer_at(atom['mapping'], f'{where}.mapping'))
                for index, (a, b, bond) in enumerate(bonds):
                    n, m = numbers[a], numbers[b]
                    query.add_bond(n, m)
                    _journal(_bond_expression(bond, f'KET bond {index}', ignore_stereo),
                             partial(query.bond_primitive, n, m), partial(query.bond_operator, n, m))
        query.atom_count_sealed()
    except (MalformedStructureJson, UnsupportedStructureJson):
        raise
    except (ValueError, OverflowError) as exc:
        raise UnsupportedStructureJson(f'KET query cannot be compiled: {exc}') from exc
    return query


def _journal(clauses, primitive, operator):
    # A clause is an OR of alternatives. Each alternative is an AND of primitives.
    for i, alternatives in enumerate(clauses):
        if i:
            operator('and_low')
        for j, terms in enumerate(alternatives):
            if j:
                operator('or')
            for k, term in enumerate(terms):
                if k:
                    operator('and_high')
                primitive(*term)


def _all(*primitives):
    return (primitives,)


def _either(primitives):
    return tuple((primitive,) for primitive in primitives)


def _element(symbol, where):
    if symbol not in _ATOMIC_NUMBERS:
        raise UnsupportedStructureJson(f'{where}: query atom {symbol!r} cannot be matched natively')
    return _ATOMIC_NUMBERS[symbol]


def _element_list(elements, negated, where):
    primitives = tuple(('element', _element(symbol, where), negated) for symbol in elements)
    return _all(*primitives) if negated else _either(primitives)


def _isotope(element, mass, where):
    if not 1 <= element <= 118 or not -8 < mass - _ISOTOPES[element] < 8:
        raise UnsupportedStructureJson(f'{where}: isotope {mass} exceeds the native query range')
    return 'isotope', mass


def _drawn_hydrogen(atom):
    if object_at(atom.get('queryProperties', {}), 'KET queryProperties').get('customQuery'):
        return False
    if atom.get('type') == 'atom-list':
        return atom.get('elements') == ['H'] and not atom.get('notList')
    return atom.get('label') in ('H', 'D', 'T', 'H+')


def _atom_expression(atom, degree, hydrogens, where, ignore_stereo):
    properties = object_at(atom.get('queryProperties', {}), f'{where}.queryProperties')
    if atom.get('type') == 'rg-label' or atom.get('label') in ('R', 'R#'):
        raise UnsupportedStructureJson(f'{where}: R-group sites require Markush matching')
    if atom.get('invRet') or atom.get('exactChangeFlag'):
        raise UnsupportedStructureJson(f'{where}: reaction atom change constraints require reaction matching')
    if not ignore_stereo and (atom.get('stereoLabel') or atom.get('stereoParity')):
        raise UnsupportedStructureJson(f'{where}: drawn query stereo cannot be matched natively')

    if 'customQuery' in properties:
        clauses = _parse_custom(properties['customQuery'], _ATOM_TOKEN, _custom_atom, where, bracketed=True)
    else:
        clauses = _structured_atom(atom, degree, where)
        clauses.extend(_query_properties(properties, where, ignore_stereo))

    # H0 excludes hydrogens beyond those drawn. H1 and up set a minimum above the drawn count.
    h_count = integer_at(atom.get('hCount', 0), f'{where}.hCount')
    if h_count == 1:
        clauses.append(_all(('total_h', _bounded(hydrogens, 0, 4, where, 'drawn hydrogen count'))))
    elif h_count > 1:
        minimum = _bounded(hydrogens + h_count - 1, 1, 5, where, 'minimum hydrogen count')
        clauses.append(_all(*(('total_h', count, True) for count in range(minimum))))
    elif h_count < 0:
        raise MalformedStructureJson(f'{where}: invalid hCount {h_count}')
    return clauses


def _structured_atom(atom, degree, where):
    atom_type = atom.get('type')
    charge = integer_at(atom.get('charge', 0), f'{where}.charge')
    radical = integer_at(atom.get('radical', 0), f'{where}.radical')
    isotope = integer_at(atom.get('isotope', 0), f'{where}.isotope')
    element = 0
    if atom_type == 'atom-list':
        elements = [string_at(symbol, f'{where} element')
                    for symbol in array_at(atom.get('elements'), f'{where}.elements')]
        if not elements:
            raise MalformedStructureJson(f'{where}: empty atom list')
        negated = atom.get('notList', False)
        if type(negated) is not bool:
            raise MalformedStructureJson(f'{where}.notList must be a boolean')
        if len(set(elements)) == 1 and not negated:
            element = _element(elements[0], where)
        clauses = [_element_list(elements, negated, where)]
    elif atom_type in (None, 'atom'):
        symbol = string_at(atom.get('label'), f'{where}.label')
        if symbol in _GENERIC:
            elements, negated = _GENERIC[symbol]
            clauses = [_element_list(elements, negated, where) if elements else _all(('any',))]
        else:
            if symbol == 'H+':
                symbol, charge = 'H', charge or 1
            if symbol in _ISOTOPIC_H:
                isotope, symbol = _ISOTOPIC_H[symbol], 'H'
            element = _element(symbol, where)
            clauses = [_all(('element', element))]
    else:
        raise UnsupportedStructureJson(f'{where}: atom type {atom_type!r} cannot be matched natively')

    if isotope:
        clauses.append(_all(_isotope(element, isotope, where)))
    if charge:
        clauses.append(_all(('charge', _bounded(charge, -4, 8, where, 'charge'))))
    else:
        clauses.append(_all(('any_charge',)))
    if radical not in (0, 2):
        raise UnsupportedStructureJson(f'{where}: radical code {radical} cannot be matched natively')
    clauses.append(_all(('radical',)) if radical else _either((('radical',), ('radical', 0, True))))
    return clauses + list(_atom_counts(atom, degree, where))


def _atom_counts(atom, degree, where):
    if 'implicitHCount' in atom:
        raise UnsupportedStructureJson(f'{where}: an exact implicit hydrogen count cannot be matched natively')
    if integer_at(atom.get('explicitValence', -1), f'{where}.explicitValence') not in (-1, 0):
        raise UnsupportedStructureJson(f'{where}: explicit valence cannot be matched natively')
    substitution = integer_at(atom.get('substitutionCount', 0), f'{where}.substitutionCount')
    if substitution:
        count = degree if substitution == -2 else 0 if substitution == -1 else substitution
        yield _all(('degree', _bounded(count, 0, 6, where, 'substitution count')))
    ring_bonds = integer_at(atom.get('ringBondCount', 0), f'{where}.ringBondCount')
    if ring_bonds == -1:
        yield _all(('ring_count', 0))
    elif ring_bonds:
        raise UnsupportedStructureJson(f'{where}: a ring bond count cannot be matched natively')
    if atom.get('unsaturatedAtom'):
        yield _all(('hybridization', 1, True))


def _query_properties(properties, where, ignore_stereo):
    for field, value in properties.items():
        if field == 'aromaticity' and value in ('aromatic', 'aliphatic'):
            yield _all(('hybridization', 4, value == 'aliphatic'))
        elif field == 'ringMembership' and integer_at(value, f'{where}.{field}') == 0:
            yield _all(('ring_count', 0))
        elif field == 'ringSize':
            yield _all(*_smallest_ring(integer_at(value, f'{where}.{field}'), where))
        elif field != 'chirality' or not ignore_stereo:
            raise UnsupportedStructureJson(f'{where}: query property {field!r} cannot be matched natively')


def _smallest_ring(size, where):
    if size == 0:
        return (('ring_count', 0),)
    _bounded(size, 3, 24, where, 'smallest ring size')
    return (('ring_size', size), *(('ring_size', n, True) for n in range(3, size)))


def _bounded(value, lo, hi, where, field):
    if not lo <= value <= hi:
        raise UnsupportedStructureJson(f'{where}: {field} {value} exceeds the native query range {lo}..{hi}')
    return value


def _bond_expression(bond, where, ignore_stereo):
    if not ignore_stereo and bond.get('stereo') not in (None, 0, 3, 4):
        raise UnsupportedStructureJson(f'{where}: drawn query stereo cannot be matched natively')
    if bond.get('center'):
        raise UnsupportedStructureJson(f'{where}: reacting-centre constraints require reaction matching')
    if 'customQuery' in bond:
        return _parse_custom(bond['customQuery'], _BOND_TOKEN, _custom_bond, where)
    order = integer_at(bond.get('type'), f'{where}.type')
    if order in _ALTERNATIVES:
        clauses = [_either(_BOND_PRIMITIVES[code] for code in _ALTERNATIVES[order])]
    elif order == 8:
        clauses = [_all(('any',))]
    elif order in _BOND_PRIMITIVES:
        clauses = [_all(_BOND_PRIMITIVES[order])]
    else:
        raise UnsupportedStructureJson(f'{where}: bond type {order} cannot be matched natively')
    topology = integer_at(bond.get('topology', 0), f'{where}.topology')
    if topology in (1, 2):
        clauses.append(_all(('bond_ring', 0, topology == 2)))
    elif topology:
        raise MalformedStructureJson(f'{where}: invalid bond topology {topology}')
    return clauses


def _parse_custom(value, pattern, primitives, where, *, bracketed=False):
    """Translate a single editor SMARTS expression in AND/OR precedence order."""
    text = string_at(value, f'{where} custom query').strip()
    if bracketed and text.startswith('[') and text.endswith(']'):
        text = text[1:-1]
    clauses = []
    for clause in text.split(';'):
        alternatives = []
        for alternative in clause.split(','):
            terms = []
            position = 0
            while position < len(alternative):
                if terms and alternative[position] == '&':
                    position += 1
                match = pattern.match(alternative, position)
                if not match:
                    break
                token = match[0]
                negated = token.startswith('!')
                terms.extend(primitives(token[1:] if negated else token, negated, where))
                position = match.end()
            if not terms or position != len(alternative) or alternative.endswith('&'):
                raise UnsupportedStructureJson(f'{where}: unsupported custom query {value!r}')
            alternatives.append(terms)
        clauses.append(alternatives)
    if bracketed:
        clauses.extend((_all(('any_charge',)), _either((('radical',), ('radical', 0, True)))))
    return clauses


def _custom_bond(token, negated, where):
    if token == '~' and negated:
        raise UnsupportedStructureJson(f'{where}: a negated any bond cannot match')
    return ((*_CUSTOM_BOND[token], negated),)


def _custom_atom(token, negated, where):
    if token.startswith('#'):
        return (('element', _bounded(int(token[1:]), 1, 118, where, 'atomic number'), negated),)
    if token.startswith(('+', '-')):
        sign = 1 if token[0] == '+' else -1
        suffix = token[1:]
        if suffix and not suffix.isdecimal() and set(suffix) != {token[0]}:
            raise UnsupportedStructureJson(f'{where}: invalid custom atom charge {token!r}')
        charge = sign * (int(suffix) if suffix.isdecimal() else len(token))
        return (('charge', _bounded(charge, -4, 8, where, 'charge'), negated),)
    if token in ('a', 'A'):
        return (('hybridization', 4, negated != (token == 'A')),)
    if token in ('R', 'R0'):
        return (('ring_count', 0, negated != (token == 'R')),)
    if token == '*' and not negated:
        return (('any',),)
    if token[0] in 'DHr' and token[1:].isdecimal():
        value = int(token[1:])
        if token[0] == 'D':
            return (('degree', _bounded(value, 0, 6, where, 'degree'), negated),)
        if token[0] == 'H':
            return (('total_h', _bounded(value, 0, 4, where, 'hydrogen count'), negated),)
        if not negated:
            return _smallest_ring(value, where)
    element = fullmatch(r'([0-9]*)([A-Za-z]{1,2})', token)
    if element and not negated and token != 'H':
        mass, symbol = element.groups()
        number = _element(symbol.capitalize(), where)
        terms = [('element', number), ('hybridization', 4, symbol[0].isupper())]
        if mass:
            terms.append(_isotope(number, int(mass), where))
        return terms
    raise UnsupportedStructureJson(f'{where}: custom atom primitive {token!r} cannot be matched natively')
