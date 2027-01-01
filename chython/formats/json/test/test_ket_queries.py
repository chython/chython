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

from json import loads

from pytest import importorskip, mark, raises

from chython import (KetDocument, KetReactionQuery, MoleculeContainer, UnsupportedStructureJson,
                     ket, read_ket, smiles, write_ket)


def _molecule(atoms, bonds=()):
    return {'type': 'molecule', 'atoms': atoms, 'bonds': list(bonds)}


def _canvas(atoms, bonds=()):
    return {'root': {'nodes': [{'$ref': 'mol0'}]}, 'mol0': _molecule(atoms, bonds)}


@mark.parametrize('site, number', [
    ({'type': 'rg-label'}, 0), ({'type': 'rg-label', '$refs': []}, 0),
    ({'type': 'atom', 'label': 'R'}, 0), ({'label': 'R#'}, 0),
    ({'type': 'rg-label', '$refs': ['rg-3']}, 3), ({'label': 'R3'}, 3),
])
def test_ket_r_labels_preserve_the_marker_and_its_position(site, number):
    source = _canvas([{'label': 'O', 'location': [0, 0, 0]}, {**site, 'location': [1.6, 0.4, 0]}],
                     [{'type': 1, 'atoms': [0, 1]}])
    mol = read_ket(source)
    assert isinstance(mol, MoleculeContainer)
    for restored in (mol, ket(ket(mol))):
        marker = restored.atom(restored.atom_numbers[1])
        assert marker.is_r
        assert marker.r_index == number
        assert marker.xy == (1.6, 0.4)
    assert loads(ket(ket(source, as_document=True))) == source


def test_ket_r_group_definitions_and_multi_group_site_round_trip():
    source = _canvas([{'label': 'C', 'location': [1, 0, 0]},
                      {'type': 'rg-label', '$refs': ['rg-1', 'rg-2'], 'location': [0, 0, 0],
                       'attachmentOrder': [{'attachmentAtom': 0, 'attachmentId': 0}]}],
                     [{'type': 1, 'atoms': [0, 1]}])
    source['root']['nodes'].extend([{'$ref': 'rg1'}, {'$ref': 'rg2'}])
    source['rg1'] = {
        'type': 'rgroup', 'rlogic': {'number': 1, 'range': '>0', 'ifthen': 2},
        'fragments': [{'atoms': [{'label': 'F', 'attachmentPoints': 1}], 'bonds': []},
                      {'atoms': [{'label': 'Cl', 'attachmentPoints': 1}], 'bonds': []}],
    }
    source['rg2'] = {'type': 'rgroup', 'rlogic': {'number': 2, 'resth': True},
                     'atoms': [{'label': 'O', 'attachmentPoints': 1}], 'bonds': []}
    drawing = read_ket(source)
    assert isinstance(drawing, KetDocument)
    assert drawing.r_groups == (source['rg1'], source['rg2'])
    assert loads(write_ket(drawing)) == source

    log = []
    scaffold = drawing.scaffold(log=log)
    assert scaffold == smiles('C[R]')
    assert {record.rule for record in log} == {'ket:rgroup-definitions', 'ket:rgroup-site', 'ket:attachment-points'}
    with raises(UnsupportedStructureJson, match='Markush'):
        drawing.as_query()

    data = drawing.data
    data['mol0']['atoms'].clear()
    drawing.r_groups[0]['fragments'].clear()
    source['rg1']['rlogic']['range'] = '>2'
    assert drawing.data['mol0']['atoms'][1]['$refs'] == ['rg-1', 'rg-2']
    assert drawing.r_groups[0]['rlogic']['range'] == '>0'
    assert len(drawing.r_groups[0]['fragments']) == 2


def test_ket_multi_group_site_without_definitions_preserves_its_refs():
    source = _canvas([{'type': 'rg-label', '$refs': ['rg-1', 'rg-3']}])
    drawing = read_ket(source)
    assert isinstance(drawing, KetDocument)
    assert loads(ket(drawing)) == source
    assert drawing.scaffold() == smiles('[R]')


def test_ket_preserves_hydrogen_bond_type():
    drawing = _canvas([{'label': 'F'}, {'label': 'H'}], [{'type': 10, 'atoms': [0, 1]}])
    assert loads(ket(read_ket(drawing))) == drawing


@mark.parametrize('not_list, hits, misses', [
    (False, ('CO', 'C[NH3+]'), ('CC', 'CS')),
    (True, ('C', 'CS'), ('N', 'O')),
])
def test_ket_atom_lists_are_search_constraints(not_list, hits, misses):
    source = _canvas([{'type': 'atom-list', 'elements': ['O', 'N'], 'notList': not_list}])
    drawing = read_ket(source)
    assert loads(write_ket(drawing)) == source
    query = drawing.as_query()
    assert all(query <= smiles(hit) for hit in hits)
    assert all(not query <= smiles(miss) for miss in misses)


@mark.parametrize('bond, hits, misses', [
    ({'type': 5}, ('CC', 'C=C'), ('C#C', 'c1ccccc1')),
    ({'type': 6}, ('CC', 'c1ccccc1'), ('C=C', 'C#C')),
    ({'type': 7}, ('C=C', 'c1ccccc1'), ('CC', 'C#C')),
    ({'type': 8}, ('C#C', 'c1ccccc1'), ('C.C',)),
    ({'type': 5, 'topology': 1}, ('C1CC1', 'C1=CC1'), ('CC', 'C=C', 'c1ccccc1')),
    ({'customQuery': '-,=;!@'}, ('CC', 'C=C'), ('C1CC1', 'C#C')),
])
def test_ket_bond_queries_preserve_order_and_topology(bond, hits, misses):
    source = _canvas([{'label': 'C'}, {'label': 'C'}], [{**bond, 'atoms': [0, 1]}])
    drawing = read_ket(source)
    assert loads(write_ket(drawing)) == source
    query = drawing.as_query()
    assert all(query <= smiles(hit) for hit in hits)
    assert all(not query <= smiles(miss) for miss in misses)


def test_ket_as_drawn_substitution_count_and_custom_atom_query():
    source = _canvas([{'label': 'C', 'substitutionCount': -2},
                      {'label': 'A', 'queryProperties': {'customQuery': '[N;!H0]'}}],
                     [{'type': 1, 'atoms': [0, 1]}])
    query = read_ket(source).as_query()
    assert query <= smiles('CN')
    assert not query <= smiles('CCN')
    assert not query <= smiles('CN(C)C')
    assert not query <= smiles('CO')


@mark.parametrize('h_count, hits, misses', [
    (1, ('CC(C)(C)C',), ('C', 'CC')),
    (3, ('C', 'CCC', 'FCF'), ('O=C=O', 'FC(F)F')),
])
def test_ket_hydrogen_query_offsets(h_count, hits, misses):
    query = read_ket(_canvas([{'label': 'C', 'hCount': h_count}])).as_query()
    assert all(query <= smiles(hit) for hit in hits)
    assert all(not query <= smiles(miss) for miss in misses)


def test_ket_hydrogen_query_counts_drawn_hydrogen():
    source = _canvas([{'label': 'C', 'hCount': 1}, {'label': 'H'}], [{'type': 1, 'atoms': [0, 1]}])
    query = read_ket(source).as_query()
    assert query <= smiles('[H]C(F)(F)F')
    assert not query <= smiles('[H]C(F)F')


def test_ket_preserves_query_fields_that_cannot_be_compiled():
    source = _canvas([{'label': 'C', 'implicitHCount': 1, 'explicitValence': 4,
                       'queryProperties': {'connectivity': 4, 'ringMembership': 2, 'ringSize': 6},
                       'ringBondCount': 2, 'unsaturatedAtom': True}])
    drawing = read_ket(source)
    assert loads(ket(drawing)) == source
    with raises(UnsupportedStructureJson, match='implicit hydrogen'):
        drawing.as_query()
    with raises(UnsupportedStructureJson, match='query'):
        drawing.scaffold()


def test_ket_retains_an_exact_implicit_hydrogen_query_for_indigo():
    indigo = importorskip('indigo').Indigo()
    drawing = read_ket(_canvas([{'label': 'C', 'implicitHCount': 1}]), as_document=True)
    query = indigo.loadQueryMolecule(write_ket(drawing))
    assert indigo.substructureMatcher(indigo.loadMolecule('FC(F)F')).match(query) is not None
    assert indigo.substructureMatcher(indigo.loadMolecule('FCF')).match(query) is None


def test_ket_mapped_reaction_query_keeps_every_fragment_without_pluses():
    source = {'root': {'nodes': [{'$ref': key} for key in ('p1', 'r1', 'r2', 'agent', 'p2')]}}
    source['root']['nodes'].append({'type': 'arrow', 'data': {'pos': [{'x': 0, 'y': 0}, {'x': 3, 'y': 0}]}})
    for key, label, x, number in (('r1', 'C', -1, 1), ('r2', 'N', -3, 2), ('agent', 'O', 1, 0),
                                  ('p1', 'C', 5, 1), ('p2', 'N', 7, 2)):
        source[key] = _molecule([{'label': label, 'location': [x, 0, 0], 'mapping': number}])
    drawing = read_ket(source, as_document=True)
    assert loads(write_ket(drawing)) == source
    query = drawing.as_query()
    assert isinstance(query, KetReactionQuery)
    assert [p.map_numbers() for p in query.reactants] == [{1: 1}, {1: 2}]
    assert [p.map_numbers() for p in query.products] == [{1: 1}, {1: 2}]
    assert len(query.agents) == 1
    assert query.agents[0] <= smiles('O')


def test_custom_queries_keep_structured_constraints():
    atom = {'label': 'A', 'queryProperties': {'customQuery': '[C]', 'ringSize': 3}, 'substitutionCount': 3}
    query = read_ket(_canvas([atom])).as_query()
    assert query <= smiles('CC1CC1')
    assert not query <= smiles('C1CC1')
    assert not query <= smiles('CC1CCC1')

    bond = {'customQuery': '-,=', 'topology': 1, 'atoms': [0, 1]}
    query = read_ket(_canvas([{'label': 'C'}, {'label': 'C'}], [bond])).as_query()
    assert query <= smiles('C1CC1')
    assert not query <= smiles('CC')


@mark.parametrize('atom', [{'implicitHCount': 2}, {'queryProperties': {'connectivity': 3}}])
def test_custom_query_cannot_hide_an_unsupported_constraint(atom):
    atom.setdefault('queryProperties', {})['customQuery'] = '[C]'
    drawing = read_ket(_canvas([atom]))
    with raises(UnsupportedStructureJson):
        drawing.as_query()


def test_custom_query_keeps_separate_charge_and_embedded_charge():
    for atom in ({'charge': 1, 'queryProperties': {'customQuery': '[N]'}},
                 {'queryProperties': {'customQuery': '[N+]'}}):
        query = read_ket(_canvas([atom])).as_query()
        assert query <= smiles('[NH4+]')
        assert not query <= smiles('N')
