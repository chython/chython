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
from pytest import mark, raises

from .. import microstate_graph
from ...core import MoleculeContainer, read_smiles as smiles


def _keys(graph):
    return {state.molecule.canonical_bytes for state in graph.states}


@mark.parametrize('source, reverse, charges', [
    ('CC(=O)O', 'CC(O)=O', {-1, 0}),
    ('n1ccccc1', '[nH+]1ccccc1', {0, 1}),
    ('NCC(=O)O', '[NH3+]CC(=O)[O-]', {-1, 0, 1}),
])
def test_equivalent_seeds_reach_the_same_states(source, reverse, charges):
    graph = smiles(source).microstate_graph(charge_range=(-1, 1))
    other = microstate_graph(smiles(reverse), charge_range=(-1, 1))
    assert not graph.truncated and not other.truncated
    assert {state.charge for state in graph.states} == charges
    assert _keys(graph) == _keys(other)
    assert graph.states[0].molecule == smiles(source)
    assert other.states[0].molecule == smiles(reverse)


def test_internal_proton_transfer_needs_no_out_of_range_intermediate():
    graph = microstate_graph(smiles('NCC(=O)O'), charge_range=(0, 0))
    assert _keys(graph) == {smiles(x).canonical_bytes for x in ('NCC(=O)O', '[NH3+]CC(=O)[O-]')}
    assert {(move.source, move.target) for move in graph.transitions} == {(0, 1), (1, 0)}
    for move in graph.transitions:
        assert move.delta_protons == 0 and len(move.atoms) == 2
        assert set(move.rule_ids) == {'ionization:amine', 'ionization:carboxyl'}


def test_symmetry_keeps_distinct_source_sites_but_one_product():
    graph = microstate_graph(smiles('OP(=O)(O)O'), charge_range=(-3, 0))
    assert [state.charge for state in graph.states] == [0, -1, -2, -3]
    first = [move for move in graph.transitions if move.source == 0]
    assert len(first) == 3
    assert len({move.atoms for move in first}) == 3
    assert len({move.target_atoms for move in first}) == 1
    for move in graph.transitions:
        acid = graph.states[move.source]
        base = graph.states[move.target]
        assert base.charge - acid.charge == move.delta_protons
        src, dst = move.atoms[0], move.target_atoms[0]
        assert base.molecule.implicit_h_of(dst) - acid.molecule.implicit_h_of(src) == move.delta_protons


def test_mapped_heavy_atoms_and_isotopic_hydrogen_are_preserved():
    source = smiles('[2H][CH2:17][C:9](=[O:3])[OH:5]')
    before = source.to_bytes()
    graph = microstate_graph(source, charge_range=(-1, 0))
    assert len(graph.states) > 1
    for state in graph.states:
        form = state.molecule
        assert form.atom_numbers == source.atom_numbers
        assert [form.map_number_of(n) for n in form.atom_numbers] == [0, 17, 9, 3, 5]
        assert form.isotope_of(1) == 2 and tuple(form.neighbors_of(1)) == (2,)
        assert not form.check_valence()
    assert source.to_bytes() == before


def test_amide_and_permanent_cation_do_not_act_as_ordinary_amines():
    graph = microstate_graph(smiles('CC(=O)N'))
    assert all(move.delta_protons != 1 for move in graph.transitions if move.source == 0)
    graph = microstate_graph(smiles('C[N+](C)(C)C'))
    assert len(graph.states) == 1 and not graph.transitions and not graph.truncated


def test_both_search_budgets_report_partial_results():
    molecule = smiles('NCC(=O)O')
    graph = microstate_graph(molecule, max_states=1)
    assert graph.truncated and len(graph.states) == 1 and not graph.transitions
    graph = microstate_graph(molecule, max_candidates=1)
    assert graph.truncated and len(graph.states) == 2 and len(graph.transitions) == 1


@mark.parametrize('molecule', [MoleculeContainer(), smiles('N.Cl'), smiles('C(F)(F)(F)(F)F')])
def test_microstates_require_one_valid_connected_molecule(molecule):
    with raises(ValueError):
        microstate_graph(molecule)


@mark.parametrize('text', ['O=c1cccc[nH]1', 'O=C1NC=CC=C1', 'Oc1ccccn1'])
def test_pyridone_drawings_have_one_state_per_localized_structure(text):
    molecule = smiles(text)
    # Even when a raw aromatic drawing is supplied, a return move reaches the original node.
    raw = molecule.microstate_graph()
    localized = [state.molecule.copy() for state in raw.states]
    for form in localized:
        form.kekule(canonical=True)
    assert len(set(localized)) == len(raw.states)
    assert any(move.target == 0 for move in raw.transitions)

    molecule.canonicalize()
    graph = molecule.microstate_graph()
    reference = smiles('O=C1NC=CC=C1')
    reference.canonicalize()
    assert not graph.truncated and graph.states[0].molecule == reference
    assert _keys(graph) == _keys(reference.microstate_graph())
    assert smiles('Oc1ccccn1').canonical_bytes in _keys(graph)


@mark.parametrize('text', ['CC(=O)N', 'CC(=O)N(C)C', 'CC(=O)Nc1ccccc1', 'CN(C)N=O', 'N#CN', 'Nc1ccccc1'])
def test_ordinary_amine_exclusion_holds_across_tautomer_paths(text):
    molecule = smiles(text)
    molecule.canonicalize()
    graph = molecule.microstate_graph()
    assert not graph.truncated
    assert all('ionization:amine' not in move.rule_ids for move in graph.transitions)
    assert all(state.charge == 0 for state in graph.states)


@mark.parametrize('text', ['NC(=O)O', 'COC(=O)O', 'O=C(O)Cl'])
def test_carboxyl_requires_two_heteroatom_neighbors(text):
    molecule = smiles(text)
    molecule.canonicalize()
    assert all('ionization:carboxyl' not in step.rule_ids for step in molecule.microstate_graph().transitions)


@mark.parametrize('text, rule, delta', [
    ('CCN', 'amine', 1), ('CN(C)C', 'amine', 1), ('CC(=N)N', 'amidine', 1), ('NC(=N)N', 'guanidine', 1),
    ('Oc1ccccc1', 'phenol', -1), ('CS', 'thiol', -1), ('CS(=O)(=O)O', 'sulfonic-acid', -1),
    ('CS(=O)(=O)N', 'sulfonamide', -1), ('O=C1NC(=O)CC1', 'imide', -1),
    ('c1nnn[nH]1', 'tetrazole-2', -1),
])
def test_reversible_site_classes(text, rule, delta):
    molecule = smiles(text)
    molecule.canonicalize()
    graph = molecule.microstate_graph(charge_range=(min(delta, 0), max(delta, 0)))
    move = next(t for t in graph.transitions if t.source == 0 and t.rule_ids == (f'ionization:{rule}',))
    assert move.delta_protons == graph.states[move.target].charge == delta
    assert any(t.source == move.target and t.target == 0 and t.delta_protons == -delta and t.rule_ids == move.rule_ids
               for t in graph.transitions)


def test_internal_search_limits_report_partial_graphs(monkeypatch):
    from .. import _tautomers
    from ...core import AutomorphismBudgetExceeded

    def exhausted(molecule):
        raise AutomorphismBudgetExceeded()

    molecule = smiles('CC(=O)C')
    molecule.canonicalize()
    with monkeypatch.context() as patch:
        patch.setattr(_tautomers, '_single_forms', exhausted)
        assert molecule.microstate_graph().truncated
    monkeypatch.setattr(_tautomers, '_PATH_BUDGET', 0)
    assert molecule.microstate_graph().truncated


def test_microstate_search_verifies_candidates_without_canonicalizing_the_seed(monkeypatch):
    from .. import _microstates

    molecule = smiles('CC(=O)C')
    molecule.canonicalize()
    verify = _microstates.canonicalize
    checked = []

    def verify_candidate(form, **kwargs):
        assert form != molecule
        checked.append(form.canonical_bytes)
        return verify(form, **kwargs)

    monkeypatch.setattr(_microstates, 'canonicalize', verify_candidate)
    graph = molecule.microstate_graph()
    assert len(graph.states) == 2
    assert checked == [smiles('C=C(O)C').canonical_bytes]
    assert {transition.source for transition in graph.transitions} == {0, 1}
