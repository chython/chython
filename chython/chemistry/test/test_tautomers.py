# -*- coding: utf-8 -*-
#
#  Copyright 2026, 2027 Ramil Nugmanov <nougmanoff@protonmail.com>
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

from .. import _isomers, enumerate_tautomers, tautomer_targets
from ...core import read_smiles as smiles


def _canonical(text):
    molecule = smiles(text)
    molecule.canonicalize()
    return molecule


def _hydrogens(molecule):
    return {n: molecule.implicit_h_of(n) for n in molecule.atom_numbers}


@mark.parametrize('seed, alternate', [
    ('CC(C)=O', 'CC(O)=C'),
    ('CC(=O)C.CC=O', 'CC(O)=C.OC=C'),
    ('O=c1cccc[nH]1', 'Oc1ccccn1'),
    ('Cc1c[nH]cn1', 'Cc1cnc[nH]1'),
    ('CC(N)=NC', 'CC(=N)NC'),
    ('NC=CC=NC', 'N=CC=CNC'),
    ('Nc1ccncc1', 'N=C1C=CNC=C1'),
    ('CC#N', 'C=C=N'),
    ('NC(=[NH2+])N', '[NH3+]C(=N)N'),
])
def test_tautomers_have_the_same_canonical_graph_and_atom_labels(seed, alternate):
    source = _canonical(seed)
    before = source.to_bytes()
    reference, *variants = source.enumerate_tautomers()
    assert smiles(alternate) in variants
    assert len({form.canonical_bytes for form in variants}) == len(variants)
    hydrogens = _hydrogens(reference)
    charges = [reference.charge_of(n) for n in reference.atom_numbers]
    edges = {frozenset((b.n, b.m)) for b in reference.bonds()}
    for form in [reference, *variants]:
        assert form.atom_numbers == reference.atom_numbers
        assert {frozenset((b.n, b.m)) for b in form.bonds()} == edges
        assert [form.charge_of(n) for n in form.atom_numbers] == charges
        assert form.brutto_formula == reference.brutto_formula and not form.check_valence()
        if form is not reference:
            assert _hydrogens(form) != hydrogens
        restored = form.copy()
        restored.canonicalize()
        assert restored.canonical_bytes == reference.canonical_bytes
        assert _hydrogens(restored) == hydrogens
    assert source.to_bytes() == before


def test_a_canonical_match_can_disagree_at_symmetric_atom_ids():
    source = _canonical('Oc1ncccn1')
    symmetric = smiles('O=C1N=CCC=N1')
    before = symmetric.canonical_bytes
    symmetric.canonicalize()
    reference, *variants = source.enumerate_tautomers()
    assert variants
    assert symmetric.canonical_bytes == reference.canonical_bytes
    assert _hydrogens(symmetric) != _hydrogens(reference)
    assert all(form.canonical_bytes != before for form in variants)


def test_target_mismatch_excludes_a_valence_valid_bond_shift():
    phenol = smiles('Oc1ccccc1')
    cyclohexadienone = smiles('O=C1CC=CC=C1')
    assert not cyclohexadienone.check_valence()
    cyclohexadienone.canonicalize()
    assert cyclohexadienone != phenol
    assert list(enumerate_tautomers(phenol)) == [phenol]


def test_retained_atom_and_map_numbers_survive_explicit_hydrogen_folding():
    molecule = smiles('[H][O:7][CH:3]=[CH2:9]')
    prepared = molecule.copy()
    prepared.canonicalize()
    forms = prepared.enumerate_tautomers()
    reference = next(forms)
    assert reference.atom_numbers == [2, 3, 4]
    canonical_key = reference.canonical_bytes
    with reference.edit() as edit:
        edit.delete_atom(2)
    enol, = forms
    assert enol.atom_numbers == [2, 3, 4]
    assert [enol.map_number_of(n) for n in enol.atom_numbers] == [7, 3, 9]
    enol.canonicalize()
    assert enol.canonical_bytes == canonical_key
    assert molecule.atom_numbers == [1, 2, 3, 4]


def test_tautomer_shifts_keep_stated_stereo_and_isotopic_hydrogen():
    reference, *variants = _canonical('[2H]C=C(O)[C@H](C)CC').enumerate_tautomers()
    assert variants
    for form in variants:
        assert form.isotope_of(1) == 2 and tuple(form.neighbors_of(1)) == (2,)
        assert form.parity_of(5) == reference.parity_of(5) != 0


def test_tautomer_search_limits_and_missing_target():
    molecule = smiles('CC(=O)C.CC=O')
    assert len(list(molecule.enumerate_tautomers(limit=1))) == 1
    assert len(list(molecule.enumerate_tautomers(max_candidates=1))) == 2
    assert not list(smiles('C(F)(F)(F)(F)F').enumerate_tautomers())


@mark.parametrize('first, second', [
    ('Cc1c[nH]cn1', 'Cc1nc[nH]c1'),
    ('CNC(=N)C', 'CC(N)=NC'),
])
def test_the_drawn_placement_does_not_spend_the_candidate_budget(first, second):
    reference, variant = _canonical(first).enumerate_tautomers(max_candidates=1)
    assert list(_canonical(second).enumerate_tautomers(max_candidates=1)) == [reference, variant]
    assert variant != reference


def test_one_rejected_ring_trial_exhausts_the_budget(monkeypatch):
    forms = _canonical('Cc1c[nH]cn1.Cc1c[nH]cn1.CC=O').enumerate_tautomers(max_candidates=1)
    next(forms)
    attempts = []

    def reject(molecule, work, systems, combination):
        attempts.append(combination)
        return None

    def unexpected_ranking(*args):
        raise AssertionError('the enumerator ranked ring placements before applying its budget')

    monkeypatch.setattr(_isomers, '_admissible', unexpected_ranking)
    monkeypatch.setattr(_isomers, '_form', reject)
    assert not list(forms)
    assert len(attempts) == 1


def test_duplicate_proposals_spend_the_budget_across_parents():
    molecule = smiles('CC=O.CC=O')
    assert len(list(molecule.enumerate_tautomers(max_candidates=2))) == 2
    assert len(list(molecule.enumerate_tautomers())) == 3


@mark.parametrize('seed', ['NC#N', '[H][15NH:1][C:2]#[N:3]'])
def test_targets_mask_the_two_nitrogens_indistinguishable_in_state_view(seed):
    reference, form = _canonical(seed).enumerate_tautomers()
    before = reference.to_bytes(), form.to_bytes()
    assert list(_hydrogens(form).values()) == [1, 0, 1]
    assert tautomer_targets(form, reference) == ([2, 0, 0], [False, True, False])
    assert (reference.to_bytes(), form.to_bytes()) == before


def test_conflicting_targets_mask_the_entire_orbit_including_the_unchanged_site():
    reference, form = _canonical('CC(O)=O').enumerate_tautomers()
    assert tautomer_targets(form, reference) == ([3, 0, 1, 0], [True, True, False, False])


def test_charge_and_bond_order_do_not_distinguish_the_ends_in_state_view():
    reference, *variants = _canonical('NC(=N)NC([NH-])=N').enumerate_tautomers()
    drawn = smiles('N=C(N)N=C(N)[NH-]')
    form = next(f for f in variants if f == drawn)
    assert form.is_asymmetric()
    targets, mask = tautomer_targets(form, reference)
    assert targets == [1, 0, 1, 0, 0, 2, 2]
    assert mask == [False, True, False, True, True, False, False]


def test_equivalent_sites_with_equal_targets_stay_in_the_loss():
    reference, _, both = _canonical('CC=O.CC=O').enumerate_tautomers()
    assert tautomer_targets(both, reference) == ([3, 1, 0, 3, 1, 0], [True] * 6)


def test_targets_refuse_misaligned_structures_and_unknown_counts():
    reference, form = _canonical('[NH2:1][C:2]#[N:3]').enumerate_tautomers()
    with form.edit() as edit:
        edit.set_map_number(1, 3)
        edit.set_map_number(3, 1)
    with raises(ValueError):
        tautomer_targets(form, reference)
    with raises(ValueError):
        tautomer_targets(smiles('COC'), smiles('CCO'))
    unknown = smiles('N(F)(F)(F)F')
    with raises(ValueError):
        tautomer_targets(unknown, unknown)


def test_tautomer_reference_is_supplied_by_the_caller():
    enol = smiles('C=C(O)C')
    assert next(enol.enumerate_tautomers()) == enol
    enol.canonicalize()
    reference, variant = enol.enumerate_tautomers()
    assert reference == smiles('CC(=O)C')
    assert variant == smiles('C=C(O)C')
