# -*- coding: utf-8 -*-
#
#  Copyright 2026 Ramil Nugmanov <nougmanoff@protonmail.com>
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
from itertools import product

from pytest import mark

from chython.core import MoleculeContainer, read_smiles


@mark.parametrize(('smiles', 'expected'), [
    ('C[C@H](O)[C@H](O)[C@H](O)C', {2: 'S', 4: 's', 6: 'R'}),
    ('C[C@H](O)[C@H](O)[C@@H](O)C', {2: 'S', 6: 'S'}),
    ('C[C@H](O)[C@@H](O)[C@H](O)C', {2: 'S', 4: 'r', 6: 'R'}),
    ('C[C@H](O)[C@@H](O)[C@@H](O)C', {2: 'S', 6: 'S'}),
    ('C[C@@H](O)[C@H](O)[C@H](O)C', {2: 'R', 6: 'R'}),
    ('C[C@@H](O)[C@H](O)[C@@H](O)C', {2: 'R', 4: 'r', 6: 'S'}),
    ('C[C@@H](O)[C@@H](O)[C@H](O)C', {2: 'R', 6: 'R'}),
    ('C[C@@H](O)[C@@H](O)[C@@H](O)C', {2: 'R', 4: 's', 6: 'S'}),
    ('C[C@H](Cl)[C@H](Cl)[C@H](Cl)C', {2: 'S', 4: 's', 6: 'R'}),
    ('C[C@H](O)C[C@H](O)C[C@H](O)C', {2: 'S', 5: 's', 8: 'R'}),
    ('[13CH3][C@H](O)[C@H](O)[C@H](O)C', {2: 'S', 4: 'R', 6: 'R'}),
    ('C[C@H](O)C(O)[C@H](O)C', {2: 'S', 6: 'R'}),
    ('C[C@H]1CC[C@@H](C)CC1', {2: 's', 5: 's'}),
    ('C[C@@H]1CC[C@H](C)CC1', {2: 's', 5: 's'}),
    ('C[C@H]1CC[C@H](C)CC1', {2: 'r', 5: 'r'}),
    ('C[C@@H]1CC[C@@H](C)CC1', {2: 'r', 5: 'r'}),
])
def test_assign_cip_pseudoasymmetry(smiles, expected):
    molecule = read_smiles(smiles)
    molecule.assign_cip()
    assert molecule.atom_cips() == expected


def test_a_spiro_centre_that_changes_descriptor_on_reflection_is_uppercase():
    """VS298 (P-93.5.3.5) and its dimethyl analogue. Each ring can be traversed either way."""
    for group in ('Cl', 'C'):
        for left, right in [('@', '@@'), ('@@', '@')]:
            body = f'{group}[C{left}H]1C[C%s]2(C[C{right}H]({group})C2)C1'
            a, b = (read_smiles(body % sign) for sign in ('@', '@@'))
            assert a != b
            assert a.assign_cip() and a.atom_cips() == {2: 'S', 4: 'R', 6: 'S'}
            assert b.assign_cip() and b.atom_cips() == {2: 'R', 4: 'S', 6: 'R'}


def test_assign_cip_recomputes_stored_descriptors():
    original = read_smiles('C[C@H](O)[C@H](O)[C@H](O)C')
    expected = {2: 'S', 4: 's', 6: 'R'}
    canonical_bytes = original.canonical_bytes
    canonical_smiles = str(original)
    original.assign_cip()
    assert original.atom_cips() == expected

    molecule = original.copy()
    stale = {2: 'R', 4: 'r', 6: 'S'}
    for atom, descriptor in stale.items():
        molecule.set_atom_cip(atom, descriptor)
    assert molecule.atom_cips() == stale
    assert original.atom_cips() == expected
    prior_records = len(list(molecule.log.by_stage('cip')))

    molecule.assign_cip()

    assert molecule.atom_cips() == expected
    assert any(record.rule == 'cip:disagreed' for record in list(molecule.log.by_stage('cip'))[prior_records:])
    assert original.atom_cips() == expected
    assert molecule.canonical_bytes == original.canonical_bytes == canonical_bytes
    assert str(molecule) == str(original) == canonical_smiles

    round_tripped = read_smiles(str(molecule))
    round_tripped.assign_cip()
    assert sorted(round_tripped.atom_cips().values()) == sorted(expected.values())
    assert round_tripped.canonical_bytes == canonical_bytes


@mark.parametrize(('text', 'slots', 'expected'), [
    ('C[C@H](O)[C@H](O)[C@H](O)C(O)[C@H](O)C', (8,), {2: 'S', 4: 'S', 10: 'R'}),
    ('C[C@H](O)C(O)[C@H](O)C(O)[C@H](O)C', (4, 8), {2: 'S', 10: 'R'}),
    ('CC(O)[C@H](O)[C@H](O)[C@H](O)C(O)C', (2, 10), {4: 'S', 8: 'R'}),
    ('O[C@H]1[C@H](O)[C@H](O)C(O)[C@H]1O', (7,), {}),
])
def test_missing_parity_cannot_rank_as_a_nonstereogenic_ligand(text, slots, expected):
    """At least one signed centre has different descriptors in the possible completions."""
    partial = read_smiles(text)
    possible = []
    for signs in product((1, 2), repeat=len(slots)):
        complete = partial.copy()
        with complete.edit() as edit:
            for n, sign in zip(slots, signs):
                edit.set_parity(n, sign)
        complete.assign_cip()
        possible.append(complete.atom_cips())
    common = set.intersection(*(set(row.items()) for row in possible))
    assert {n: code for n, code in common if n not in slots} == expected
    assert any(len({row.get(n) for row in possible}) > 1 for n in partial if partial.parity_of(n))
    partial.assign_cip()
    assert partial.atom_cips() == expected
    assert all(not partial.parity_of(n) for n in slots)
    assert any(r.rule == 'cip:undecided' for r in partial.log.by_stage('cip'))


@mark.parametrize('serialize', [False, True])
def test_reassignment_after_an_arm_changes_configuration(serialize):
    mol = read_smiles('C[C@H](O)[C@H](O)[C@H](O)C')
    mol.assign_cip()
    assert mol.atom_cip_of(4) == 's'
    if serialize:
        mol = MoleculeContainer.from_bytes(mol.to_bytes())
    mol.set_parity(6, 3 - mol.parity_of(6))
    assert mol.atom_cip_of(4) == 's' and mol.parity_of(4)
    assert not mol.unit_of(4)['stereogenic']
    snapshot = mol.copy()
    assert mol.assign_cip() and mol.atom_cips() == {2: 'S', 6: 'S'}
    assert snapshot.atom_cips() == {2: 'S', 4: 's', 6: 'R'}
    assert [r.rule for r in mol.log.by_stage('cip')].count('cip:dropped') == 1
    mol.set_parity(6, 3 - mol.parity_of(6))
    assert mol.assign_cip() and mol.atom_cips() == {2: 'S', 4: 's', 6: 'R'}


@mark.parametrize('text, middle', [
    ('C[C@@H](O)[C@@H](O)[C@@H](O)C |&3:3,5|', 's'),
    ('C[C@@H](O)[C@H](O)[C@@H](O)C |o3:3,5|', 'r'),
])
def test_a_group_rewrite_reversing_the_three_signs_preserves_the_middle_letter(text, middle):
    mol = read_smiles(text)
    assert mol.assign_cip() and mol.atom_cips() == {2: 'R', 4: middle, 6: 'S'}
    before = {n: mol.parity_of(n) for n in (2, 4, 6)}
    assert mol.canonicalize_stereo_groups()
    assert all(mol.parity_of(n) == 3 - sign for n, sign in before.items())
    expected = {2: 'S', 4: middle, 6: 'R'}
    assert mol.atom_cips() == expected
    assert mol.assign_cip() and mol.atom_cips() == expected
    assert not mol.canonicalize_stereo_groups()


def test_reassignment_drops_a_computed_letter_when_its_parity_is_cleared():
    mol = read_smiles('C[C@H](O)CC.CC(O)CC.C=C')
    mol.set_atom_cip(7, 'R')  # unconfigured input claim
    mol.set_atom_cip(11, 'M')
    mol.set_bond_cip(11, 12, 'E')
    assert mol.assign_cip() and mol.atom_cips() == {2: 'S', 7: 'R', 11: 'M'}
    copied = mol.copy()
    copied.set_parity(2, 0)
    assert not copied.assign_cip()
    assert copied.atom_cips() == {7: 'R', 11: 'M'}
    assert copied.bond_cips() == {(11, 12): 'E'}
    assert mol.atom_cip_of(2) == 'S'
    with mol.edit() as edit:
        edit.set_parity(2, 0)
        edit.set_atom_cip(2, 'S')
    assert not mol.assign_cip()
    assert mol.atom_cip_of(2) == 'S'


def test_isotopic_distinction_replaces_a_pseudoasymmetric_descriptor():
    mol = read_smiles('C[C@H](O)[C@H](O)[C@H](O)C')
    assert mol.assign_cip() and mol.atom_cip_of(4) == 's'
    mol.set_isotope(1, 13)
    assert mol.atom_cip_of(4) == 's'
    assert mol.assign_cip() and mol.atom_cip_of(4) == 'R'
