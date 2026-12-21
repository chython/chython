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
"""Check pach conversion by comparing the decoded graphs in SMILES atom order."""

from pytest import mark

from .. import (H_UNKNOWN, ReactionContainer, STEREO_ABS, STEREO_AND, STEREO_OR, SU_ALLENE,
                SU_ATROPISOMER, SU_CIS_TRANS, SU_HELICAL, SU_PLANAR, SU_TETRA, pach, smiles,
                unpach, write_smiles)
from .pach3_corpus import BGROUP_PATH, V3_PATH, V4_PATH
from .pach_corpus import V0_NATIVE_PATH, V0_PATH, V2_PATH, load_corpus
from .reaction_pach_corpus import load_corpus as load_reaction_corpus


def _atom_fields(atom):
    return atom.element, atom.r_index, atom.isotope, atom.charge, atom.is_radical, atom.map_number


def _rename(member, numbers):
    if isinstance(member, tuple):
        return tuple(sorted(numbers[n] for n in member))
    return numbers[member]


def _groups(mol, numbers):
    return {group: frozenset(_rename(member, numbers) for member in members)
            for group, members in mol.stereo_groups().items()}


def _configured_units(mol, numbers, *, exact=False):
    return {(u['kind'], _rename(u['owners'], numbers)): u for u in mol.stereo_units()
            if (u['parity'] if exact else
                (u['parity'] or u['coupled_implied']) and mol.stereo_is_live(u['anchor']))}


def _assert_molecule(before, after, numbers, *, reaction=False, exact=False):
    assert set(numbers) == set(before.atom_numbers)
    assert set(numbers.values()) == set(after.atom_numbers)
    assert len(numbers) == len(after)
    for n, m in numbers.items():
        assert _atom_fields(before.atom(n)) == _atom_fields(after.atom(m)), (n, m)

    bonds = {frozenset((numbers[b.n], numbers[b.m])): b.order for b in before.bonds()}
    assert bonds == {frozenset((b.n, b.m)): b.order for b in after.bonds()}

    identity = {n: n for n in after.atom_numbers}
    groups_before, groups_after = _groups(before, numbers), _groups(after, identity)
    if exact or not reaction:
        assert groups_before == groups_after
    else:
        # Reaction CXSMILES assigns collection numbers in a single namespace across all sides.
        assert {(kind, members) for (kind, _), members in groups_before.items()} == {
            (kind, members) for (kind, _), members in groups_after.items()}
    if exact:
        assert sorted((numbers[n], numbers[m], wedge) for n, m, wedge in before.wedges()) == sorted(after.wedges())
        assert 'smiles:stored-stereo-invalid' not in {entry.rule for entry in after.log}

    units_before = _configured_units(before, numbers, exact=exact)
    units_after = _configured_units(after, identity, exact=exact)
    assert units_before.keys() == units_after.keys()
    compared = set()
    for key, source in units_before.items():
        target = units_after[key]
        if source['parity'] and target['parity']:
            frame = tuple(numbers[n] if n is not None else None for n in source['refs'])
            assert after.translate_stereo(target['anchor'], frame) == source['parity'], key
            compared.add(key)

    # A coupled bridgehead set can gain a redundant sign during conversion. Verify that each
    # such set still has a shared sign that was compared in the same frame.
    for key in units_before.keys() - compared:
        assert any((key[0], numbers[n]) in compared for n in units_before[key]['coupled']), key


def _molecule_round_trip(record, name):
    before = unpach(record)
    for spec in ('m', 'mp'):
        text, order = write_smiles(before, spec, return_order=True)
        after = smiles(text)
        try:
            numbers = {n: i for i, n in enumerate(order, 1)}
            _assert_molecule(before, after, numbers, exact='p' in spec)
        except (AssertionError, ValueError) as error:
            raise AssertionError(f'{name} with {spec}: {text}') from error
    return before


@mark.parametrize('path', (V0_PATH, V0_NATIVE_PATH, V2_PATH, V3_PATH, V4_PATH, BGROUP_PATH),
                  ids=lambda path: path.stem.removesuffix('.bin'))
def test_pach_molecule_corpus_survives_cxsmiles(path):
    for name, record, _ in load_corpus(path):
        _molecule_round_trip(record, name)


@mark.parametrize('kind,text,group', [
    (SU_TETRA, '[13CH3:42][C@]([2H:9])(O)Cl', (STEREO_ABS, 0)),
    (SU_CIS_TRANS, 'C/C=C/C', (STEREO_AND, 63)),
    (SU_ALLENE, 'FC(Br)=[C@]=C(F)Br', (STEREO_OR, 13)),
    (SU_ATROPISOMER, 'Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12', (STEREO_OR, 13)),
    (SU_HELICAL, 'c1ccc2c(c1)ccc1ccc3ccc4ccc5ccccc5c4c3c12', (STEREO_OR, 13)),
    (SU_PLANAR, 'OC(=O)c1cc2ccc1CCc1ccc(cc1)CC2', (STEREO_OR, 13)),
], ids=('tetrahedral', 'cis-trans', 'allene', 'atropisomer', 'helical', 'planar'))
def test_pach_cxsmiles_preserves_both_stereo_parities(kind, text, group):
    mol = smiles(text)
    (unit,) = [u for u in mol.stereogenic_units() if u['kind'] == kind]
    mol.set_stereo_group(unit['owners'], *group)
    for parity in (1, 2):
        mol.set_parity(unit['anchor'], parity)
        record = pach(mol, strict=True)
        before = _molecule_round_trip(record, text)
        assert before.parity_of(unit['anchor']) == parity
        assert before.stereo_is_live(unit['anchor'])
        assert before.stereo_group_of(unit['owners']) == group


def test_pach_cxsmiles_keeps_atropisomer_when_both_pivots_own_ring_double_bonds():
    mol = smiles('C12=CC=CC=CC=C1I.CC1=CC=CC=CC=C12')
    (axis,) = [u for u in mol.stereogenic_units() if u['kind'] == SU_ATROPISOMER]
    mol.set_parity(axis['anchor'], 1)
    mol.set_stereo_group(axis['owners'], STEREO_OR, 1)
    _molecule_round_trip(pach(mol, strict=True), 'bi(cyclooctatetraenyl)')


def test_pach_exact_cxsmiles_preserves_stored_parities_group_ids_and_drawing_wedges():
    # The terminal spiro atoms carry stored signs that ordinary SMILES omits.
    mol = smiles('F[C@H](Cl)Br.C/C=C/C.OCC.C1CC[C@]2(C1)C[C@]1(C[C@]3(CCCC3)CC1)CC2 |o13:1|')
    ct = next(u for u in mol.stereo_units() if u['kind'] == SU_CIS_TRANS)
    mol.set_parity(ct['anchor'], 0)
    mol.set_stereo_group(ct['owners'], STEREO_AND, 17)
    with mol.edit() as edit:
        edit.set_wedge(1, 2, 1)
        edit.set_wedge(2, 3, 2)
        edit.set_wedge(10, 9, 3)
        edit.set_xy(1, 4.25, 7.5)
    before = unpach(pach(mol, strict=True))
    assert any(u['parity'] and not u['stereogenic'] for u in before.stereo_units())
    text, order = write_smiles(before, 'mp', return_order=True)
    after = smiles(text)
    _assert_molecule(before, after, {n: i for i, n in enumerate(order, 1)}, exact=True)
    assert not after.has_coordinates


def test_exact_cxsmiles_distinguishes_an_atom_group_from_its_alkene_group():
    mol = smiles('CC/C=C/C(C)F')
    with mol.edit() as edit:
        # The pair owns no unit. The setter keeps this as a label on atom 4, a terminal
        # which does not anchor the alkene in the source but does in the SMILES order below.
        edit.set_stereo_group((4, 5), STEREO_OR, 17)
        edit.set_stereo_group((3, 4), STEREO_AND, 22)
    before = unpach(pach(mol, strict=True))
    assert before.stereo_groups() == {(STEREO_OR, 17): [4], (STEREO_AND, 22): [(3, 4)]}
    text, order = write_smiles(before, 'mp', return_order=True)
    after = smiles(text)
    assert order.index(4) < order.index(3)
    _assert_molecule(before, after, {n: i for i, n in enumerate(order, 1)}, exact=True)


def test_exact_cxsmiles_keeps_group_ownership_when_implicit_h_is_unknown():
    mol = smiles('CCC=CC(C)F')
    mol.set_hydrogens(3, H_UNKNOWN)
    mol.set_stereo_group(3, STEREO_OR, 11)
    before = unpach(pach(mol, strict=True))
    assert before.stereo_groups() == {(STEREO_OR, 11): [3]}
    text, order = write_smiles(before, 'mp', return_order=True)
    numbers = {n: i for i, n in enumerate(order, 1)}
    after = smiles(text)
    _assert_molecule(before, after, numbers, exact=True)
    assert after.atom(numbers[3]).implicit_h is None


def test_invalid_stored_stereo_falls_back_to_standard_smiles():
    bad = smiles('F[C@H](Cl)Br |atomProp:0.chythonStereo.01010000000000|')
    assert bad == smiles('F[C@H](Cl)Br')
    assert [entry.rule for entry in bad.log] == ['smiles:stored-stereo-invalid']


def _assert_mapped_reaction(record, *, exact=False):
    before = unpach(record)
    text = smiles(before, spec='mp!c' if exact else 'm!c')
    after = smiles(text)
    for source_side, target_side in zip((before.reactants, before.agents, before.products),
                                        (after.reactants, after.agents, after.products)):
        for source, target in zip(source_side, target_side, strict=True):
            target_maps = {a.map_number: a.n for a in target.atoms()}
            assert 0 not in target_maps and len(target_maps) == len(target)
            numbers = {a.n: target_maps[a.map_number] for a in source.atoms()}
            _assert_molecule(source, target, numbers, reaction=True, exact=exact)
    return after


def test_legacy_pach_reaction_corpus_survives_cxsmiles():
    for row in load_reaction_corpus():
        for exact in (False, True):
            _assert_mapped_reaction(row['data'], exact=exact)


def test_v5_pach_reaction_keeps_mapping_stereo_roles_and_fragment_groups():
    # A mapped esterification with a disconnected salt and a carried relative configuration.
    acid = smiles('[CH3:12][C@H:77]([OH:52])[C:5](=[O:6])[OH:7] |&8:1|')
    salt = smiles('[Cl-:80].[Na+:81]')
    alcohol = smiles('[OH:24][CH3:9]')
    ester = smiles('[CH3:12][C@H:77]([OH:52])[C:5](=[O:6])[O:7][CH3:9].[OH2:24] |&12:1|')
    rxn = ReactionContainer(reactants=[salt, acid, alcohol], agents=[smiles('[NH3:27]~[BH3:22]')],
                            products=[ester])
    record = pach(rxn, strict=True)
    _assert_mapped_reaction(record, exact=True)
    after = _assert_mapped_reaction(record)
    (group,) = after.reactants[1].stereo_groups()
    assert list(after.products[0].stereo_groups()) == [group]
