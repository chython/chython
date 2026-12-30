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
"""Salt splitting, charge repair, decomposition and the table behind them.

`split_salts` acts on all 93 `[M]` metals, kept safe by an all-or-nothing test per cation atom, so the
refusals matter as much as the splits. `decompose_salts` assigns roles on a normalized copy.
`without_stabilizers` selects whole components from the original drawing.
"""
from itertools import permutations
from pytest import mark, raises
# `__all__` and not the package object: `from ... import chemistry` would execute the facade, which
# `test_dependency_direction.py` ratchets against.
from .. import (ACID_CLASSES, BASE_CLASSES, CATION_CLASSES, ComponentRow, DEFAULT_STABILIZER_CLASSES,
                SOLVATE_CLASSES, SOLVENT_CLASSES, __all__ as CHEMISTRY_ALL, component_key,
                decompose_salts, fix_salt_charges, implicify_hydrogens, neutralize, split_salts)
from .. import _salts
from .._tables import (SALT_CLASSES, SALT_MATCHES, salts_rows, salts_rows_by_klass,
                       salts_species_keys, salts_table_text)
from ...core import REFUSED, REPAIRED, MoleculeContainer, read_smiles as smiles


# split_salts


def test_the_metals_chython_two_left_alone_now_split():
    """Zn, Al, Ag, Bi and Fe carboxylates split, and to the right metal charge.

    The three acetates of the aluminium salt print as ONE string three times: the canonical order is
    per component, so two isomorphic components cannot come out spelled differently.
    """
    for s, expect in [
            ('CC(=O)O[Na]', 'C(C)([O-])=O.[Na+]'),
            ('CC(=O)O[Zn]OC(C)=O', 'C(C)([O-])=O.C(C)([O-])=O.[Zn+2]'),
            ('[Ag]OC(C)=O', 'C(C)([O-])=O.[Ag+]'),
            ('[Al](OC(C)=O)(OC(C)=O)OC(C)=O', 'C(C)([O-])=O.C(C)([O-])=O.C(C)([O-])=O.[Al+3]'),
            ('[Bi](OC(C)=O)(OC(C)=O)OC(C)=O', 'C(C)([O-])=O.C(C)([O-])=O.C(C)([O-])=O.[Bi+3]'),
            ('CC(=O)O[Zn]Cl', 'C(C)([O-])=O.[Cl-].[Zn+2]'),            # two different acceptor rows
            ('[Na][Cl]', '[Na+].[Cl-]'),
            ('OP(=O)(O[Na])O[Na]', '[O-]P(=O)(O)[O-].[Na+].[Na+]')]:
        m = smiles(s)
        assert split_salts(m) is True, s
        assert format(m) == expect, s


def test_an_alkoxide_drawn_with_the_metal_bonded_splits():
    """The drawn O-metal bond states the alkoxide, so there is nothing left to disambiguate and
    `salts:alkoxide` reads it.  Silicon and boron are outside `[M]`, so a silyl ether is untouched."""
    for s, expect in [('CCO[Na]', 'C(C)[O-].[Na+]'),                          # sodium ethoxide
                      ('CC(C)(C)O[K]', 'C(C)([O-])(C)C.[K+]'),                # potassium tert-butoxide
                      ('CCS[K]', 'C(C)[S-].[K+]'),                            # potassium ethanethiolate
                      ('C[Si](C)(C)O[Na]', 'C[Si]([O-])(C)C.[Na+]'),          # sodium trimethylsilanolate
                      ('CCO[Mg]OCC', 'C(C)[O-].C(C)[O-].[Mg+2]')]:
        m = smiles(s)
        assert split_salts(m) is True, s
        assert format(m) == expect, s
    for s in ['CCOCC', 'CSC', 'CCO[Si](C)(C)C', 'CCOB(OCC)OCC']:              # no metal, no acceptor
        m = smiles(s)
        before = m.canonical_bytes
        assert split_salts(m) is False, s
        assert m.canonical_bytes == before, s


def test_the_atom_count_never_changes():
    """Splitting an ionic bond preserves every atom."""
    for s in ['CC(=O)O[Na]', 'CC(=O)O[Zn]OC(C)=O', '[Al](OC(C)=O)(OC(C)=O)OC(C)=O', '[Na][Cl]']:
        m = smiles(s)
        n = len(m)
        split_salts(m)
        assert len(m) == n, s


def test_a_ligand_that_is_not_an_acceptor_refuses_the_whole_atom():
    """The all-or-nothing test is per atom: cisplatin's two chlorides are acceptor rows and its two
    ammines are not, so a per-bond rule would half-split it.  Nothing is cut."""
    for s in ['N[Pt](N)(Cl)Cl',                                       # cisplatin
              '[Fe]1(C2C=CC=C2)C2C=CC=C12',                           # ferrocene
              '[Fe](C#[O+])(C#[O+])(C#[O+])(C#[O+])C#[O+]']:          # iron pentacarbonyl
        m = smiles(s)
        before = m.canonical_bytes
        log = m.log
        assert split_salts(m) is False, s
        assert m.canonical_bytes == before, f'{s} was modified'
        assert len(log.refused()) == 1
        assert 'matches no acceptor row' in log.refused()[0]


def test_a_dative_bond_exempts_the_atom_and_does_not_trigger_it():
    """Order 8 exempts, it does not trigger: `standardize()` installs it to record coordination that
    must be preserved, so "order 8 means salt" would undo the pass that ran before."""
    m = smiles('[Fe]~N(C)(C)C')
    log = m.log
    assert split_salts(m) is False
    assert len(log.refused()) == 1
    assert 'dative (order 8)' in log.refused()[0]
    assert 'must be preserved' in log.refused()[0]


def test_an_untabulated_resulting_charge_refuses_the_atom_before_anything_is_cut():
    """A resulting charge outside the tabulated set refuses the whole atom, and the allowed set is
    named in the message.  Nothing is left half-split."""
    m = smiles('[W](OC(C)=O)(OC(C)=O)(OC(C)=O)(OC(C)=O)(OC(C)=O)OC(C)=O')
    before = m.canonical_bytes
    log = m.log
    assert split_salts(m) is False
    assert m.canonical_bytes == before, 'the molecule was left half-split'
    assert 'would leave it at charge 6' in log.refused()[0]
    assert '1, 2, 3, 4' in log.refused()[0], 'the message does not name the tabulated set'


def test_an_implicit_hydrogen_on_the_cation_refuses_it():
    """Cutting bonds and adding charge with an uncounted hydrogen on the atom would report a valence
    nobody stated."""
    m = smiles('[AlH2]OC(C)=O')
    log = m.log
    assert split_salts(m) is False
    assert 'carries 2 implicit hydrogen(s)' in log.refused()[0]


def test_all_or_nothing_is_per_atom_and_not_per_molecule():
    """One molecule, one metal that splits and one that refuses, both answers in the same log."""
    m = smiles('CC(=O)O[Na].N[Pt](N)(Cl)Cl')
    log = m.log
    assert split_salts(m) is True
    assert format(m) == 'N[Pt](Cl)(N)Cl.C(C)([O-])=O.[Na+]'
    assert len(log.repaired()) == 1
    assert len(log.refused()) == 1


def test_an_already_ionic_salt_and_an_inner_salt_are_left_alone():
    """Nothing to cut, and an inner salt never enters: it has no `[M]`, so no cation row claims it."""
    for s in ['CC(=O)[O-].[Na+]', '[NH3+]CC(=O)[O-]', 'C[Si](C)(C)Cl', 'CC(=O)O']:
        m = smiles(s)
        before = m.canonical_bytes
        assert split_salts(m) is False, s
        assert m.canonical_bytes == before


def test_splitting_is_idempotent():
    """The second call has nothing left to cut and says so."""
    m = smiles('CC(=O)O[Zn]OC(C)=O')
    assert split_salts(m) is True
    assert split_salts(m) is False


def test_split_salts_logs_repaired_because_the_drawing_was_wrong():
    """A covalent bond from sodium to a carboxylate oxygen is a mis-drawing, so REPAIRED."""
    m = smiles('CC(=O)O[Na]')
    log = m.log
    split_salts(m)
    assert len(log) == 1
    assert log[0].severity == REPAIRED
    assert log[0].rule == 'salts:metal'
    assert log[0].atoms == (5, 4)


def test_the_stage_is_the_pass_name():
    m = smiles('CC(=O)O[Na]')
    split_salts(m)
    assert m.log[0].stage == 'split-salts'


# the keep surface: row id, class or element symbol


def test_keep_protects_a_cation_from_splitting_too():
    for keep in [['Na'], ['salts:metal']]:
        m = smiles('CC(=O)O[Na]')
        assert split_salts(m, keep=keep) is False, keep
        assert format(m) == '[Na]OC(=O)C'
    # ... and naming a different element does not
    m = smiles('CC(=O)O[Na]')
    assert split_salts(m, keep=['K']) is True


def test_keeping_an_acceptor_row_refuses_the_cation_that_needed_it():
    """`keep=['salts:oxo-acid']` means "carboxylate O is not an acceptor", so the sodium fails the
    all-or-nothing test rather than half-splitting."""
    m = smiles('CC(=O)O[Na]')
    log = m.log
    assert split_salts(m, keep=['salts:oxo-acid']) is False
    assert 'matches no acceptor row' in log.refused()[0]


def test_a_class_name_reaches_every_row_of_that_class():
    """A class name saves a caller from naming rows one by one and going stale each time the table
    grows.  Only the two embed classes name an atom; a class with no atom leaves the split alone."""
    for keep in [['metal_cation'], ['charge_acceptor']]:
        m = smiles('CC(=O)O[Na]')
        assert split_salts(m, keep=keep) is False, keep
    # a class that names no atom leaves the split alone
    m = smiles('CC(=O)O[Na]')
    assert split_salts(m, keep=['water']) is True


def test_there_is_no_strip_keyword():
    """Nothing here deletes a component, so there is nothing for a second selector to protect against."""
    with raises(TypeError):
        split_salts(smiles('CC(=O)O[Na]'), strip=['salts:water'])


def test_a_molecule_in_keep_is_refused_with_the_reason():
    """There is no component to compare one against here, so it is refused rather than silently
    ignored -- a caller who wrote it believes something is protected."""
    with raises(ValueError) as e:
        split_salts(smiles('CC(=O)O[Na]'), keep=[smiles('Cl')])
    assert 'names a whole COMPONENT' in str(e.value)
    assert "keep=['Na']" in str(e.value), 'the refusal does not say what to write instead'
    assert "keep=['metal_cation']" in str(e.value)


def test_a_keep_item_of_the_wrong_kind_is_refused_at_the_boundary():
    with raises(TypeError) as e:
        split_salts(smiles('CC(=O)O[Na]'), keep=[11])
    assert 'row ids, classes or element symbols' in str(e.value)

    with raises(ValueError) as e:
        split_salts(smiles('CC(=O)O[Na]'), keep=['Unobtainium'])
    assert 'a row id' in str(e.value) and 'a class' in str(e.value)


def test_a_typo_in_a_row_id_is_refused():
    """A typo must not be a silent no-op: a caller who wrote it believes something is protected."""
    with raises(ValueError) as e:
        split_salts(smiles('CC(=O)O[Na]'), keep=['salts:not-a-row'])
    assert 'no such row' in str(e.value)
    with raises(ValueError):
        split_salts(smiles('CC(=O)O[Na]'), keep=['salts:METAL'])     # case matters, and so does the check


# getting the pieces, which is composition and not a third pass


def test_split_alone_misses_a_salt_that_was_drawn_covalently():
    """`split()` reports the components a molecule already has, so `CC(=O)O[Na]` is one and a corpus
    filtered on `len(m.split()) == 1` keeps it.  `split()`'s own docstring must point at `split_salts`,
    since that pointer is how a caller finds the pass that fixes it."""
    m = smiles('CC(=O)O[Na]')
    assert len(m.split()) == 1, 'split() started cutting ionic bonds, which is not its job'
    assert 'split_salts' in MoleculeContainer.split.__doc__, \
        'split() no longer points at the pass that fixes this, so nobody will find it'

    working = m.copy()
    split_salts(working)
    parts = working.split()
    assert [format(p) for p in parts] == ['C(C)([O-])=O', '[Na+]']
    assert max(parts, key=len).canonical_bytes == smiles('CC(=O)[O-]').canonical_bytes
    assert m.canonical_bytes == smiles('CC(=O)O[Na]').canonical_bytes, 'the copy did not protect it'


def test_split_already_hands_back_new_molecules():
    """New objects, stereo intact, source numbering."""
    m = smiles('C[C@H](N)C(=O)[O-].[Na+]')
    parts = m.split()
    assert isinstance(parts, list) and len(parts) == 2
    assert all(isinstance(p, MoleculeContainer) for p in parts)
    assert all(p is not m for p in parts)
    parent = max(parts, key=len)
    assert parent.canonical_bytes == smiles('C[C@H](N)C(=O)[O-]').canonical_bytes, 'stereo was lost'
    assert parent.canonical_bytes != smiles('C[C@@H](N)C(=O)[O-]').canonical_bytes


def test_an_inner_salt_is_one_piece_either_way():
    """Glycine has no cation to cut, so the composition agrees with a bare `split()` on it."""
    m = smiles('[NH3+]CC(=O)[O-]')
    assert split_salts(m) is False
    assert len(m.split()) == 1


# decompose_salts: the default split


def test_decompose_salts_changes_nothing_and_logs_nothing():
    for s in ('NCC(=O)O.OC(=O)C(F)(F)F', 'CC(=O)O[Na].O', 'N[Pt](N)(Cl)Cl', 'Cl'):
        m = smiles(s)
        log, before = m.log, bytes(m.canonical_bytes)
        m.decompose_salts()
        assert bytes(m.canonical_bytes) == before, s
        assert not len(log), s


def test_the_salt_methods_are_explicit_and_never_delete_components():
    mol = smiles('CC(=O)O[Na].O')
    assert callable(mol.split_salts) and callable(mol.decompose_salts) and callable(mol.fix_salt_charges)
    for gone in ('split_ionic', 'strip_salts', 'salt_composition'):
        assert not hasattr(mol, gone), f'{gone} still resolves'
        assert gone not in CHEMISTRY_ALL, f'{gone} is still on the package'
    assert set(_salts.__all__) == {'ComponentRow', 'DEFAULT_STABILIZER_CLASSES', 'SaltComposition',
                                   'component_key', 'decompose_salts', 'fix_salt_charges', 'split_salts'}


def test_two_enantiomers_drawn_together_are_two_parents():
    """Parents are per component, not per canonical constitution: a racemate drawn as two components is
    two compounds, and collapsing them would report a stoichiometry that was not drawn."""
    r = smiles('N[C@@H](C)C(=O)O.N[C@H](C)C(=O)O').decompose_salts()
    assert len(r.parents) == 2


#: (record, parents, stabilizer row ids).  A parent is named by the spelling the NORMALIZED probe holds --
#: neutralized, so a drawn acetate is acetic acid here and an intrinsic `[Na+]` is still `[Na+]`.  Public
#: compounds throughout.
COMPOSITIONS = (
    ('CC(=O)Oc1ccccc1C(=O)O.O', ('CC(=O)Oc1ccccc1C(=O)O',), ('salts:water',)),
    ('CCN.Cl', ('CCN',), ('salts:hcl',)),
    ('c1ccncc1.OC(=O)C(F)(F)F', ('c1ccncc1',), ('salts:tfa',)),
    ('CC(=O)[O-].[Na+]', ('CC(=O)O', '[Na+]'), ()),
    ('CC(=O)O[Na]', ('CC(=O)O', '[Na+]'), ()),
    ('CC(=O)O.[Na+]', ('CC(=O)O', '[Na+]'), ()),
    ('CC(=O)O.[Na]', ('CC(=O)O', '[Na]'), ()),
    ('C[N+](C)(C)C.[Cl-]', ('C[N+](C)(C)C', 'Cl'), ()),
    ('CC[B-](F)(F)F.[K+]', ('CC[B-](F)(F)F', '[K+]'), ()),
    ('CCCS([O-])(=O)=O.[Na+].O', ('CCCS(O)(=O)=O', '[Na+]'), ('salts:water',)),
    ('[Na]', ('[Na]',), ()),
    ('CCBr.[Zn]', ('CCBr', '[Zn]'), ()),
    ('c1ccccc1.CC(=O)Oc1ccccc1C(=O)O', ('c1ccccc1', 'CC(=O)Oc1ccccc1C(=O)O'), ()),
    ('CCO.CCCO', ('CCO', 'CCCO'), ()),
    ('O.C1CCOC1', ('O', 'C1CCOC1'), ()),
    ('CC(=O)O', ('CC(=O)O',), ()),
    ('O', ('O',), ()),
)


def _canonical(spelling):
    mol = smiles(spelling)
    mol.thiele()
    return format(mol, '!s')


@mark.parametrize('spelling, parents, stabilizers', COMPOSITIONS)
def test_the_default_split_is_the_table(spelling, parents, stabilizers):
    answer = smiles(spelling).decompose_salts()
    assert sorted(format(row.molecule, '!s') for row in answer.parents) == \
        sorted(_canonical(p) for p in parents)
    assert sorted(row.species for row in answer.stabilizers) == sorted(stabilizers)


def test_every_component_gets_exactly_one_row_and_one_role():
    answer = smiles('CCCS([O-])(=O)=O.[Na+].O').decompose_salts()
    assert len(answer.components) == 3
    assert {row.role for row in answer.components} == {'parent', 'stabilizer'}
    assert len(answer.parents) + len(answer.stabilizers) == len(answer.components)
    # `atoms` partitions the caller's heavy atoms: 7 in the sulfonate, the sodium, the water
    assert sorted(n for row in answer.components for n in row.atoms) == list(range(1, 10))


def test_the_row_carries_the_shape_and_both_charges():
    answer = smiles('CC(=O)[O-].[Na+]').decompose_salts()
    acetate, sodium = sorted(answer.components, key=lambda row: row.heavy_atoms, reverse=True)
    assert (acetate.heavy_atoms, acetate.carbon_count, acetate.ring_count) == (4, 2, 0)
    assert (acetate.charge, acetate.residual_charge) == (-1, 0)
    assert (sodium.charge, sodium.residual_charge) == (1, 1)
    assert sodium.is_lone_metal and not acetate.is_lone_metal
    assert sodium.species == 'salts:metal' and sodium.klass == 'metal_cation'


def test_is_lone_metal_is_charge_blind_across_all_four_spellings():
    for spelling in ('CC(=O)[O-].[Na+]', 'CC(=O)O[Na]', 'CC(=O)O.[Na+]', 'CC(=O)O.[Na]'):
        answer = smiles(spelling).decompose_salts()
        assert [row.is_lone_metal for row in answer.components].count(True) == 1, spelling
        assert not answer.stabilizers, spelling


def test_a_counter_ion_of_an_intrinsic_charge_stays():
    # the chloride is drawn -1 and the record's intrinsic charge is +1, so it is on duty
    answer = smiles('C[N+](C)(C)C.[Cl-]').decompose_salts()
    assert len(answer.parents) == 2 and not answer.stabilizers
    # the same chloride beside an ammonium that HAS a neutral form is a stabilizer
    answer = smiles('CC[NH3+].[Cl-]').decompose_salts()
    assert [row.species for row in answer.stabilizers] == ['salts:hcl']


QUAT = 'C[N+](C)(C)C'


@mark.parametrize('drawn, fixed, removable', [
    ('Cl', '[Cl-]', {}),
    ('CC(O)=O', 'CC([O-])=O', {}),
    ('C#N', '[C-]#N', {}),
    ('SC#N', '[S-]C#N', {}),
    ('Cl.CC(O)=O', '[Cl-].CC(O)=O', {'salts:acetic': 1}),
    ('Cl.F', '[Cl-].F', {'salts:hf': 1}),
    ('Cl.Cl', '[Cl-].Cl', {'salts:hcl': 1}),
    ('O', '[OH-]', {}),
    ('O.O', '[OH-].O', {'salts:water': 1}),
    ('Cl.O', '[Cl-].O', {'salts:water': 1}),
    ('CC(O)=O.O', 'CC([O-])=O.O', {'salts:water': 1}),
    ('CS(O)(=O)=O.CC(O)=O', 'CS([O-])(=O)=O.CC(O)=O', {'salts:acetic': 1}),
])
def test_counter_ion_assignment_precedes_charge_repair(drawn, fixed, removable):
    mol = smiles(f'{QUAT}.{drawn}')
    before = mol.to_bytes()
    original = mol.decompose_salts()
    assert mol.to_bytes() == before and not mol.log
    assert {'charge_unbalanced', 'ion_pair'} <= original.tags
    assert 'ambiguous_salt' not in original.tags
    assert original.equivalents_by_species() == removable
    assert ('hydrate' in original.tags) == ('salts:water' in removable)
    assert len(original.parents) == 2
    assert int(original.without_stabilizers()) == 1
    assert mol.fix_salt_charges() is True
    assert mol == smiles(f'{QUAT}.{fixed}') and int(mol) == 0
    assert original.drawing.to_bytes() == before
    assert mol.fix_salt_charges() is False
    repaired = mol.decompose_salts()
    assert 'charge_unbalanced' not in repaired.tags
    assert ('hydrate' in repaired.tags) == ('salts:water' in removable)
    assert repaired.equivalents_by_species() == removable
    assert int(repaired.without_stabilizers()) == 0
    assert {row.atoms for row in original.parents} == {row.atoms for row in repaired.parents}


@mark.parametrize('drawn, fixed', [
    (f'{QUAT}.Cl', f'{QUAT}.[Cl-]'),
    (f'{QUAT}.O', f'{QUAT}.[OH-]'),
    (f'{QUAT}.O.O', f'{QUAT}.[OH-].O'),
    (f'{QUAT}.Cl.CC(O)=O', f'{QUAT}.[Cl-].CC(O)=O'),
    ('CCCC[N+](CCCC)(CCCC)CCCC.OC(=O)C(F)(F)F', 'CCCC[N+](CCCC)(CCCC)CCCC.[O-]C(=O)C(F)(F)F'),
    ('C[n+]1ccccc1.Cl', 'C[n+]1ccccc1.[Cl-]'),
    ('C[P+](C)(C)C.Br', 'C[P+](C)(C)C.[Br-]'),
    (f'{QUAT}.[Na+].Cl.Cl', f'{QUAT}.[Na+].[Cl-].[Cl-]'),
    (f'{QUAT}.[Na].Cl.Cl', f'{QUAT}.[Na+].[Cl-].[Cl-]'),
    (f'{QUAT}.[K+].Cl.CCO', f'{QUAT}.[K+].[Cl-].CC[O-]'),
])
def test_automatic_salt_repair_matches_the_standalone_pass(drawn, fixed):
    expected = smiles(fixed)
    for method in ('fix_salt_charges', 'standardize', 'canonicalize'):
        mol = smiles(drawn)
        charges = {n: mol.charge_of(n) for n in mol}
        assert getattr(mol, method)()
        assert mol.canonical_bytes == expected.canonical_bytes
        assert not int(mol) and not mol.check_valence()
        assert not int(mol.decompose_salts().without_stabilizers())
        stage = 'fix-salt-charges' if method == 'fix_salt_charges' else 'standardize'
        repairs = [r for r in mol.log if r.rule.startswith('salts:')]
        changed = sorted(n for n in mol if charges[n] != mol.charge_of(n))
        assert sorted(n for r in repairs for n in r.atoms) == changed
        assert all(r.stage == stage and r.severity == REPAIRED for r in repairs)
        assert not getattr(mol, method)() and not mol.fix_salt_charges()


@mark.parametrize('metal, ion, drawn, fixed', [
    ('[Na]', '[Na+]', 'C[N+](C)(CS(=O)(=O)O)CS(=O)(=O)O', 'C[N+](C)(CS(=O)(=O)[O-])CS(=O)(=O)[O-]'),
    ('[Li]', '[Li+]', 'C[N+](C)(C)COP(=O)(O)O', 'C[N+](C)(C)COP(=O)([O-])[O-]'),
    ('[K].[K]', '[K+].[K+]', 'C[N+](CC(O)=O)(CC(O)=O)CC(O)=O', 'C[N+](CC([O-])=O)(CC([O-])=O)CC([O-])=O'),
    ('[Na+]', '[Na+]', 'C[N+](CS(=O)(=O)O)(CS(=O)(=O)O)CC(=O)O',
     'C[N+](CS(=O)(=O)[O-])(CS(=O)(=O)[O-])CC(=O)O'),
])
def test_a_cation_can_supply_acid_sites_for_itself_and_a_metal(metal, ion, drawn, fixed):
    expected = smiles(f'{fixed}.{ion}')
    for text in (f'{drawn}.{metal}.O', f'O.{metal}.{drawn}'):
        for method in ('fix_salt_charges', 'standardize', 'canonicalize'):
            mol = smiles(text)
            before = mol.decompose_salts()
            assert {'metal_salt', 'hydrate'} <= before.tags
            assert before.equivalents_by_species() == {'salts:water': 1}
            assert getattr(mol, method)()
            assert not int(mol) and not mol.check_valence()
            assert mol.decompose_salts().without_stabilizers() == expected
            assert not getattr(mol, method)()


@mark.parametrize('text', [
    'C[N+]([C@H](C)C(=O)O)([C@@H](C)C(=O)O)CC(=O)O.[Na].O',
    'C([C@H](C)OP(=O)(O)O)([C@@H](C)OP(=O)(O)O)OP(=O)(O)O.[Na].O',
])
def test_stereo_cannot_move_a_charge_between_inequivalent_acid_sites(text):
    # Stereo can distinguish the two equivalent arms. It must not change
    # whether the constitutionally distinct third site loses a proton.
    forms = set()
    for drawing in (text, text.replace('@', ''), text.replace('@@', '@')):
        mol = smiles(drawing)
        assert mol.canonicalize() and not int(mol)
        assert mol.decompose_salts().equivalents_by_species() == {'salts:water': 1}
        mol.clean_stereo()
        forms.add(mol.canonical_bytes)
    assert len(forms) == 1


def test_reversing_meso_tartrate_does_not_change_which_end_takes_the_sodium():
    left = smiles('OC(=O)[C@H](O)[C@H](O)C(=O)O.[Na]')
    right = smiles('OC(=O)[C@@H](O)[C@@H](O)C(=O)O.[Na]')
    assert left == right
    for m in (left, right):
        assert m.fix_salt_charges() and not int(m)
        assert not m.canonicalize()
    assert left == right


@mark.parametrize('acid', ['C[N+](C)(CS(=O)(=O)O)CS(=O)(=O)O[2H]', 'C[N+](C)(C)CC(O)=O'])
def test_an_incomplete_metal_salt_of_a_cation_stays_intact(acid):
    m = smiles(acid + '.[Na]')
    before = m.to_bytes()
    assert not m.fix_salt_charges() and m.to_bytes() == before
    assert m.log.refused() and not m.log.repaired()


@mark.parametrize('drawn, fixed', [
    ('[Zn+2].Cl.Cl.C[N+]#N', '[Zn+2].[Cl-].[Cl-].C[N+]#N'),
    (f'[Cu+].[Cu+].I.I.{QUAT}', f'[Cu+].[Cu+].[I-].[I-].{QUAT}'),
    ('[Li+].Cl.N~[Cu+]', '[Li+].[Cl-].N~[Cu+]'),
    ('[Na].O=C(O)CN~[Cu+]', '[Na+].O=C([O-])CN~[Cu+]'),
])
def test_a_complete_metal_salt_can_coexist_with_an_unbalanced_cation(drawn, fixed):
    for method in ('fix_salt_charges', 'standardize', 'canonicalize'):
        mol = smiles(drawn)
        assert getattr(mol, method)() and mol == smiles(fixed)
        assert int(mol) == 1 and not mol.check_valence()
        result = mol.decompose_salts()
        assert 'charge_unbalanced' in result.tags and result.without_stabilizers() == mol
        assert not getattr(mol, method)()


def test_a_charged_complex_takes_its_full_set_of_halides_without_changing_coordination():
    mol = smiles('[Cu+2]~N.Cl.Cl')
    assert mol.fix_salt_charges() and mol == smiles('[Cu+2]~N.[Cl-].[Cl-]')
    assert not mol.canonicalize() and not mol.check_valence()


@mark.parametrize('text', ['[Cu+2]~N.Cl', '[Zn+2].Cl.Cl.[NH4+]', '[Na].O=C(O)CN~[Cu+].O'])
def test_a_complex_with_an_incomplete_or_ambiguous_set_of_donors_is_left_alone(text):
    mol = smiles(text)
    before = mol.to_bytes()
    assert not mol.fix_salt_charges() and mol.to_bytes() == before


@mark.parametrize('metal', ['[Zn]', '[Zn+2]'])
def test_one_chloride_is_insufficient_for_zinc_beside_another_cation(metal):
    mol = smiles(f'{metal}.Cl.{QUAT}')
    before = mol.to_bytes()
    assert not mol.fix_salt_charges() and mol.to_bytes() == before


def test_an_amino_acid_sodium_salt_does_not_keep_an_unpaired_ammonium():
    expected = smiles('NCC(N)C(=O)[O-].[Na+]')
    for text in ('[NH3+]CC([NH3+])C(=O)O[Na]', '[NH3+]CC(N)C(=O)O.[Na+]', 'NCC(N)C(=O)O.[Na+]'):
        mol = smiles(text)
        mol.split_salts()
        assert mol.fix_salt_charges() and mol == expected
        assert not mol.canonicalize() and not mol.check_valence()


@mark.parametrize('acid', ['NCC(O)=O', '[NH3+]CC(O)=O', '[NH3+]CC([O-])=O'])
def test_water_stays_a_hydrate_of_sodium_glycinate(acid):
    expected = smiles('[Na+].NCC([O-])=O')
    for metal in ('[Na]', '[Na+]'):
        for method in ('fix_salt_charges', 'canonicalize'):
            m = smiles(f'{acid}.O.{metal}')
            assert m.decompose_salts().equivalents_by_species() == {'salts:water': 1}
            assert getattr(m, method)() and not int(m)
            assert m.decompose_salts().without_stabilizers() == expected
            assert not m.check_valence() and not m.canonicalize()


@mark.parametrize('parts', ['Cl.Br', 'CCO', '[K+].CCO', '[K+].CCO.CCO', '[Na].Cl', '[Na+].Cl', '[Na+].Cl.Cl.Br'])
def test_automatic_salt_repair_leaves_uncertain_or_incomplete_pairs_intact(parts):
    for method in ('fix_salt_charges', 'standardize', 'canonicalize'):
        mol = smiles(f'{QUAT}.{parts}')
        before = mol.to_bytes()
        assert not getattr(mol, method)()
        assert mol.to_bytes() == before
        assert mol.log.refused() and not mol.log.repaired()
        result = mol.decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES)
        assert {'ambiguous_salt', 'charge_unbalanced'} <= result.tags
        assert result.without_stabilizers() == mol


@mark.parametrize('acid, anion', [('Cl', '[Cl-]'), ('CC(O)=O', 'CC([O-])=O')])
def test_ammonium_salt_repair_precedes_proton_transfer(acid, anion):
    drawn = smiles(f'[NH4+].{acid}.O')
    fixed = smiles(f'[NH4+].{anion}.O')
    for method in ('fix_salt_charges', 'standardize'):
        mol = drawn.copy()
        assert getattr(mol, method)() and mol == fixed
        assert not getattr(mol, method)()
    for mol in (drawn, fixed):
        result = mol.decompose_salts()
        assert 'ammonium_salt' in result.tags and 'ambiguous_salt' not in result.tags
        assert result.equivalents_by_species() == {'salts:water': 1}
        assert mol.canonicalize() and mol == smiles(f'N.{acid}.O')
        assert not mol.canonicalize()
        assert mol.decompose_salts().without_stabilizers() == smiles(f'N.{acid}')


@mark.parametrize('other, partners', [(QUAT, 'Cl.O'), ('[K+]', 'Cl.CCO'), ('[Na+]', 'Cl.[Cl-]'),
                                     ('[Mg+2]', 'Cl.OS(=O)(=O)O')])
def test_mixed_ammonium_salts_keep_the_same_partners_before_and_after_repair(other, partners):
    wide = DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES
    mol = smiles(f'[NH4+].{other}.{partners}')
    drawn = mol.decompose_salts(classes=wide)
    assert mol.standardize() and not int(mol)
    fixed = mol.decompose_salts(classes=wide)
    assert 'ammonium_salt' in drawn.tags and 'ambiguous_salt' not in drawn.tags
    assert drawn.tags - {'charge_unbalanced'} == fixed.tags
    assert not drawn.stabilizers and not fixed.stabilizers


def test_ammonium_requires_an_acid_and_leaves_ambiguous_candidates_intact():
    for record in ('[NH4+].Cl.Br', '[NH4+].[NH4+].Cl.O'):
        mol = smiles(record)
        assert not mol.standardize() and not mol.canonicalize()
        result = mol.decompose_salts()
        assert {'ammonium_salt', 'ambiguous_salt', 'charge_unbalanced'} <= result.tags
        assert not result.stabilizers
    for record in ('[NH4+].O', 'N.O', 'N.Cl', 'CC[NH3+].O'):
        mol = smiles(record)
        assert not mol.standardize() and not mol.canonicalize()


def test_counter_ion_priority_is_independent_of_component_order_and_selection():
    for parts in permutations((QUAT, 'CC(O)=O', 'O', 'Cl')):
        mol = smiles('.'.join(parts))
        for classes in ((), ('mineral_acid',), DEFAULT_STABILIZER_CLASSES):
            result = mol.decompose_salts(classes=classes)
            assert any(row.species == 'salts:hcl' for row in result.parents)
        fixed = mol.copy()
        assert fixed.fix_salt_charges() and mol.canonicalize()
        assert mol == fixed == smiles(f'{QUAT}.CC(O)=O.O.[Cl-]')
        assert mol.decompose_salts().without_stabilizers() == smiles(f'{QUAT}.[Cl-]')


def test_an_unlisted_acid_takes_priority_over_water_even_if_selected_for_removal():
    mol = smiles(f'{QUAT}.CCC(=O)O.O')
    result = mol.decompose_salts(discardable='CCC(=O)O')
    assert result.equivalents_by_species(include_untabulated=True) == {'salts:water': 1}
    assert mol.fix_salt_charges()
    assert mol.decompose_salts(discardable='CCC(=O)O').without_stabilizers() == smiles(f'{QUAT}.CCC(=O)[O-]')


def test_organic_solvents_stay_with_an_unpaired_permanent_cation():
    wide = DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES
    for row in salts_rows():
        if row.klass not in SOLVENT_CLASSES:
            continue
        mol = smiles(f'{QUAT}.{row.pattern}')
        before = mol.to_bytes()
        result = mol.decompose_salts(classes=wide)
        assert {'ambiguous_salt', 'charge_unbalanced', 'solvate'} <= result.tags, row.id
        assert not result.stabilizers and result.without_stabilizers() == mol, row.id
        assert not mol.log and not mol.fix_salt_charges(), row.id
        assert mol.to_bytes() == before, row.id


@mark.parametrize('record', ['CCO.C[n+]1ccccc1.CCO', 'C[P+](C)(C)C.CCO.CC#N',
                             'C[N+](C)(C)CC[N+](C)(C)C.[Cl-].CCO', '[Mg+2].[Cl-].CC#N',
                             '[K+].CC#N.CCBr', '[Mg+2].CCO', f'{QUAT}.[K+].CCO'])
def test_uncovered_charge_protects_solvents_selected_by_name(record):
    mol = smiles(record)
    result = mol.decompose_salts(discardable=('CCO', 'CC#N'))
    assert {'ambiguous_salt', 'charge_unbalanced'} <= result.tags
    assert result.without_stabilizers() == mol and not result.equivalents_by_species()
    assert not mol.fix_salt_charges() and mol == result.drawing


@mark.parametrize('parent', [f'{QUAT}.[Cl-]', f'{QUAT}.CC[O-]', f'{QUAT}.Cl', f'{QUAT}.O', 'CCN', 'CC[NH3+]'])
def test_solvent_can_leave_a_paired_cation_or_an_amine(parent):
    mol = smiles(f'{parent}.CCO')
    result = mol.decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES)
    assert 'ambiguous_salt' not in result.tags
    assert result.equivalents_by_species() == {'salts:ethanol': 1}
    assert result.without_stabilizers() == smiles(parent)


@mark.parametrize('acids', ['Cl.Br', 'Br.Cl', 'Cl.I', 'Cl.[H]Br', 'CC(O)=O.OC=O'])
def test_distinct_acids_of_equal_strength_are_ambiguous(acids):
    mol = smiles(f'{QUAT}.{acids}')
    result = mol.decompose_salts()
    assert 'ambiguous_salt' in result.tags and not result.stabilizers
    assert result.without_stabilizers() == mol
    assert not mol.log
    assert not mol.fix_salt_charges() and mol == result.drawing
    assert mol.log.refused()


@mark.parametrize('other', ['CCN.Cl', 'CCN(CC)CC.Cl', 'OC(=O)C(O)CC(O)=O', 'OB(O)O'])
def test_competing_base_or_uncertain_acid_site_blocks_repair_and_hydroxide_fallback(other):
    mol = smiles(f'{QUAT}.{other}.O')
    result = mol.decompose_salts()
    assert 'ambiguous_salt' in result.tags
    assert result.equivalents_by_species() == {'salts:water': 1}
    assert not mol.fix_salt_charges()
    assert mol == result.drawing and mol.log.refused()


@mark.parametrize('acid', ['[H]Cl', '[2H]Cl', '[H]O[H]', '[H]OC(=O)C'])
def test_charge_repair_never_removes_a_drawn_hydrogen(acid):
    mol = smiles(f'{QUAT}.{acid}')
    before = mol.to_bytes()
    assert not mol.decompose_salts().stabilizers
    assert not mol.fix_salt_charges() and not mol.standardize()
    assert mol.to_bytes() == before and mol.log.refused()


def test_canonicalization_folds_ordinary_hydrogens_before_salt_repair_and_keeps_isotopes():
    mol = smiles(f'{QUAT}.[H]Cl')
    assert mol.canonicalize() and mol == smiles(f'{QUAT}.[Cl-]')
    labelled = smiles(f'{QUAT}.[2H]Cl')
    before = labelled.to_bytes()
    assert not labelled.canonicalize() and labelled.to_bytes() == before


@mark.parametrize('implicit, explicit, ion', [('Cl', '[H]Cl', '[Cl-]'), ('O', '[H]O[H]', '[OH-]')])
def test_equivalent_copies_prefer_an_implicit_proton_in_either_order(implicit, explicit, ion):
    for first, second in permutations((implicit, explicit)):
        mol = smiles(f'{QUAT}.{first}.{second}')
        result = mol.decompose_salts()
        assert result.without_stabilizers() == smiles(f'{QUAT}.{implicit}')
        assert mol.fix_salt_charges()
        assert mol == smiles(f'{QUAT}.{ion}.{explicit}')
        assert mol.decompose_salts().without_stabilizers() == smiles(f'{QUAT}.{ion}')


@mark.parametrize('acid', ['[H]OS(=O)(=O)O', 'OS(=O)(=O)O[H]'])
def test_equivalent_sites_use_the_implicit_proton_without_moving_explicit_hydrogen(acid):
    mol = smiles(f'{QUAT}.{acid}')
    assert mol.fix_salt_charges()
    assert mol == smiles(f'{QUAT}.[H]OS(=O)(=O)[O-]')


@mark.parametrize('record', [f'{QUAT}.[Cl-].Cl', f'{QUAT}.[Cl-].O', f'{QUAT}.[Cl-].[Cl-]',
                             f'{QUAT}.CC([O-])=O.Cl', f'{QUAT}.[OH-].Cl',
                             f'{QUAT}.[B-](F)(F)(F)F.O', f'{QUAT}.CCO', f'{QUAT}.[Cl-].CC[NH3+].O',
                             'CCN.Cl', 'CC[NH3+].[Cl-]', 'CC[NH3+].O', '[NH4+].O', 'N.Cl.O',
                             '[H+].O', 'C[N+]([2H])([2H])[2H].O',
                             'CC[Zn+].Cl', 'CCBr.CCI.O', 'CC(=O)O[Na]'])
def test_no_missing_counter_ion_or_no_suitable_donor(record):
    mol = smiles(record)
    before = mol.to_bytes()
    assert mol.fix_salt_charges() is False
    assert mol.to_bytes() == before


def test_only_unmatched_equivalents_need_a_counter_ion():
    dication = 'C[N+](C)(C)CC[N+](C)(C)C'
    for drawn, fixed in [('Cl.Cl', '[Cl-].[Cl-]'), ('[Br-].Cl', '[Br-].[Cl-]'),
                         ('Cl.O', '[Cl-].[OH-]'), ('[Cl-].O', '[Cl-].[OH-]'),
                         ('[OH-].O', '[OH-].[OH-]'), ('O.O.O', '[OH-].[OH-].O')]:
        mol = smiles(f'{dication}.{drawn}')
        assert len(mol.decompose_salts().parents) == 3
        assert mol.fix_salt_charges()
        assert mol == smiles(f'{dication}.{fixed}')
    for drawn in ('Cl', 'Cl.CC(O)=O.OC=O', 'Cl.[H]Br'):
        mol = smiles(f'{dication}.{drawn}')
        before = mol.to_bytes()
        assert not mol.fix_salt_charges()
        assert mol.to_bytes() == before
        assert not mol.decompose_salts().stabilizers


def test_an_invalid_second_site_leaves_the_first_unchanged():
    # This sulfonamide is drawn with an extra H. Removing it would leave a three-coordinate N-.
    mol = smiles('C[N+](C)(C)CC[N+](C)(C)C.Cl.CS(=O)(=O)[NH](C)C')
    before = mol.to_bytes()
    assert not mol.fix_salt_charges()
    assert mol.to_bytes() == before
    refusal, = mol.log.by_stage('fix-salt-charges')
    assert refusal.severity == REFUSED and 'valence' in refusal.message


def test_equivalent_acid_sites_take_priority_over_water():
    dication = 'C[N+](C)(C)CC[N+](C)(C)C'
    for acid, anion in [('OS(O)(=O)=O', '[O-]S([O-])(=O)=O'),
                        ('[O-]S(O)(=O)=O', '[O-]S([O-])(=O)=O'),
                        ('[O-]P(O)(O)=O', '[O-]P([O-])(O)=O'),
                        ('[O-]S(O)(=O)=O.Cl', '[O-]S(O)(=O)=O.[Cl-]'),
                        ('OS(O)(=O)=O.OS(O)(=O)=O', '[O-]S(O)(=O)=O.[O-]S(O)(=O)=O')]:
        mol = smiles(f'{dication}.{acid}.O')
        assert mol.decompose_salts().equivalents_by_species() == {'salts:water': 1}
        assert mol.fix_salt_charges() and mol == smiles(f'{dication}.{anion}.O')
        assert mol.decompose_salts().without_stabilizers() == smiles(f'{dication}.{anion}')


def test_every_tabulated_acid_is_reserved_before_water():
    for row in salts_rows():
        if row.klass not in ACID_CLASSES:
            continue
        mol = smiles(f'{QUAT}.{row.pattern}.O')
        answer = mol.decompose_salts(classes=ACID_CLASSES + SOLVATE_CLASSES)
        assert answer.equivalents_by_species() == {'salts:water': 1}, row.id
        if mol.fix_salt_charges():
            assert not int(mol) and not mol.check_valence(), row.id
            repaired = mol.decompose_salts(classes=ACID_CLASSES + SOLVATE_CLASSES)
            assert repaired.equivalents_by_species() == {'salts:water': 1}, row.id
            assert [r.key for r in repaired.parents] == [r.key for r in answer.parents], row.id
            assert repaired.tags == answer.tags - {'charge_unbalanced'}, row.id
        else:
            assert mol == answer.drawing and 'ambiguous_salt' in answer.tags, row.id


def test_charge_repair_keeps_the_original_ids_and_drawing():
    mol = smiles('C[C@H](O)C[N+](C)(C)C.[ClH:22] |&1:1|')
    mol.remap({n: n * 7 for n in mol})
    chloride, = mol.atoms_of_element(17)
    mol.set_xy(chloride, 2.5, -1.5)
    before = mol.copy()
    assert mol.fix_salt_charges()
    assert list(mol) == list(before) and mol.stereo_groups() == before.stereo_groups() != {}
    assert mol.map_number_of(chloride) == 22 and mol.xy_of(chloride) == (2.5, -1.5)
    assert mol.charge_of(chloride) == -1 and mol.implicit_h_of(chloride) == 0
    repair, = mol.log.by_stage('fix-salt-charges')
    assert repair.severity == REPAIRED and repair.atoms == (chloride,)


def test_metal_salt_repair_preserves_the_drawing_and_uses_an_implicit_proton():
    mol = smiles('C[C@H](O)CBr.[K+:22].[H]Cl.Cl |&1:1|')
    mol.remap({n: n * 7 for n in mol})
    potassium, = mol.atoms_of_element(19)
    mol.set_xy(potassium, 2.5, -1.5)
    before = mol.copy()
    assert fix_salt_charges(mol)
    assert mol == smiles('C[C@H](O)CBr.[K+].[H]Cl.[Cl-] |&1:1|')
    assert list(mol) == list(before) and mol.stereo_groups() == before.stereo_groups() != {}
    assert mol.map_number_of(potassium) == 22 and mol.xy_of(potassium) == (2.5, -1.5)
    assert not mol.check_valence()


def test_drying_an_organic_mixture_keeps_both_compounds():
    result = smiles('CCBr.CCI.O.O').decompose_salts()
    assert {'mixture', 'hydrate'} <= result.tags
    assert result.equivalents_by_species() == {'salts:water': 2}
    assert result.without_stabilizers() == smiles('CCBr.CCI')


@mark.parametrize('dry', ['N.Cl', '[NH4+].[Cl-]', '[NH4+].[F-]', '[NH4+].CC(=O)[O-]',
                         '[NH4+].[NH4+].[O-]S(=O)(=O)[O-]', 'N.N.OS(=O)(=O)O',
                         'N.CCCCC(=O)O', '[15NH3].Cl', '[2H]N([2H])[2H].Cl',
                         '[2H][N+]([2H])([2H])[2H].[Cl-]', '[2H][N+]([2H])([2H])[2H].[B-](F)(F)(F)F'])
def test_ammonium_hydrates_keep_the_acid_before_and_after_neutralization(dry):
    mol = smiles(dry + '.O.O')
    salt = smiles(dry)
    for canonical in (False, True):
        if canonical:
            mol.canonicalize()
            salt.canonicalize()
        answer = mol.decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + BASE_CLASSES)
        assert {'ammonium_salt', 'hydrate'} <= answer.tags
        assert not {'ambiguous_salt', 'stabilizer_only'} & answer.tags
        assert any(row.is_ammonia and row.heavy_atoms == 1 for row in answer.parents)
        assert answer.equivalents_by_species() == {'salts:water': 2}
        assert answer.without_stabilizers() == salt
        assert not salt.decompose_salts().stabilizers


@mark.parametrize('record', ['N.O', 'N.CO', 'N.C1CCOC1', '[NH4+].[OH-]'])
def test_ammonia_in_solvent_has_no_salt_to_dry(record):
    mol = smiles(record)
    answer = mol.decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES)
    assert 'ammonium_salt' not in answer.tags and 'stabilizer_only' in answer.tags
    assert not answer.stabilizers and answer.without_stabilizers() == mol


@mark.parametrize('cation', ['[NH4+]', '[2H][N+]([2H])([2H])[2H]'])
def test_charged_hydroxide_or_alkoxide_cannot_leave_ammonium_unbalanced(cation):
    for anion in ('[OH-]', 'CC[O-]'):
        dry = f'{cation}.{anion}.CCN'
        answer = smiles(dry + '.O').decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES)
        assert 'ammonium_salt' not in answer.tags
        assert answer.equivalents_by_species() == {'salts:water': 1}
        assert answer.without_stabilizers() == smiles(dry)


def test_ammonia_does_not_claim_an_anion_already_balancing_a_metal():
    for record in ('N.[Na+].[Cl-]', 'N.[K+].CC[B-](F)(F)F'):
        answer = smiles(record).decompose_salts()
        assert 'ammonium_salt' not in answer.tags
    assert 'ammonium_salt' in smiles('[NH4+].[B-](F)(F)(F)F').decompose_salts().tags


def test_ammonium_and_sodium_chloride_each_keep_one_chloride():
    for cation in ('[NH4+]', '[2H][N+]([2H])([2H])[2H]'):
        dry = f'{cation}.[Cl-].[Na+].[Cl-]'
        answer = smiles(dry + '.O').decompose_salts()
        assert {'ammonium_salt', 'metal_salt'} <= answer.tags
        assert 'ambiguous_salt' not in answer.tags
        assert answer.without_stabilizers() == smiles(dry)


def test_amines_and_atomic_nitrogen_are_not_ammonia():
    for record in ('CN.Cl', 'C[NH3+].[Cl-]', 'NN.Cl', 'NO.Cl', '[N].Cl', 'C[N+](C)(C)C.[Cl-]'):
        answer = smiles(record).decompose_salts()
        assert not any(row.is_ammonia for row in answer.components)
        assert 'ammonium_salt' not in answer.tags


@mark.parametrize('record', ['N.Cl.Cl.O', '[NH4+].[Cl-].Cl.O', 'N.NCC(=O)O.Cl.O', 'N.N.NCC(=O)O.Cl.O'])
def test_competing_ammonium_counter_ions_are_ambiguous(record):
    answer = smiles(record).decompose_salts()
    assert {'ammonium_salt', 'ambiguous_salt'} <= answer.tags
    assert [row.klass for row in answer.stabilizers] == ['water']


def test_two_equivalents_of_an_ammonium_salt_do_not_compete():
    for acid in ('Cl', 'C#N', 'NCC(=O)O'):
        answer = smiles(f'N.N.{acid}.{acid}.O').decompose_salts()
        assert 'ammonium_salt' in answer.tags and 'ambiguous_salt' not in answer.tags
        assert answer.equivalents_by_species() == {'salts:water': 1}


def test_a_metal_salt_beside_a_removable_acid_is_ambiguous():
    mol = smiles('CCN.Cl.[Na+].[Cl-].O')
    answer = mol.decompose_salts()
    assert {'metal_salt', 'ambiguous_salt', 'hydrate'} <= answer.tags
    assert answer.equivalents_by_species() == {'salts:hcl': 1, 'salts:water': 1}
    assert 'ambiguous_salt' not in mol.decompose_salts(classes=()).tags
    dry = smiles('CCN.Cl.[Na+].[Cl-]')
    assert 'ambiguous_salt' not in dry.decompose_salts(classes=('water',)).tags
    for record in ('[Na+].[Cl-].O', 'CCN.Cl.O', 'CC(=O)O[Na].O', 'N.Cl.C1COCCO1'):
        assert 'ambiguous_salt' not in smiles(record).decompose_salts().tags


@mark.parametrize('record, species', [('CCN.Cl.CCN(CC)CC', 'salts:hcl'), ('CCN.[Li]Cl.O', 'salts:water'),
                                      ('CCN.N.Cl.O', 'salts:water'), ('CCN.[Na+].[Cl-].CCO', 'salts:ethanol')])
def test_a_stabilizer_with_competing_parents_is_ambiguous(record, species):
    mol = smiles(record)
    answer = mol.decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES)
    assert 'ambiguous_salt' in answer.tags
    assert answer.equivalents_by_species() == {species: 1}
    assert 'ambiguous_salt' not in mol.decompose_salts(classes=()).tags


def test_a_counter_ion_or_unselected_solvent_is_not_a_competing_parent():
    for record in ('C[N+](C)(C)C.[Cl-].Cl.O', 'CCN.Cl.CCO', '[Na+].[Cl-].CCO.O', 'N.Cl.O.CCO',
                   '[Mg+2].[Cl-].[Cl-].O', 'CC(=O)O.[Na].O', '[Na+].[Cl-].[Na+].[Cl-].O'):
        assert 'ambiguous_salt' not in smiles(record).decompose_salts().tags, record


@mark.parametrize('record, organic', [('CC[Mg]Cl.C1CCOC1', True), ('N[Pt](N)(Cl)Cl.ClCCl', False),
                                     ('[Fe]~N(C)(C)C.O', False)])
def test_metal_complex_means_a_metal_still_bonded_after_splitting(record, organic):
    answer = smiles(record).decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES)
    assert 'metal_complex' in answer.tags and 'metal_salt' not in answer.tags
    metal, = answer.parents
    assert metal.is_metal_complex and not metal.is_lone_metal
    assert metal.is_organometallic is organic


def test_a_split_metal_and_a_borate_are_not_complexes():
    for record in ('CC(=O)O[Pd]OC(C)=O.O', '[K+].CC[B-](F)(F)F', '[Na]Cl'):
        answer = smiles(record).decompose_salts()
        assert any(row.is_lone_metal for row in answer.parents)
        assert not any(row.is_metal_complex for row in answer.components)
        assert 'metal_complex' not in answer.tags


def test_radical_metals_are_recognized_even_when_the_cation_query_excludes_them():
    assert smiles('[Na] |^1:0|').decompose_salts().parents[0].is_lone_metal
    assert smiles('[Na]~N |^1:0|').decompose_salts().parents[0].is_metal_complex


#: A lone metal states no charge when it is drawn neutral, and one the drawing does not account for when the
#: record's drawn charges do not balance either way; the anion it belongs to is then on counter-ion duty and
#: never leftover, even with a third component present. Water can supply a missing hydroxide when
#: no stronger acid is present. `[Mg+]` with two acetates is the record that pins the
#: negative direction: the metal stage calls that magnesium under-charged, so the reader must not answer it
#: one way before `standardize()` and another way after.  The last four rows are the controls: a balanced
#: sodium chloride beside a free acid, a record with no metal at all, a prospective hydroxide, and an
#: amine hydrochloride, whose HCl leaves because the record balances.
UNDRAWN_METAL_DUTY = (
    ('Cl.[Na].CCBr', 'Cl', ()),
    ('CC(=O)[O-].[Na].CCBr', 'C(C)(=O)O', ()),
    ('[O-]S(=O)(=O)C.[Na].CCBr', 'CS(=O)(O)=O', ()),
    ('CC(=O)O.[Na].O.CCBr', 'C(C)(=O)O', ('salts:water',)),
    ('CC(=O)O.[Na+].CCBr', 'C(C)(=O)O', ()),
    ('Cl.[Na+].CCBr', 'Cl', ()),
    ('CC(=O)O.[Mg+2].CCBr', 'C(C)(=O)O', ()),
    ('CC(=O)[O-].CC(=O)[O-].[Mg+].CCBr', 'C(C)(=O)O', ()),
    ('[Na+].[Cl-].[Cl-].CCBr', 'Cl', ()),
    ('[Na+].[Cl-].CC(=O)O.CCBr', 'Cl', ('salts:acetic',)),
    ('CCN.Cl.CCBr', 'C(C)N', ('salts:hcl',)),
    ('O.[Na+].CCBr', 'O', ()),
    ('CC[NH3+].[Cl-]', 'C(C)N', ('salts:hcl',)),
)


@mark.parametrize('spelling, parent, stabilizers', UNDRAWN_METAL_DUTY)
def test_an_anion_whose_metal_lacks_its_charge_is_never_leftover(spelling, parent, stabilizers):
    answer = smiles(spelling).decompose_salts()
    assert parent in [str(row.molecule) for row in answer.parents], spelling
    assert tuple(row.species for row in answer.stabilizers) == stabilizers, spelling


def test_an_under_charged_metal_answers_the_same_before_and_after_standardize():
    """The partition stays the same when standardization repairs the metal charges.

    The metal's own drawn charge is what the repair moves, so the comparison is over the partition: which
    components are parents, which leave, and every parent that is not the metal.
    """
    for spelling in ('CC(=O)[O-].CC(=O)[O-].[Mg+].CCBr', 'CC(=O)O.[Na].CCBr', 'CC(=O)O.[Na+].CCBr'):
        mol = smiles(spelling)
        drawn = smiles(spelling).decompose_salts()
        mol.standardize()
        repaired = mol.decompose_salts()
        assert ([str(row.molecule) for row in drawn.parents if not row.is_lone_metal]
                == [str(row.molecule) for row in repaired.parents if not row.is_lone_metal]), spelling
        assert len(drawn.parents) == len(repaired.parents), spelling
        assert ([row.species for row in drawn.stabilizers]
                == [row.species for row in repaired.stabilizers]), spelling


@mark.parametrize('spelling, removable', [
    ('[K+].CCO', {}),
    ('[K+].CCO.CCBr', {}),
    ('[Na].O', {}),
    ('[Na+].O.O', {'salts:water': 1}),
    ('[Mg].O.O.O', {'salts:water': 1}),
    ('[K+].CCO.CCO', {'salts:ethanol': 1}),
    ('[K+].CCO.Cl', {'salts:ethanol': 1}),
    ('[Na].CC(=O)O.CCO.O', {'salts:ethanol': 1, 'salts:water': 1}),
    ('[Na+].Cl.CC(=O)O', {'salts:acetic': 1}),
])
def test_free_metal_repair_and_selection_agree_on_counter_ions(spelling, removable):
    wide = DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES
    mol = smiles(spelling)
    state = mol.to_bytes(), tuple(mol.log)
    drawn = mol.decompose_salts(classes=wide)
    assert (mol.to_bytes(), tuple(mol.log)) == state
    assert mol.fix_salt_charges()
    fixed = mol.decompose_salts(classes=wide)
    for result in (drawn, fixed):
        assert 'metal_salt' in result.tags and 'stabilizer_only' not in result.tags
        assert ('hydrate' in result.tags) == ('salts:water' in removable)
        assert ('solvate' in result.tags) == ('salts:ethanol' in removable)
        assert result.equivalents_by_species() == removable
    assert {row.atoms for row in drawn.parents} == {row.atoms for row in fixed.parents}
    assert int(fixed.without_stabilizers()) == 0


def test_a_sodium_sulfonate_monohydrate_keeps_its_pair_and_loses_its_water():
    answer = smiles('CCCS([O-])(=O)=O.[Na+].O').decompose_salts()
    assert [row.species for row in answer.stabilizers] == ['salts:water']
    assert len(answer.parents) == 2


def test_an_organometallic_is_never_a_stabilizer():
    answer = smiles('CC[B-](F)(F)F.[K+]').decompose_salts()
    borate = next(row for row in answer.components if row.is_organometallic)
    assert borate.role == 'parent' and borate.residual_charge == -1


def test_the_guard_makes_every_component_a_parent_when_all_are_formers():
    for spelling in ('O', 'O.O', 'O.Cl'):
        answer = smiles(spelling).decompose_salts()
        assert answer.parents and not answer.stabilizers, spelling


def test_classes_and_max_atoms_and_discardable_widen_the_split():
    record = 'CC(=O)Oc1ccccc1C(=O)O.c1ccccc1'
    assert not smiles(record).decompose_salts().stabilizers
    widened = smiles(record).decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + ('hydrocarbon',))
    assert [row.species for row in widened.stabilizers] == ['salts:benzene']
    capped = smiles(record).decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + ('hydrocarbon',),
                                            max_atoms=5)
    assert not capped.stabilizers
    named = smiles(record).decompose_salts(discardable=('salts:benzene',))
    assert [row.species for row in named.stabilizers] == ['salts:benzene']


def test_discardable_uses_the_same_normalization_as_the_probe():
    record = smiles('CCN.CCCO.C(O)CC')
    for selector in ('CCCO', 'C(O)CC', '[H]OCCC', 'CCC[OH:7]'):
        answer = record.decompose_salts(discardable=(selector,))
        assert [row.key for row in answer.stabilizers] == ['C(O)CC'] * 2
        assert not answer.equivalents_by_species()
        assert answer.equivalents_by_species(include_untabulated=True) == {'C(O)CC': 2}
        assert answer.without_stabilizers() == smiles('CCN')
    assert not record.decompose_salts(discardable=('CCCO',), max_atoms=3).stabilizers
    for selector in ('mineral_acid', 'salts:hcl', '[Cl-]', 'Cl'):
        answer = smiles('CCN.Cl').decompose_salts(classes=(), discardable=(selector,))
        assert answer.equivalents_by_species() == {'salts:hcl': 1}


def test_component_key_ignores_stereo_and_cxsmiles_and_preserves_isotopes():
    source = smiles('[CH3:2][C@H](N)C(=O)[O-] |&1:1|')
    before = str(source)
    assert component_key(source) == component_key('C[C@@H](N)C(=O)O')
    assert str(source) == before and int(source) == -1
    assert component_key('C1=CC=CC=C1C') == component_key('Cc1ccccc1')
    assert component_key('O |$water$|') == 'O' != component_key('[2H]O[2H]')


def test_an_isotopic_hydrogen_does_not_count_towards_max_atoms():
    answer = smiles('CCN.[2H]O[2H]').decompose_salts(discardable='[2H]O[2H]', max_atoms=1)
    water, = answer.stabilizers
    assert water.heavy_atoms == 1
    assert answer.without_stabilizers() == smiles('CCN')


@mark.parametrize('item', ['salts:missing', 'wrong_class', '', 'C.C', 'CCO[Na]', 'C>>C', 'CCCO extra'])
def test_invalid_discardable_selectors_fail_at_the_boundary(item):
    with raises(ValueError, match='discardable'):
        smiles('CCN.O').decompose_salts(discardable=(item,))


def test_discardable_requires_string_selectors():
    with raises(TypeError, match='discardable'):
        smiles('CCN.O').decompose_salts(discardable=(123,))


def test_equivalents_counts_repeated_components():
    answer = smiles('CCN.Cl.Cl').decompose_salts()
    assert {row.equivalents for row in answer.stabilizers} == {2}
    assert answer.equivalents_by_species() == {'salts:hcl': 2}


def test_equivalents_counts_by_role_not_just_by_structure():
    """A component on counter-ion duty and a free copy share the canonical key but not the role.

    `C[N+](C)(C)C.[Cl-].Cl`: `[Cl-]` is on duty for TMA's intrinsic +1 charge, the second `Cl` is a
    free stabilizer.  Both normalize to `Cl`, but their roles differ, so each has equivalents=1.
    """
    answer = smiles('C[N+](C)(C)C.[Cl-].Cl').decompose_salts()
    assert answer.equivalents_by_species() == {'salts:hcl': 1}
    assert any(row.species == 'salts:hcl' and row.role == 'parent' for row in answer.components)


def test_counter_ion_selection_is_independent_of_component_order():
    for order in permutations(('C[N+](C)(C)C', '[Cl-]', 'Cl', 'O')):
        answer = smiles('.'.join(order)).decompose_salts()
        assert answer.equivalents_by_species() == {'salts:hcl': 1, 'salts:water': 1}
        assert answer.without_stabilizers() == smiles('C[N+](C)(C)C.[Cl-]')


def test_the_record_charges_are_both_reported():
    answer = smiles('CC(=O)[O-].[Na+]').decompose_salts()
    assert (answer.charge, answer.residual_charge) == (0, 1)
    answer = smiles('CC(=O)O.[Na+]').decompose_salts()
    assert (answer.charge, answer.residual_charge) == (1, 1)


# the container methods, and the table


def test_the_container_methods_agree_with_the_functions():
    """The molecule's facade needs methods, which is why the injection hook exists."""
    for s in ['CC(=O)O[Na]', 'N[Pt](N)(Cl)Cl']:
        a, b = smiles(s), smiles(s)
        assert a.split_salts() == split_salts(b)
        assert a.canonical_bytes == b.canonical_bytes
    for s in ['CC(=O)O[Na]', 'NCC(=O)O.OC(=O)C(F)(F)F', 'Cl']:
        a, b = smiles(s), smiles(s)
        assert a.decompose_salts() == decompose_salts(b)
    for s in [f'{QUAT}.O', 'C[n+]1ccccc1.Cl', 'CCN.Cl']:
        a, b = smiles(s), smiles(s)
        assert a.fix_salt_charges() == fix_salt_charges(b)
        assert a.canonical_bytes == b.canonical_bytes


def test_the_container_method_forwards_every_keyword():
    record = 'CC(=O)Oc1ccccc1C(=O)O.c1ccccc1'
    assert not smiles(record).decompose_salts().stabilizers
    assert [row.species for row in
            smiles(record).decompose_salts(
                classes=DEFAULT_STABILIZER_CLASSES + ('hydrocarbon',)).stabilizers] == ['salts:benzene']
    assert not smiles(record).decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + ('hydrocarbon',),
                                              max_atoms=5).stabilizers
    assert [row.species for row in
            smiles(record).decompose_salts(discardable=('salts:benzene',)).stabilizers] == ['salts:benzene']


def test_the_container_method_and_the_function_agree():
    mol = smiles('CCN.Cl.O')
    assert mol.decompose_salts().tags == decompose_salts(mol).tags


def test_a_species_row_compiles_to_a_stereo_free_canonical_key():
    keys = salts_species_keys()
    assert keys[format(smiles('OC(=O)C(F)(F)F'), '!s')].id == 'salts:tfa'


def test_the_key_names_a_constitution_and_not_a_stereoisomer():
    """One tartrate row, both enantiomers and the meso form."""
    row = salts_species_keys()[format(smiles('OC(C(O)C(O)=O)C(O)=O'), '!s')]
    assert row.id == 'salts:tartaric'
    for s in ['O[C@@H]([C@H](O)C(O)=O)C(O)=O', 'O[C@H]([C@H](O)C(O)=O)C(O)=O']:
        assert format(smiles(s), '!s') == row.key


def test_the_widened_corpus_recognizes_each_new_former():
    """A round trip through the key index covers every row at once and names the one that broke."""
    for pattern, expected in [('OC(=O)CC(O)(CC(O)=O)C(O)=O', 'salts:citric'),
                              ('OC(=O)CCC(O)=O', 'salts:succinic'),
                              ('OS(=O)(=O)c1ccccc1', 'salts:besylic'),
                              ('OCC(N)(CO)CO', 'salts:tromethamine'),
                              ('CNCC(O)C(O)C(O)C(O)CO', 'salts:meglumine'),
                              ('C[N+](C)(C)CCO', 'salts:choline'),
                              ('CN1CCCC1=O', 'salts:nmp')]:
        probe = smiles(pattern)
        probe.thiele()
        assert salts_species_keys()[format(probe, '!s')].id == expected, pattern


def test_every_row_of_the_table_round_trips_through_its_own_key():
    """The table is its own fixture: a row whose pattern does not key back to it is unreachable."""
    for row in salts_rows():
        if row.key is None:
            continue
        probe = smiles(row.pattern)
        probe.thiele()
        assert salts_species_keys()[format(probe, '!s')].id == row.id, row.id
        assert component_key(row.pattern) == component_key(probe) == row.key


@mark.parametrize('acid, species', [('B(O)(O)O', 'salts:h3bo3'), ('C#N', 'salts:hcn'),
                                    ('ClC(C(O)=O)(Cl)Cl', 'salts:tca'), ('NS(=O)(O)=O', 'salts:sulfamic'),
                                    ('O=S(O)O', 'salts:h2so3'), ('OP(O)O', 'salts:h3po3'),
                                    ('O=[PH](O)O', 'salts:phosphonic')])
def test_simple_acids_are_tabulated_and_obey_counter_ion_duty(acid, species):
    acid_key = component_key(acid)
    assert salts_species_keys()[acid_key].id == species
    mol = smiles(f'CCN.{acid}')
    stabilizer, = mol.decompose_salts().stabilizers
    assert (stabilizer.key, stabilizer.species) == (acid_key, species)
    mol.canonicalize()
    assert mol.decompose_salts().without_stabilizers() == smiles('CCN')
    for cation in ('N', '[Na]'):
        assert not smiles(f'{cation}.{acid}.CCBr').decompose_salts().stabilizers


def test_pyridine_is_tabulated_as_an_amine_base_not_a_solvent():
    """Pyridine under a solvate class would read pyridine hydrochloride as hydrochloric acid."""
    assert salts_species_keys()[format(smiles('c1ccncc1'), '!s')].klass == 'amine_base'


def test_a_kekule_drawing_still_keys_to_its_row():
    """`thiele()` runs on the copy before keying, so a Kekule toluene keys to the tabulated aromatic row."""
    for s in ['NCC(=O)O.Cc1ccccc1', 'NCC(=O)O.C1=CC=CC=C1C']:
        answer = smiles(s).decompose_salts()
        assert any(row.species == 'salts:toluene' for row in answer.components), s


def test_an_explicit_hydrogen_does_not_hide_a_stabilizer():
    """`implicify_hydrogens()` runs on the copy before keying, so an H-atom drawing still keys."""
    a = smiles('NCC(=O)O.[H]OC(=O)C(F)(F)F').decompose_salts()
    b = smiles('NCC(=O)O.OC(=O)C(F)(F)F').decompose_salts()
    assert (sorted(row.species for row in a.stabilizers) ==
            sorted(row.species for row in b.stabilizers) == ['salts:tfa'])


def test_an_isotope_labelled_solvate_does_not_match_the_unlabelled_row():
    """No `clean_isotopes()`: D2O is not water, so it is an unrecognized parent, not a hydrate."""
    answer = smiles('NCC(=O)O.[2H]O[2H]').decompose_salts()
    assert not any(row.species == 'salts:water' for row in answer.components)
    assert len(answer.parents) == 2


def test_a_coordination_complex_is_one_parent():
    """The `split_salts` all-or-nothing test reaches here: cisplatin comes back intact as one component."""
    answer = smiles('N[Pt](N)(Cl)Cl').decompose_salts()
    assert len(answer.parents) == 1 and not answer.stabilizers


def test_two_drawn_equivalents_report_one_row_per_drawn_copy():
    """Each drawn copy gets its own row; `equivalents` says how many copies play the same role."""
    answer = smiles('OC(=O)c1ccccc1O.OC(=O)c1ccccc1O').decompose_salts()
    assert len(answer.parents) == 2
    assert all(row.equivalents == 2 for row in answer.parents)


def test_no_two_rows_share_a_key():
    assert len(salts_species_keys()) == sum(1 for row in salts_rows() if row.key is not None)


def test_the_ionic_conjugates_are_gone_because_neutralize_reaches_them():
    ids = {row.id for row in salts_rows()}
    assert not ids & {'salts:acetate', 'salts:chloride', 'salts:tosylate', 'salts:ammonium'}
    assert 'salts:hf' in ids                       # fluoride's neutral twin, which was missing


def test_a_row_no_longer_carries_a_keep_flag():
    assert not hasattr(salts_rows()[0], 'keep')
    for line in salts_table_text().splitlines():
        if line.startswith('id\t'):
            assert line.split('\t') == ['id', 'match', 'klass', 'pattern', 'charges', 'order', 'comment']
            break
    else:
        raise AssertionError('salts.tsv has no column header')


def test_every_row_declares_a_known_match_and_class():
    for row in salts_rows():
        assert row.match in SALT_MATCHES, row.id
        assert row.klass in SALT_CLASSES, row.id


def test_embed_rows_carry_a_query_and_whole_rows_carry_a_key():
    for row in salts_rows():
        if row.match == 'embed':
            assert row.query is not None and row.key is None, row.id
            assert row.heavy_atoms == 0, row.id
        else:
            assert row.key is not None and row.query is None, row.id
            assert row.heavy_atoms > 0, row.id


def test_heavy_atoms_counts_the_species():
    rows = {row.id: row for row in salts_rows()}
    assert rows['salts:water'].heavy_atoms == 1
    assert rows['salts:acetic'].heavy_atoms == 4
    assert rows['salts:tartaric'].heavy_atoms == 10


def test_classes_are_grouped_and_none_is_missing():
    grouped = salts_rows_by_klass()
    assert set(grouped) == set(SALT_CLASSES)
    assert sum(len(rows) for rows in grouped.values()) == len(salts_rows())
    assert len(grouped['metal_cation']) == 1
    assert len(grouped['charge_acceptor']) == 6
    assert len(grouped['metal_protic']) == 2
    assert len(grouped['water']) == 1


def test_the_class_census_matches_the_table():
    expected = {'mineral_acid': 18, 'sulfonic_acid': 10, 'short_carboxylic_acid': 7,
                'carboxylic_acid': 18, 'aromatic_acid': 6, 'fatty_acid': 4, 'amino_acid': 4,
                'amine_base': 20, 'quaternary_ammonium': 1, 'water': 1, 'alcohol': 5,
                'hydrocarbon': 6, 'halo_solvent': 3, 'aprotic_solvent': 14}
    grouped = salts_rows_by_klass()
    assert {k: len(grouped[k]) for k in expected} == expected
    assert sum(expected.values()) == 117


def test_class_groups_cover_the_component_vocabulary():
    assert not set(SOLVENT_CLASSES) & set(DEFAULT_STABILIZER_CLASSES)
    assert SOLVATE_CLASSES == ('water',) + SOLVENT_CLASSES
    assert set(ACID_CLASSES + BASE_CLASSES + SOLVATE_CLASSES + ('quaternary_ammonium',)) == \
        {row.klass for row in salts_rows() if row.match == 'whole'}
    assert set(CATION_CLASSES) == {'metal_cation', 'amine_base', 'quaternary_ammonium'}


def test_tabulated_acids_pair_with_ammonia_and_solvates_can_leave_an_amine():
    wide = DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES
    for row in salts_rows():
        if row.klass in ACID_CLASSES:
            answer = smiles(f'N.{row.pattern}.O').decompose_salts(classes=wide)
            assert 'ammonium_salt' in answer.tags and 'ambiguous_salt' not in answer.tags, row.id
            assert answer.equivalents_by_species() == {'salts:water': 1}, row.id
            assert answer.without_stabilizers() == smiles(f'N.{row.pattern}'), row.id
        elif row.klass in SOLVATE_CLASSES:
            answer = smiles(f'CCN.{row.pattern}').decompose_salts(classes=wide)
            assert answer.equivalents_by_species() == {row.id: 1}, row.id
            assert answer.without_stabilizers() == smiles('CCN'), row.id


def test_only_the_metal_cation_row_carries_charges():
    for row in salts_rows():
        assert bool(row.charges) == (row.klass == 'metal_cation'), row.id


def test_only_acid_sites_and_counter_ion_species_carry_an_order():
    for row in salts_rows():
        if row.match == 'embed':
            assert bool(row.order) == (row.klass in ('protic_acid', 'metal_protic')), row.id
        elif row.klass in ACID_CLASSES:
            assert row.order in (1, 2), row.id
        else:
            assert row.order == (3 if row.klass == 'water' else 0), row.id


def test_the_metal_row_covers_every_metal_the_core_calls_one():
    """93 metals: `[M]`'s membership is the core's business and this row inherits it, so a change
    there shows up here as a diff."""
    row, = salts_rows_by_klass()['metal_cation']
    assert row.pattern == '[M;*:1]'
    hits = 0
    for z in range(1, 119):
        probe = MoleculeContainer()
        probe.add_atom(z)
        if row.query.is_substructure(probe):
            hits += 1
    assert hits == 93
    # and `*` is what lets it see a charged one
    charged = smiles('[Na+]')
    assert row.query.is_substructure(charged)


def test_a_log_gives_one_filterable_record_type():
    m = smiles('CC(=O)O[Na].N[Pt](N)(Cl)Cl')
    log = m.log
    split_salts(m)
    assert len({type(r) for r in log}) == 1
    assert all(r.rule.startswith('salts:') for r in log)
    assert {r.severity for r in log} == {REPAIRED, REFUSED}


def test_no_log_is_the_same_answer_as_a_log():
    for s in ['CC(=O)O[Na]', 'N[Pt](N)(Cl)Cl', 'CN.Cl', '[Na+].[Cl-]', 'CC(=O)O[Na].O']:
        a, b = smiles(s), smiles(s)
        assert split_salts(a) == split_salts(b)
        assert a.decompose_salts() == b.decompose_salts()


def test_a_record_is_substring_matchable():
    """A caller filtering a log by text, rather than by rule id, is not broken."""
    m = smiles('CC(=O)O[Na]')
    log = m.log
    split_salts(m)
    assert len(log) == 1
    assert 'was ionic' in log[0]


#: Every `protic_acid` row, with one public compound each row must fire on.  The rung is the pass's
#: proton-choice order, so it is pinned here beside the pattern rather than left to file position.
ACID_LADDER = (
    ('salts:sulfonic-oh', 1, 'CS(=O)(=O)O'),
    ('salts:oxo-acid-oh', 2, 'OP(=O)(O)O'),
    ('salts:nitric-oh', 2, 'O[N+](=O)[O-]'),
    ('salts:acyl-sulfonamide', 2, 'O=C1NS(=O)(=O)c2ccccc21'),
    ('salts:sulfinic-oh', 2, 'CS(=O)O'),
    ('salts:thio-acid-sh', 2, 'CCOC(=S)S'),
    ('salts:hydrogen-halide', 3, 'Cl'),
    ('salts:carboxylic-oh', 4, 'CC(=O)O'),
    ('salts:hydrazoic-nh', 4, 'N=[N+]=[N-]'),
    ('salts:tetrazole-1h', 4, 'c1nnn[nH]1'),
    ('salts:tetrazole-2h', 4, 'c1nn[nH]n1'),
    ('salts:thiophenol-sh', 4, 'Sc1ccccc1'),
    ('salts:phenol-oh', 5, 'Oc1ccccc1'),
    ('salts:imide', 5, 'O=C1CCC(=O)N1'),
    ('salts:sulfonamide', 5, 'Cc1ccc(cc1)S(N)(=O)=O'),
    ('salts:thiol-sh', 5, 'CCS'),
)

#: Every `metal_protic` row, on the same rung scale and below every acid.  A separate ladder because a
#: separate class: these fire for a free s-block metal and for nothing else in the library.
METAL_PROTIC_LADDER = (
    ('salts:water-oh', 6, 'O'),
    ('salts:alcohol-oh', 6, 'CCO'),
)

#: Nothing here is a salt-forming acid, and no `protic_acid` row may fire on any of it.  Every azole people
#: draw is in the list: only tetrazole sits in the salt-forming range, so every other one is a refusal by
#: design.  Water and the alcohols are here too -- they are `metal_protic`, which is a different question
#: and a different class, so a row of this table must not call either an acid.
NOT_ACIDS = (
    'c1cc[nH]c1', 'c1cnc[nH]1', 'c1cn[nH]c1', 'c1cn[nH]n1', 'c1c[nH]nn1', 'c1nc[nH]n1',
    'c1ccc2[nH]nnc2c1', 'c1ccc2[nH]ccc2c1', 'Cn1c(=O)c2[nH]cnc2n(C)c1=O',
    'CC(N)=O', 'c1ccccc1C(N)=O', 'CNC(C)=O', 'NC(N)=O', 'Nc1ccccc1', 'NO', 'CC=NO', 'CC(=O)NO',
    'CCO', 'O', 'CO', 'CC(C)(C)O', 'OC1CCCCC1', 'OCC1OC(O)C(O)C(O)C1O',
    'CC(C)=O', 'CS(C)=O', 'CC(=O)OC', 'COS(C)(=O)=O', 'C1CCOC1', 'c1ccncc1',
    'c1ccccc1[N+](=O)[O-]', 'C[N+](C)(C)[O-]', 'Clc1ccccc1', 'CCCl',
    'CSC', 'CCSSCC', 'CSc1ccccc1', 'CC(=O)SC',
)

#: What a `metal_protic` row must not fire on.  Every other O-H the table already places -- a phenol and a
#: carboxylic acid are acids and rank above these -- plus the ethers, which hold no hydrogen at all.
NOT_METAL_PROTIC = (
    'Oc1ccccc1', 'CC(=O)O', 'CS(=O)(=O)O', 'ON=O', 'CCOCC', 'C1CCOC1', 'COC', 'C[Si](C)(C)OC',
    'CCS', 'CC(=O)OC', 'CC(C)=O', 'NO', 'OO',
)


def test_the_acid_ladder_is_the_table():
    rows = salts_rows_by_klass()['protic_acid']
    assert [(row.id, row.order) for row in rows] == [(i, o) for i, o, _ in ACID_LADDER]
    assert [row.order for row in rows] == sorted(row.order for row in rows)


def test_every_acid_row_fires_on_its_compound():
    rows = {row.id: row for row in salts_rows_by_klass()['protic_acid']}
    for row_id, _, spelling in ACID_LADDER:
        mol = smiles(spelling)
        mol.standardize()
        mol.thiele()
        assert next(rows[row_id].query.get_mapping(mol), None) is not None, row_id


def test_no_acid_row_fires_on_a_non_acid():
    rows = salts_rows_by_klass()['protic_acid']
    for spelling in NOT_ACIDS:
        mol = smiles(spelling)
        mol.standardize()
        mol.thiele()
        fired = [row.id for row in rows if next(row.query.get_mapping(mol), None) is not None]
        assert not fired, (spelling, fired)


def test_the_metal_protic_ladder_is_the_table():
    rows = salts_rows_by_klass()['metal_protic']
    assert [(row.id, row.order) for row in rows] == [(i, o) for i, o, _ in METAL_PROTIC_LADDER]
    acids = salts_rows_by_klass()['protic_acid']
    assert min(row.order for row in rows) > max(row.order for row in acids), \
        'a metal_protic rung must sit below every acid: the metal spends itself on the acid first'


def test_every_metal_protic_row_fires_on_its_compound():
    rows = {row.id: row for row in salts_rows_by_klass()['metal_protic']}
    for row_id, _, spelling in METAL_PROTIC_LADDER:
        mol = smiles(spelling)
        mol.standardize()
        mol.thiele()
        assert next(rows[row_id].query.get_mapping(mol), None) is not None, row_id


def test_no_metal_protic_row_fires_on_an_acid_or_an_ether():
    rows = salts_rows_by_klass()['metal_protic']
    for spelling in NOT_METAL_PROTIC:
        mol = smiles(spelling)
        mol.standardize()
        mol.thiele()
        fired = [row.id for row in rows if next(row.query.get_mapping(mol), None) is not None]
        assert not fired, (spelling, fired)


def test_a_nitrophenol_is_a_phenol_and_not_a_nitric_acid():
    rows = {row.id: row for row in salts_rows_by_klass()['protic_acid']}
    mol = smiles('c1cc(O)ccc1[N+](=O)[O-]')
    mol.standardize()
    mol.thiele()
    assert next(rows['salts:phenol-oh'].query.get_mapping(mol), None) is not None
    assert next(rows['salts:nitric-oh'].query.get_mapping(mol), None) is None


# tags


#: (record, tags that must be present).  Containment and not equality: §14's table names the tags each
#: record is interesting for, and a derived tag set is free to carry more -- `CC(=O)O.[Na+]` is both
#: `charge_unbalanced` and an `ion_pair`.  Exclusivity is asserted separately, where it is a claim.
TAGGINGS = (
    ('CC(=O)Oc1ccccc1C(=O)O.O', {'hydrate'}),
    ('CCN.Cl', {'acid_salt'}),
    ('c1ccncc1.OC(=O)C(F)(F)F', {'acid_salt'}),
    ('CCN.CCS', {'acid_salt'}),                           # a thiol is an acid site, so this is a salt
    ('CCN.Sc1ccccc1', {'acid_salt'}),
    ('CCN.CCOC(=S)S', {'acid_salt'}),                     # xanthic acid
    ('CCN.CS(=O)O', {'acid_salt'}),                       # sulfinic: the sulfonic row is z5, this S is z2
    ('CCN.CCO', {'solvate'}),                             # and an alcohol is still no acid site
    ('CCS.[Na].CCBr', {'metal_salt', 'acid_salt'}),       # the thiol is what the lone sodium owes to
    ('CC(=O)[O-].[Na+]', {'metal_salt', 'ion_pair'}),
    ('CC(=O)O[Na]', {'metal_salt', 'ion_pair'}),
    ('CC(=O)O.[Na+]', {'metal_salt', 'charge_unbalanced'}),
    ('CC(=O)O.[Na]', {'metal_salt', 'charges_undrawn'}),
    ('C[N+](C)(C)C.[Cl-]', {'acid_salt', 'ion_pair'}),
    ('CC[B-](F)(F)F.[K+]', {'ion_pair'}),
    ('CCCS([O-])(=O)=O.[Na+].O', {'metal_salt', 'hydrate'}),
    ('[Na]', {'single', 'elemental_metal'}),
    ('CCBr.[Zn]', {'elemental_metal'}),
    ('c1ccccc1.CC(=O)Oc1ccccc1C(=O)O', {'solvate'}),
    ('CCO.CCCO', {'solvate'}),
    ('O.C1CCOC1', {'hydrate', 'solvate', 'competing_formers', 'stabilizer_only'}),
    ('CC(=O)O', {'single'}),
    ('O', {'single', 'stabilizer_only'}),
)


@mark.parametrize('spelling, tags', TAGGINGS)
def test_the_tags_are_the_table(spelling, tags):
    assert tags <= smiles(spelling).decompose_salts().tags, spelling


def test_a_borate_potassium_pair_is_not_a_metal_salt():
    tags = smiles('CC[B-](F)(F)F.[K+]').decompose_salts().tags
    assert 'metal_salt' not in tags and 'elemental_metal' not in tags


def test_mixture_is_what_is_left_when_the_table_recognizes_nothing():
    tags = smiles('CCBr.c1ccc2c(c1)cccc2C#N').decompose_salts().tags
    assert 'mixture' in tags
    for spelling in ('CC(=O)[O-].[Na+]', 'CCN.Cl', 'CC(=O)Oc1ccccc1C(=O)O.O',
                     'c1ccccc1.CC(=O)Oc1ccccc1C(=O)O'):
        assert 'mixture' not in smiles(spelling).decompose_salts().tags, spelling


def test_a_tag_does_not_flip_when_classes_widen():
    record = 'CC(=O)Oc1ccccc1C(=O)O.c1ccccc1'
    narrow = smiles(record).decompose_salts().tags
    wide = smiles(record).decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + ('hydrocarbon',)).tags
    assert 'solvate' in narrow and narrow == wide


def test_a_solvent_tag_needs_the_component_drawn_neutral():
    """`klass` is read off the neutralized probe and the solvent tags are not.

    Sodium hydroxide keys as water, because a conjugate is not a row and that is what makes the inventory
    small; it is the counterion all the same, and `hydrate` is a claim about solvent of crystallization.
    The roles are untouched -- both components stay parents and nothing is stripped.
    """
    for spelling in ('[OH-].[Na+]', 'CC[O-].[Na+]', 'CC(C)(C)[O-].[K+]', 'C[O-].[Na+]'):
        answer = smiles(spelling).decompose_salts()
        assert 'hydrate' not in answer.tags and 'solvate' not in answer.tags, spelling
        assert {'metal_salt', 'ion_pair'} <= answer.tags, spelling
        assert len(answer.parents) == 2 and not answer.stabilizers, spelling
    # Water beyond the amount needed to balance a metal is a hydrate.
    for spelling in ('CC(=O)Oc1ccccc1C(=O)O.O', 'CCCS([O-])(=O)=O.[Na+].O', 'O.O.[Na]'):
        assert 'hydrate' in smiles(spelling).decompose_salts().tags, spelling


def test_an_attachment_point_is_a_parent_like_any_other():
    """A supported-synthesis drawing keys and desalts like anything else: the `[R]` is skeleton.

    `[R]` alone is `single` and no more -- it is neither a lone metal nor a recognized solvent, so the
    parent guard has nothing to promote back.
    """
    answer = smiles('[R]CCN.Cl').decompose_salts()
    assert [format(row.molecule, '!s') for row in answer.parents] == ['C(N)C[R]']
    assert [row.klass for row in answer.stabilizers] == ['mineral_acid']
    assert answer.tags == frozenset({'acid_salt'})
    assert 'hydrate' in smiles('[R]CCN.O').decompose_salts().tags
    assert smiles('[R]').decompose_salts().tags == frozenset({'single'})


def test_the_three_records_the_default_keeps_whole():
    api = 'CC(=O)Oc1ccccc1C(=O)O'                                  # aspirin: a carboxylic acid site
    for record, tag in ((f'{api}.Cc1ccccc1', 'solvate'),
                        (f'{api}.NCCCCC(N)C(=O)O', 'base_salt'),
                        (f'{api}.CCN(CC)CC', 'base_salt')):
        answer = smiles(record).decompose_salts()
        assert tag in answer.tags, record
        assert len(answer.parents) == 2 and not answer.stabilizers, record


# compose: putting a selection back together


def _normalized(spelling):
    """The form `decompose_salts()` compares against: five steps in the same order as the function body."""
    mol = smiles(spelling)
    implicify_hydrogens(mol)
    split_salts(mol)
    mol.thiele()
    neutralize(mol, keep_charge=False)
    mol.thiele()
    return mol


#: Each record is a stereo-carrying parent drawn beside a water.  `compose(parents)` must equal the parent
#: drawn dry -- so the four kinds of stereo chython stores each get a row.
COMPOSABLE = (
    ('C[C@H](N)C(=O)O.O', 'C[C@H](N)C(=O)O'),                       # a plain tetrahedral centre
    ('C[C@@H](O)c1ccccc1.O', 'C[C@@H](O)c1ccccc1'),                 # a second, on an aromatic
    ('[13CH3]C(=O)O.O', '[13CH3]C(=O)O'),                           # an isotope
    ('C/C=C/C(=O)O.O', 'C/C=C/C(=O)O'),                             # an E/Z bond
)


@mark.parametrize('record, dry', COMPOSABLE)
def test_compose_of_the_parents_is_the_parent_drawn_dry(record, dry):
    answer = smiles(record).decompose_salts()
    assert answer.compose(answer.parents).canonical_bytes == _normalized(dry).canonical_bytes


def test_compose_takes_any_selection_including_a_stabilizer_back():
    answer = smiles('CCN.Cl.O').decompose_salts()
    assert answer.compose(answer.components).canonical_bytes == _normalized('CCN.Cl.O').canonical_bytes
    water = next(row for row in answer.stabilizers if row.species == 'salts:water')
    rebuilt = answer.compose(answer.parents + (water,))
    assert rebuilt.canonical_bytes == _normalized('CCN.O').canonical_bytes


def test_compose_of_one_row_is_that_row():
    answer = smiles('CCN.Cl').decompose_salts()
    only = answer.parents[0]
    assert answer.compose((only,)).canonical_bytes == only.molecule.canonical_bytes


def test_compose_refuses_an_empty_selection_and_a_foreign_row():
    answer = smiles('CCN.Cl').decompose_salts()
    other = smiles('CCO').decompose_salts()
    with raises(ValueError):
        answer.compose(())
    with raises(ValueError):
        answer.compose(other.components)


def test_compose_unions_two_stereo_parents():
    # both parents carry a tetrahedral centre, so the union loop runs with parities in play
    answer = smiles('C[C@H](N)C(=O)O.C[C@@H](O)c1ccccc1.O').decompose_salts()
    assert len(answer.parents) == 2                          # or the copy path would carry the test
    assert answer.compose(answer.parents).canonical_bytes == \
        _normalized('C[C@H](N)C(=O)O.C[C@@H](O)c1ccccc1').canonical_bytes


# Selecting original drawn components


@mark.parametrize('wet, dry', COMPOSABLE + (
    ('O.CC(=O)O[Na]', 'CC(=O)O[Na]'),
    ('O.CC(=O)[O-].[Na+]', 'CC(=O)[O-].[Na+]'),
    ('O.C[N+](C)(C)C.[Cl-].Cl', 'C[N+](C)(C)C.[Cl-]'),
    ('[H]O[H].[H]NCC.[H]Cl', '[H]NCC'),
    ('CC[NH3+].[Cl-]', 'CC[NH3+]'),
))
def test_without_stabilizers_preserves_the_drawn_form(wet, dry):
    mol = smiles(wet)
    answer = mol.decompose_salts()
    out = answer.without_stabilizers()
    assert out == smiles(dry)
    assert mol == smiles(wet) and not mol.log
    assert out is not mol and out is not answer.drawing


def test_without_stabilizers_preserves_atom_identity_stereo_and_coordinates():
    mol = smiles('O.CC[C@H](C)S(=O)(=O)[O-].[Na+] |&1:3|')
    mol.remap({n: 11 * n for n in mol})
    water, *kept = mol
    with mol.edit() as edit:
        for n in kept:
            edit.set_map_number(n, n + 10)
            edit.set_xy(n, n / 2, -n / 2)
            edit.set_xyz(n, n, -n, n / 2)
        edit.set_wedge(44, 33, 1)
    answer = mol.decompose_salts()
    out = answer.without_stabilizers()
    assert out == smiles('CC[C@H](C)S(=O)(=O)[O-].[Na+] |&1:2|')
    assert list(out) == kept and water in mol
    assert out.stereo_groups() == mol.stereo_groups() != {}
    assert out.wedges() == mol.wedges() == [(44, 33, 1)]
    for n in kept:
        assert out.map_number_of(n) == n + 10
        assert out.xy_of(n) == (n / 2, -n / 2)
        assert out.xyz_of(n) == (n, -n, n / 2)


def test_removal_and_stoichiometry_can_select_the_same_classes():
    mol = smiles('CCN.Cl.Cl.O.O.CCO')
    answer = mol.decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES)
    with mol.edit() as edit:
        edit.delete_atom(1)
    assert answer.equivalents_by_species(classes=ACID_CLASSES) == {'salts:hcl': 2}
    assert answer.equivalents_by_species(classes=SOLVATE_CLASSES) == {'salts:water': 2, 'salts:ethanol': 1}
    assert answer.without_stabilizers(classes=SOLVATE_CLASSES) == smiles('CCN.Cl.Cl')
    assert answer.without_stabilizers(classes='water') == smiles('CCN.Cl.Cl.CCO')
    assert answer.without_stabilizers(classes=()) == smiles('CCN.Cl.Cl.O.O.CCO')
    assert answer.without_stabilizers() == smiles('CCN')
    assert answer.drawing == smiles('CCN.Cl.Cl.O.O.CCO')


def test_without_stabilizers_never_cuts_an_original_bond():
    # The first chloride balances sodium in canonical order. The other is still bonded in the drawing.
    mol = smiles('[Cl-].CC[NH3+].[Na]Cl.O')
    answer = mol.decompose_salts()
    with raises(ValueError, match='split_salts'):
        answer.without_stabilizers()
    assert answer.without_stabilizers(classes=('water',)) == smiles('[Cl-].CC[NH3+].[Na]Cl')
    assert mol == smiles('[Cl-].CC[NH3+].[Na]Cl.O')


# standardize integration


def test_standardize_runs_the_stage_and_recomputes_the_hydrogen_counts():
    mol = smiles('CC(=O)O.[Na]')
    assert mol.standardize()
    assert mol.canonical_bytes == smiles('CC(=O)[O-].[Na+]').canonical_bytes
    # the deprotonated oxygen's count comes from calc_implicit, not from the stage
    oxygen = next(atom for atom in mol.atoms() if atom.element == 8 and atom.charge == -1)
    assert oxygen.implicit_h == 0


def test_a_deprotonated_azole_keeps_the_ring_hydrogens():
    """The recomputation never lands on the one atom class the ring decides.

    `calc_implicit` on an uncharged aromatic pnictogen answers `H_UNKNOWN`, so a stage recomputing one
    would erase a stated N-H.  The ids this stage returns are free metals and sites it has just charged,
    and a charged `[n-]` has its class fixed by the charge.
    """
    mol = smiles('c1nnn[nH]1.[Na]')
    assert mol.standardize()
    assert mol.canonical_bytes == smiles('c1nnn[n-]1.[Na+]').canonical_bytes
    assert sum(atom.total_h for atom in mol.atoms()) == 1         # the ring CH, and nothing lost
    assert not mol.check_valence()


def test_the_stage_order_is_forced_by_the_zinc_record():
    mol = smiles('CC[Zn].[Cl-].CC(=O)O.[Na]')
    before = mol.to_bytes()
    assert not mol.fix_salt_charges() and mol.to_bytes() == before
    assert mol.log.by_stage('fix-salt-charges')[0].severity == REFUSED
    assert mol.standardize()
    assert mol.canonical_bytes == smiles('CC[Zn]Cl.CC(=O)[O-].[Na+]').canonical_bytes
    assert not mol.fix_salt_charges()


@mark.parametrize('record', ['[K+].[H]Cl', '[Na].[H]OC(=O)C', '[Na].CO[2H]', '[Mg].Cl.[H]O[H]'])
def test_metal_salt_repair_requires_implicit_protons_at_every_site(record):
    for method in ('fix_salt_charges', 'standardize'):
        mol = smiles(record)
        before = mol.to_bytes()
        assert not getattr(mol, method)()
        assert mol.to_bytes() == before and mol.log.refused()
        assert not mol.log.repaired()


@mark.parametrize('drawn, fixed', [('[K+].CCO', '[K+].CC[O-]'), (f'{QUAT}.CC(O)=O', f'{QUAT}.CC([O-])=O')])
def test_salt_hydrogen_recalculation_can_be_deferred(drawn, fixed):
    mol = smiles(drawn)
    assert mol.standardize(fix_hydrogens=False)
    oxygen, = [n for n in mol.atoms_of_element(8) if mol.charge_of(n) == -1]
    assert mol.implicit_h_of(oxygen) == 1
    mol.calc_implicit(oxygen)
    assert mol == smiles(fixed)


def test_salt_repair_and_proton_transfer_have_distinct_charge_constraints():
    amine = smiles('C[NH3+].[Cl-]')
    assert not amine.fix_salt_charges()
    assert amine.neutralize() and amine == smiles('CN.Cl')
    for cation, donor, anion in ((QUAT, 'Cl', '[Cl-]'), ('[K+]', 'CCO', 'CC[O-]')):
        mol = smiles(f'{cation}.{donor}')
        original = mol.copy()
        assert not mol.neutralize() and int(mol) == 1
        assert mol.fix_salt_charges() and mol == smiles(f'{cation}.{anion}')
        assert not mol.neutralize() and int(mol) == 0
        assert mol.neutralize(keep_charge=False) and mol == original


def test_standardize_reproduces_the_four_spellings():
    expected = {'CC(=O)O.[Na]': 'CC(=O)[O-].[Na+]',
                'CC(=O)O.[Na+]': 'CC(=O)[O-].[Na+]',
                'CC(=O)[O-].[Na+]': 'CC(=O)[O-].[Na+]',
                'CC(=O)O[Na]': 'CC(=O)O[Na]'}          # covalent stays covalent: split_salts() owns that
    for drawn, after in expected.items():
        mol = smiles(drawn)
        mol.standardize()
        assert mol.canonical_bytes == smiles(after).canonical_bytes, drawn
        assert not mol.check_valence(), drawn


def test_canonicalize_does_not_undo_the_repair():
    mol = smiles('CC(=O)O.[Na]')
    mol.canonicalize()
    assert mol.canonical_bytes == smiles('CC(=O)[O-].[Na+]').canonical_bytes


def test_a_free_s_block_metal_beside_water_or_an_alcohol_is_the_alcoholate():
    """Through `standardize()` and through `canonicalize()`, which reaches this stage by running it: a
    hydroxide's own hydrogen comes back from `calc_implicit` like any other."""
    for drawn, after in (('CCO.[Na]', 'CC[O-].[Na+]'),
                         ('O.[Na]', '[OH-].[Na+]'),
                         ('CC(C)(C)O.[K]', 'CC(C)(C)[O-].[K+]'),
                         ('CCS.[Na]', 'CC[S-].[Na+]'),
                         ('C[Si](C)(C)O.[Na]', 'C[Si](C)(C)[O-].[Na+]'),
                         ('CCO.[Zn]', 'CCO.[Zn]')):        # not the s block: left as drawn
        for pipeline in ('standardize', 'canonicalize'):
            mol = smiles(drawn)
            getattr(mol, pipeline)()
            assert mol.canonical_bytes == smiles(after).canonical_bytes, (drawn, pipeline)
            assert not mol.check_valence(), (drawn, pipeline)
    mol = smiles('O.[Na]')
    mol.standardize()
    assert next(atom for atom in mol.atoms() if atom.element == 8).total_h == 1


def test_the_log_carries_one_stage_name_for_one_call():
    mol = smiles('CC(=O)O.[Na]')
    mol.standardize()
    assert {record.stage for record in mol.log} == {'standardize'}


# Free metal salts through both entry points


#: §12.2's worked table, one row per case.  `None` as the answer means the record comes back as drawn and
#: the refusal is logged -- the invariant being that a refusal writes nothing at all, not that it writes
#: something harmless.
CHARGE_FIXES = (
    ('CC(=O)O.[Na]', 'CC(=O)[O-].[Na+]'),                   # step 1, then case 3
    ('CC(=O)O.[Na+]', 'CC(=O)[O-].[Na+]'),                  # case 3
    ('CC(=O)[O-].[Na+]', 'CC(=O)[O-].[Na+]'),               # case 1, nothing written
    ('CC(=O)O.CC(=O)O.[Mg]', 'CC(=O)[O-].CC(=O)[O-].[Mg+2]'),
    ('O=S(=O)([O-])[O-].[Mg+2]', 'O=S(=O)([O-])[O-].[Mg+2]'),   # case 1
    ('CS(=O)(=O)O.[Na]', 'CS(=O)(=O)[O-].[Na+]'),           # rung 1
    ('Cl.[Na]', '[Cl-].[Na+]'),                              # rung 3
    ('Oc1ccccc1.[Na]', '[O-]c1ccccc1.[Na+]'),                # rung 5
    ('CCS.[Na]', 'CC[S-].[Na+]'),                            # rung 5: a thiol, for any metal at all
    ('CCO.[Na]', 'CC[O-].[Na+]'),                            # rung 6: only an s-block metal opens this
    ('[K+].CCO', '[K+].CC[O-]'),
    ('[K+].CCO.Cl', '[K+].CCO.[Cl-]'),
    ('[K+].CCO.[Cl-]', '[K+].CCO.[Cl-]'),
    ('O.[Na+]', '[OH-].[Na+]'),
    ('O.[Na]', '[OH-].[Na+]'),
    ('[Mg+].[Cl-].[Cl-]', '[Mg+2].[Cl-].[Cl-]'),
    ('O.O.[Mg]', '[OH-].[OH-].[Mg+2]'),                      # two equivalents, two sites
    ('CC(=O)O.CCO.[Na]', 'CC(=O)[O-].CCO.[Na+]'),            # rung 4 beats rung 6: the acid spends it
    ('CCO.[Sc]', None),                                      # d block: an alcohol is no site for it
    ('CCO.[Al]', None),                                      # p block: the same
    ('CCO.[Be]', None),                                      # the s-block metal that reduces neither
    ('CC(=O)O.[Mg]', None),                                  # case 4: one equivalent, two wanted
    ('CC(=O)O.[Zn]', None),                                  # step 1 refused
    ('CCCCCC.[Na+]', None),                                  # case 4: nothing to sit on
    ('[Na]', None),                                          # case 4: a lone metal is the metal
    ('[Ce]', None),                                          # the f block: valence_electrons is 0
    ('[Al+].[O-]S(=O)(=O)[O-]', None),                       # case 2: +3 against two anion equivalents
    ('CCN.Cl', 'CCN.Cl'),                                    # neutral amine beside a neutral acid
)


def _fixed(spelling):
    """Run the public method and identify the atoms whose charges changed."""
    mol = smiles(spelling)
    before = {n: mol.charge_of(n) for n in mol}
    changed = mol.fix_salt_charges()
    written = {n for n, charge in before.items() if mol.charge_of(n) != charge}
    assert changed is bool(written)
    log = mol.log.by_stage('fix-salt-charges')
    assert {n for record in log if record.severity == REPAIRED for n in record.atoms} == written
    return mol, written, log


@mark.parametrize('spelling, expected', CHARGE_FIXES)
def test_metal_charge_repair_is_the_worked_table(spelling, expected):
    mol, written, log = _fixed(spelling)
    standard = smiles(spelling)
    standard.standardize()
    assert mol == standard
    if expected is None:
        assert mol.canonical_bytes == smiles(spelling).canonical_bytes, spelling
        assert not written, spelling
        assert log and all(record.severity == REFUSED for record in log), spelling
    else:
        assert mol.canonical_bytes == smiles(expected).canonical_bytes, spelling
        assert not mol.fix_salt_charges()


def test_a_refusal_writes_nothing_at_all():
    for spelling in ('[Na]', 'CC(=O)O.[Zn]', 'CC(=O)O.[Mg]'):
        mol, written, _ = _fixed(spelling)
        assert format(mol) == format(smiles(spelling)), spelling
        assert written == set(), spelling


def test_the_written_ids_are_the_atoms_whose_charge_moved():
    mol, written, _ = _fixed('CC(=O)O.[Na]')
    assert len(written) == 2
    assert {mol.atom(n).charge for n in written} == {-1, 1}


def test_the_chosen_site_and_the_moved_charge_are_named_in_the_log():
    _, _, log = _fixed('CC(=O)O.[Na]')
    assert {record.rule for record in log} == {'salts:metal-charge', 'salts:charge-transfer'}
    assert all(record.severity == REPAIRED for record in log)
    transfer = next(record for record in log if record.rule == 'salts:charge-transfer')
    assert 'salts:carboxylic-oh' in transfer.message


def test_a_metal_protic_site_is_named_in_the_log_like_any_other():
    _, _, log = _fixed('CCO.[Na]')
    transfer = next(record for record in log if record.rule == 'salts:charge-transfer')
    assert 'salts:alcohol-oh' in transfer.message and 'rung 6' in transfer.message


def test_the_alcohol_is_a_site_for_the_s_block_and_for_no_other_metal():
    """The ruling: a free group 1 or 2 metal does not stand beside a hydroxyl.  Beryllium is the one
    s-block metal outside it, and the d and p blocks are outside it as blocks."""
    for symbol in ('Li', 'Na', 'K', 'Cs', 'Mg', 'Ca', 'Ba'):
        # one alcohol per equivalent: the stage is all-or-nothing, so a group 2 metal needs two
        charge = smiles('[%s]' % symbol).atom(1).valence_electrons
        mol, written, log = _fixed('.'.join(['CCO'] * charge + ['[%s]' % symbol]))
        assert written, symbol
        assert all(record.severity == REPAIRED for record in log), symbol
        assert sum(atom.charge for atom in mol.atoms() if atom.charge > 0) == charge, symbol
    for symbol in ('Be', 'Sc', 'Al', 'Zn', 'Fe', 'Ce'):
        mol, written, log = _fixed('.'.join(['CCO'] * 4 + ['[%s]' % symbol]))
        assert not written, symbol
        assert all(record.severity == REFUSED for record in log), symbol


def test_a_thiol_is_an_acid_for_every_metal_and_not_a_metal_protic_site():
    """The sulfur rows are `protic_acid`, so they need no s-block gate -- what gates them is the same
    determinate-valence step every acid goes through."""
    mol, written, log = _fixed('CCS.CCS.CCS.[Al]')
    assert mol.canonical_bytes == smiles('CC[S-].CC[S-].CC[S-].[Al+3]').canonical_bytes
    assert all(record.severity == REPAIRED for record in log)
    # and the alcohol is not, for the same metal and the same count
    mol, written, log = _fixed('CCO.CCO.CCO.[Al]')
    assert not written and all(record.severity == REFUSED for record in log)


def test_the_ladder_picks_the_more_acidic_of_two_sites():
    # a phenol and a carboxylic acid on one molecule: rung 4 beats rung 5
    mol, written, log = _fixed('OC(=O)c1ccccc1O.[Na]')
    assert mol.canonical_bytes == smiles('[O-]C(=O)c1ccccc1O.[Na+]').canonical_bytes
    transfer = next(record for record in log if record.rule == 'salts:charge-transfer')
    assert 'salts:carboxylic-oh' in transfer.message and 'rung 4' in transfer.message


def test_the_n_h_rows_fire_and_the_azoles_refuse():
    for spelling, expected in (('O=S1(=O)NC(=O)c2ccccc21.[Na]',
                                'O=S1(=O)[N-]C(=O)c2ccccc21.[Na+]'),
                               ('O=C1NC(=O)NC1(c1ccccc1)c1ccccc1.[Na]',
                                'O=C1[N-]C(=O)NC1(c1ccccc1)c1ccccc1.[Na+]'),
                               ('[nH]1nnnc1c1ccccc1.[Na]', '[n-]1nnnc1c1ccccc1.[Na+]')):
        mol, _, _ = _fixed(spelling)
        assert mol.canonical_bytes == smiles(expected).canonical_bytes, spelling
    for spelling in ('c1cc[nH]c1.[Na]', 'c1cnc[nH]1.[Na]', 'c1cn[nH]c1.[Na]'):
        mol, written, log = _fixed(spelling)
        assert mol.canonical_bytes == smiles(spelling).canonical_bytes, spelling
        assert not written and log, spelling


def test_case_2_raises_every_metal_to_its_group_number():
    # one ionic charge per metal: two magnesiums take +2 each, and four anion equivalents want exactly that
    mol, written, _ = _fixed('O=S(=O)([O-])[O-].O=S(=O)([O-])[O-].[Mg+].[Mg+]')
    assert sorted(mol.atom(n).charge for n in written if mol.atom(n).is_metal) == [2, 2]


def test_case_2_refuses_when_the_group_numbers_fall_short():
    # sodium at +1 against two chlorides: no second charge is available to it
    mol, written, log = _fixed('[Cl-].[Cl-].[Na]')
    assert format(mol) == format(smiles('[Cl-].[Cl-].[Na]'))
    assert written == set()
    assert len(log) == 1 and log[0].severity == REFUSED
    assert '+1' in log[0].message and '2 drawn anion' in log[0].message


def test_case_2_refuses_when_the_group_numbers_overshoot():
    # aluminium's group number is +3 and sulfate draws two anion equivalents; over and under are one refusal
    mol, written, log = _fixed('[Al+].[O-]S(=O)(=O)[O-]')
    assert format(mol) == format(smiles('[Al+].[O-]S(=O)(=O)[O-]'))
    assert written == set()
    assert len(log) == 1 and log[0].severity == REFUSED
    assert '+3' in log[0].message and '2 drawn anion' in log[0].message


def test_case_2_refuses_a_count_that_is_not_a_charge():
    """The raise target is the group number, so a metal whose valence electron count states no single
    ionic charge refuses the record: zinc's count is 12, and the f block states none at all."""
    for spelling, phrase in (('[Zn+].[O-]C(=O)C(=O)[O-]', 'a count and not a charge'),
                             ('[Ce+].[O-]C(=O)C(=O)[O-]', 'not known')):
        mol, written, log = _fixed(spelling)
        assert format(mol) == format(smiles(spelling)), spelling
        assert written == set(), spelling
        assert len(log) == 1 and log[0].severity == REFUSED, spelling
        assert phrase in log[0].message, spelling


def test_a_refused_case_2_leaves_no_hydrogen_behind():
    """A refusal writes no charge, and `standardize()` derives a hydrogen count only where one moved, so
    the brutto formula and the metal's implicit count come back exactly as drawn."""
    mol = smiles('[Al+].[O-]S(=O)(=O)[O-]')
    metal = next(atom.n for atom in mol.atoms() if atom.is_metal)
    brutto, hydrogens = mol.brutto, mol.implicit_h_of(metal)
    mol.standardize()
    assert mol.brutto == brutto
    assert mol.implicit_h_of(metal) == hydrogens
    assert mol.canonical_bytes == smiles('[Al+].[O-]S(=O)(=O)[O-]').canonical_bytes


#: A free metal drawn with a hydrogen, one record per path that would have written its charge: the four
#: acidity rungs an alcohol, water, a carboxylic acid and a benzylic alcohol reach, and the case-2 raise.
#: `[H-].[Na+].CCO` is the control -- drawn ionically, the hydride is a component and nothing is at risk.
HYDRIDE_RECORDS = ('[NaH]', '[NaH].CCO', '[NaH].O', '[NaH].CC(=O)O', '[NaH].c1ccccc1CO', '[KH].CCO',
                   '[AlH2].CCO', '[MgH+].[O-]S(=O)(=O)[O-]')


@mark.parametrize('spelling', HYDRIDE_RECORDS)
def test_an_implicit_hydrogen_on_the_free_metal_refuses_the_transfer(spelling):
    """Charging a free metal drops nothing it was drawn with.

    `[NaH].CCO` is sodium hydride in ethanol AS DRAWN.  Sodium ethoxide and H2 is a reaction, not a
    repair, and the hydride has nowhere to go, so the record is left alone -- the guard `split_salts()`
    already applies before cutting a bond, on the path that writes a charge without cutting one.
    """
    mol = smiles(spelling)
    metal = next(atom.n for atom in mol.atoms() if atom.is_metal)
    brutto, hydrogens = mol.brutto, mol.implicit_h_of(metal)
    log = mol.log
    mol.standardize()
    assert mol.brutto == brutto, spelling
    assert mol.implicit_h_of(metal) == hydrogens, spelling
    assert mol.canonical_bytes == smiles(spelling).canonical_bytes, spelling
    assert 'implicit hydrogen' in log.refused()[0], spelling


def test_the_ionically_drawn_hydride_is_not_the_guard_s_business():
    """`[H-]` is a component and not a count on the metal, so the record standardizes as any other."""
    mol = smiles('[H-].[Na+].CCO')
    brutto = mol.brutto
    mol.standardize()
    assert mol.brutto == brutto
    assert mol.canonical_bytes == smiles('[H-].[Na+].CCO').canonical_bytes
    assert not mol.log.refused()


def test_case_2_requires_drawn_anions():
    mol, written, log = _fixed('[Na-]')
    assert mol.canonical_bytes == smiles('[Na-]').canonical_bytes
    assert written == set()
    assert len(log) == 1 and log[0].severity == REFUSED


def test_step_1_refusal_message_names_the_cut():
    # `[Ce]`: electrons == 0, count not known for the f block
    _, _, ce_log = _fixed('[Ce]')
    assert len(ce_log) == 1 and ce_log[0].severity == REFUSED
    # `CC(=O)O.[Zn]`: electrons == 12, a valence electron count and not a charge
    _, _, zn_log = _fixed('CC(=O)O.[Zn]')
    assert len(zn_log) == 1 and zn_log[0].severity == REFUSED
    # each message names its own cut and not the other
    assert 'not known' in ce_log[0].message and 'not known' not in zn_log[0].message
    assert 'a count' in zn_log[0].message and 'a count' not in ce_log[0].message


@mark.parametrize('dry', ['N.N.N.N.[Pt]', 'N.[ReH7]', 'N.N.Cl'])
def test_water_leaves_an_ammine_or_ammonium_salt(dry):
    m = smiles(dry + '.O.O')
    m.canonicalize()
    answer = m.decompose_salts()
    assert answer.without_stabilizers() == smiles(dry)
    assert answer.equivalents_by_species() == {'salts:water': 2}
    assert 'stabilizer_only' not in answer.tags


@mark.parametrize('text', ['[Pt].O', 'N.[Pt].CO', 'N.O', 'N.[Pt].O.CO'])
def test_the_ammine_exception_is_limited_to_water(text):
    assert not smiles(text).decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES).stabilizers


@mark.parametrize('ion, acid, base', [
    ('C[N+](N)=C(N)N', 'I', 'CN(N)C(N)=N'),
    ('CNC1=NC=[N+](C)C1=O', 'Cl', 'CN=C1N=CN(C)C1=O'),
])
def test_conjugated_iminium_halides_reach_the_free_base(ion, acid, base):
    salt = smiles(f'[{acid}-].{ion}')
    expected = smiles(base)
    expected.canonicalize()
    formula = salt.brutto_formula
    assert salt.decompose_salts().parents[0].residual_charge == 0
    assert salt.canonicalize() and not salt.canonicalize()
    assert not int(salt) and salt.brutto_formula == formula and not salt.check_valence()
    assert salt.decompose_salts().without_stabilizers() == expected
    assert not smiles(ion).neutralize()
    free = smiles(ion)
    assert free.neutralize(keep_charge=False)
    free.canonicalize()
    assert free == expected


@mark.parametrize('ion', ['C[N+](C)=C(N(C)C)N(C)C', 'C[N+](C)=CN([2H])C', 'C[N+](C)=CN~[Cu]'])
def test_an_iminium_without_an_available_proton_stays_charged(ion):
    m = smiles(ion + '.[Cl-]')
    assert not m.neutralize()
    assert not m.decompose_salts().stabilizers


@mark.parametrize('cation', ['Nc1cccc[n+]1C', 'C[N+]1=CC=CC=C1N', 'C[N+]1=C(N)C=CC=C1'])
def test_ring_amidinium_neutralization_is_local_and_independent_of_kekule_form(cation):
    molecule = smiles(cation + '.[I-].c1ccccc1')
    assert molecule.neutralize()
    assert molecule == smiles('CN1C(=N)C=CC=C1.I.c1ccccc1')
    assert not molecule.neutralize() and not molecule.check_valence()
    free = smiles(cation)
    assert not free.neutralize()
    assert free.neutralize(keep_charge=False) and free == smiles('CN1C(=N)C=CC=C1')


def test_ring_amidinium_still_balances_a_halide_drawn_as_hx():
    for acid in ('I', '[I-]'):
        molecule = smiles('Nc1cccc[n+]1C.' + acid)
        molecule.canonicalize()
        assert molecule == smiles('CN1C(=N)C=CC=C1.I')
        assert not molecule.canonicalize()


@mark.parametrize('ion', ['C[n+]1ccccc1', 'C[N+]1=CCCC=C1N', 'C[n+]1ccccc1N([2H])C', 'C[n+]1ccccc1N~[Cu]'])
def test_ring_amidinium_requires_an_alternating_ring_and_a_mobile_hydrogen(ion):
    molecule = smiles(ion + '.[Cl-]')
    before = molecule.canonical_bytes
    assert not molecule.neutralize()
    assert molecule.canonical_bytes == before


@mark.parametrize('ion', ['C[N+]1=CCCC=C1N', 'C[n+]1ccccc1N([2H])C'])
def test_a_ring_without_a_valid_transfer_keeps_its_counterion(ion):
    salt = smiles(ion + '.Cl')
    assert salt.fix_salt_charges()
    assert salt == smiles(ion + '.[Cl-]')
    assert not salt.neutralize()
