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
"""SMILES stereo marks that state no configuration: conflicting directions and the CXSMILES `w:` and
`ctu:` fields.  Structures: bromochlorofluoromethane, but-2-ene, 1-bromo-2-chloro-2-fluoroethene.
"""

from pytest import mark

from .. import STEREO_AND, STEREO_OR, read_smiles


def _cis_trans(mol):
    (unit,) = [u for u in mol.stereo_units() if u['kind'] == 1]
    return mol.parity_of(unit['anchor'])


def _rules(mol):
    return [r.rule for r in mol.log]


@mark.parametrize('text', ['C(/F)(/Cl)=C/Br', r'F/C(\Cl)=C/Br'])
def test_two_substituents_on_one_side_leave_the_double_bond_unset(text):
    mol = read_smiles(text)
    assert _cis_trans(mol) == 0
    assert 'smiles:stereo-same-side' in _rules(mol), mol.log


def test_opposite_substituents_still_configure():
    mol = read_smiles(r'C(/F)(\Cl)=C/Br')
    assert _cis_trans(mol)
    assert 'smiles:stereo-same-side' not in _rules(mol), mol.log


def test_a_wavy_bond_unsets_a_centre():
    assert read_smiles('F[C@H](Cl)Br').parity_of(2)
    mol = read_smiles('F[C@H](Cl)Br |w:1.0|')
    assert mol.parity_of(2) == 0
    assert 'smiles:cx-wavy-bond' in _rules(mol), mol.log


def test_a_wavy_bond_at_a_terminal_unsets_the_double_bond():
    mol = read_smiles('C/C=C/C |w:1.0|')
    assert _cis_trans(mol) == 0
    assert 'smiles:cx-cis-trans-unknown' in _rules(mol), mol.log


def test_ctu_unsets_the_double_bond_it_names():
    assert _cis_trans(read_smiles('C/C=C/C')) == 1
    mol = read_smiles('C/C=C/C |ctu:1|')
    assert _cis_trans(mol) == 0
    assert 'smiles:cx-cis-trans-unknown' in _rules(mol), mol.log


@mark.parametrize('text, rule', [('F[C@H](Cl)Br |w:9.0|', 'smiles:cx-wavy-bad-index'),
                                 ('C/C=C/C |ctu:7|', 'smiles:cx-ctu-bad-index'),
                                 ('C/C=C/C |ctu:x|', 'smiles:stereo-field-malformed'),
                                 ('F[C@H](Cl)Br |w:1|', 'smiles:stereo-field-malformed')])
def test_a_bad_field_is_logged_and_the_rest_is_read(text, rule):
    mol = read_smiles(text)
    assert rule in _rules(mol), mol.log
    units = [u for u in mol.stereo_units() if u['stereogenic']]
    assert all(mol.parity_of(u['anchor']) for u in units), 'the marks the field did not name stand'


def test_a_wedge_on_a_tetrahedral_centre_is_not_applied():
    mol = read_smiles('F[C@H](Cl)Br |wU:1.0|')
    assert mol.parity_of(2)
    assert [(r.rule, r.atoms) for r in mol.log] == [('smiles:cx-wedge-not-applied', (2,))]


def test_only_the_unused_wedge_names_its_narrow_end_in_the_log():
    mol = read_smiles('FC(Cl)Br.CC1=CC=CC(I)=C1N1C(C)=CC=C1Br |wU:1.0,11.10|')
    assert not mol.parity_of(2)
    [axis] = [u for u in mol.stereo_units() if u['owners'] == (12, 13)]
    assert axis['parity']
    assert [(r.rule, r.atoms) for r in mol.log] == [('smiles:cx-wedge-not-applied', (2,))]


def test_group_zero_is_renumbered():
    mol = read_smiles('F[C@H](Cl)Br |&0:1|')
    assert mol.stereo_groups() == {(STEREO_AND, 1): [2]}
    assert 'smiles:stereo-group-renumbered' in _rules(mol), mol.log


@mark.parametrize('text, rule, atoms', [
    ('CC(O)CC |w:1.0|', 'smiles:cx-wavy-bond', (2,)),
    ('CC=C=CC |w:1.0|', 'smiles:cx-wavy-bond', (3,)),
    ('CC=CC |w:2.2|', 'smiles:cx-cis-trans-unknown', (2, 3)),
    ('CC=CC |ctu:1|', 'smiles:cx-cis-trans-unknown', (2, 3)),
    ('C[C@?H](F)Cl', 'smiles:stereo-unknown', (2,)),
    ('C[Pt@SP1](F)(Cl)Br', 'smiles:chiral-class-unsupported', (2,)),
    ('C/C=CC', 'smiles:stereo-one-sided', (2, 3)),
    ('C[C@H](F)Cl |w:1.6|', 'smiles:cx-wavy-bad-index', (2,)),
    ('C[C@H](F)Cl |&1:x|', 'smiles:stereo-group-malformed', ()),
    ('C[C@H](F)Cl |ctu:|', 'smiles:stereo-field-malformed', ()),
])
def test_each_mark_identifies_the_affected_atoms(text, rule, atoms):
    m = read_smiles(text)
    [event] = m.log
    assert (event.rule, event.atoms) == (rule, atoms)
    if rule == 'smiles:cx-wavy-bad-index':
        assert m.parity_of(2)


@mark.parametrize('text, owners', [
    ('C/C=C/C |&1:1,o2:2|', (2, 3)),
    ('C/C=C/C |&1:2,o2:1|', (2, 3)),
    ('CC=[C@]=CC |&1:3,o2:1|', (2, 4)),
    ('CC=[C@]=CC |&1:1,o2:2|', (2, 4)),
    ('CC=[C@]=CC |&1:2,o2:3|', (2, 4)),
])
def test_groups_referring_to_the_same_axis_keep_the_first_in_text_order(text, owners):
    m = read_smiles(text)
    assert m.stereo_groups() == {(STEREO_AND, 1): [owners]}
    [event] = m.log
    assert event.rule == 'smiles:stereo-group-duplicate'
    assert event.atoms == (m.stereo_group_anchor_of(owners),)


def test_repeated_membership_in_one_group_is_harmless():
    m = read_smiles('CC=[C@]=CC |&1:1,1,2,3|')
    assert m.stereo_groups() == {(STEREO_AND, 1): [(2, 4)]}
    assert not m.log
    m = read_smiles('CC=[C@]=CC {A2=M;&1:3}')
    assert m.stereo_groups() == {(STEREO_AND, 1): [(2, 4)]}
    assert m.atom_cips() == {3: 'M'}


def test_renumbering_can_use_the_full_range_independently_for_and_and_or():
    fields = ','.join(f'{label}{i + 100}:{offset + i}' for label, offset in [('&', 0), ('o', 63)]
                      for i in range(63))
    mol = read_smiles('C' * 126 + f' |{fields}|')
    assert mol.stereo_groups() == {(kind, i): [offset + i] for kind, offset in [(STEREO_AND, 0), (STEREO_OR, 63)]
                                   for i in range(1, 64)}
    assert _rules(mol) == ['smiles:stereo-group-renumbered'] * 126


def test_remap_moves_structured_log_targets_only_on_the_relabelled_copy():
    m = read_smiles('C/C=CC')
    n = m.copy()
    n.remap({2: 300, 3: 2})
    assert n.log[0].atoms == (300, 2)
    assert m.log[0].atoms == (2, 3)
    assert n.log[0].message == m.log[0].message


@mark.parametrize('index', [1, 2, 3])
def test_ctu_resolves_every_chain_bond_of_a_planar_cumulene(index):
    assert _cis_trans(read_smiles('C/C=C=C=C/C'))
    m = read_smiles(f'C/C=C=C=C/C |ctu:{index}|')
    assert not _cis_trans(m)
    assert [(r.rule, r.atoms) for r in m.log] == [('smiles:cx-cis-trans-unknown', (2, 5))]


@mark.parametrize('field', ['w:1.0', 'w:2.1', 'w:3.3', 'w:4.4', 'w:2.2,ctu:1,3'])
def test_a_wavy_atom_on_a_planar_cumulene_overrides_geometry_once(field):
    m = read_smiles(f'C/C=C=C=C/C |{field}|')
    assert not _cis_trans(m)
    assert [(r.rule, r.atoms) for r in m.log] == [('smiles:cx-cis-trans-unknown', (2, 5))]


@mark.parametrize('drawing, field, rule', [
    ('C[C@H](O)CC', '&1:4294967297', 'smiles:stereo-group-malformed'),
    ('C[C@H](O)CC', 'w:4294967297.0', 'smiles:stereo-field-malformed'),
    ('C[C@H](O)CC', 'w:1.4294967296', 'smiles:stereo-field-malformed'),
    ('C/C=C/C', 'ctu:4294967297', 'smiles:stereo-field-malformed'),
])
def test_large_indices_never_wrap_to_a_real_stereo_site(drawing, field, rule):
    m = read_smiles(f'{drawing} |{field}|')
    assert m == read_smiles(drawing) and not m.stereo_groups()
    assert _rules(m) == [rule]


def test_ctu_on_a_single_bond_leaves_the_drawing_alone():
    m = read_smiles('C/C=C/C |ctu:0|')
    assert _cis_trans(m)
    assert [(r.rule, r.atoms) for r in m.log] == [('smiles:cx-ctu-not-applied', (1, 2))]


def test_duplicate_claims_are_compared_in_their_own_descriptor_alphabet():
    m = read_smiles('C[C@H](O)CC {A1=S;A1=S;A1=s}')
    assert m.atom_cips() == {2: 'S'}
    assert [(r.rule, r.atoms) for r in m.log] == [('smiles:cip-duplicate', (2,))]
    m = read_smiles('C/C=C/C {B1,2=e;B2,1=E;B2,1=Z}')
    assert m.bond_cips() == {(2, 3): 'E'}
    assert [(r.rule, r.atoms) for r in m.log] == [('smiles:cip-duplicate', (2, 3))]


def test_both_spellings_of_the_same_axial_field_keep_the_first_configuration():
    binol = 'Oc1ccc2ccccc2c1-c1c(O)ccc2ccccc12'
    m = read_smiles(binol + ' {C10,11=@;C11,10=@;C11,10=@@}')
    assert m == read_smiles(binol + ' {C10,11=@}')
    assert m != read_smiles(binol + ' {C11,10=@@}')
    assert [(r.rule, r.atoms) for r in m.log] == [('smiles:brace-axis-duplicate', (12, 11))]
