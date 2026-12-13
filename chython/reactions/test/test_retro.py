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
"""`retro()`: every one-step precursor set the corpus turns into the target, verified forward."""
import pytest
from .._enumerate import react, retro
from ...core import MoleculeContainer, read_smiles


def _target(smiles):
    molecule = read_smiles(smiles)
    molecule.canonicalize()
    return molecule


def _answers(smiles, reaction):
    return [(out.rule_id, format(out.reaction)) for out in retro(_target(smiles), reaction=reaction)]


def test_an_amide_comes_from_every_acyl_source_the_corpus_has():
    """Each acyl source answers under the family of its conditions: the free acid and its salt under
    `amidation`, the acyl halides under `acyl_halide_amidation`, the N-O and aryl esters under
    `activated_ester_amidation`."""
    assert _answers('CC(=O)Nc1ccccc1', 'amidation') == [
        ('reactions:2', 'C(C)(=O)O.c1c(N)cccc1>>c1ccc(NC(=O)C)cc1'),
        ('reactions:528', 'C(C)([O-])=O.c1c(N)cccc1>>c1ccc(NC(=O)C)cc1')]
    assert _answers('CC(=O)Nc1ccccc1', 'acyl_halide_amidation') == [
        ('reactions:514', 'C(C)(=O)Cl.c1c(N)cccc1>>c1ccc(NC(=O)C)cc1'),
        ('reactions:520', 'C(C)(=O)Br.c1c(N)cccc1>>c1ccc(NC(=O)C)cc1'),
        ('reactions:524', 'C(C)(=O)F.c1c(N)cccc1>>c1ccc(NC(=O)C)cc1')]
    assert _answers('CC(=O)Nc1ccccc1', 'activated_ester_amidation') == [
        ('reactions:532', 'O=C1N(C(CC1)=O)OC(=O)C.c1c(N)cccc1>>c1ccc(NC(=O)C)cc1'),
        ('reactions:1034', 'c1(ccccc1)OC(C)=O.c1c(N)cccc1>>c1ccc(NC(=O)C)cc1')]


def test_every_leaving_group_alternative_is_its_own_outcome_and_symmetry_is_one():
    """Biphenyl has one biaryl bond seen from two ends; row 8 answers once per halide, not twice."""
    row = [answer for rule_id, answer in _answers('c1ccc(-c2ccccc2)cc1', 'suzuki') if rule_id == 'reactions:8']
    assert row == ['B(O)(c1ccccc1)O.c1c(Cl)cccc1>>c1cc(-c2ccccc2)ccc1',
                   'B(O)(c1ccccc1)O.c1c(Br)cccc1>>c1cc(-c2ccccc2)ccc1',
                   'B(O)(c1ccccc1)O.c1c(I)cccc1>>c1cc(-c2ccccc2)ccc1']


def test_a_lactam_opens_to_one_precursor():
    assert _answers('O=C1CCCN1', 'amidation') == [('reactions:1', 'C(O)(CCCN)=O>>C1CCC(N1)=O'),
                                                  ('reactions:526', 'C(N)CCC(=O)[O-]>>C1CCC(N1)=O')]
    assert _answers('O=C1CCCN1', 'acyl_halide_amidation') == [('reactions:4', 'C(Cl)(CCCN)=O>>C1CCC(N1)=O')]


def test_an_inverting_row_hands_back_the_other_configuration():
    answers = _answers('CC[C@@H](C)Oc1ccccc1', 'phenol_alkylation')
    assert ('reactions:17', 'C(C)[C@@H](Br)C.c1c(O)cccc1>>c1ccccc1O[C@H](C)CC') in answers


def test_a_racemate_through_an_inverting_row_states_the_inversion_once():
    """The reaction's one AND collection over a reactant and a product centre is the inversion; an answer
    built from precursors relabelled after the forward run would state retention.  Either drawn phase of the
    racemate is one target."""
    want = [('reactions:17', f'C(C)[C@H]({x})C.c1c(O)cccc1>>c1ccccc1O[C@@H](C)CC |&1:2,19|') for x in ('Cl', 'Br', 'I')]
    for drawn in ('CC[C@@H](C)Oc1ccccc1 |&1:2|', 'CC[C@H](C)Oc1ccccc1 |&1:2|'):
        assert [a for a in _answers(drawn, 'phenol_alkylation') if a[0] == 'reactions:17'] == want


def test_an_unconfigured_centre_accepts_what_the_forward_row_makes():
    assert _answers('CC(O)CC', 'ketone_to_alcohol') == [
        ('reactions:46', 'C(C)C(C)=O>>C(C)[C@H](O)C |&1:7|')]


def test_a_configured_centre_must_come_back_configured():
    """`ketone_to_alcohol` makes a racemate, so it cannot make one drawn enantiomer."""
    assert _answers('CC[C@H](C)O', 'ketone_to_alcohol') == []
    assert _answers('CC[C@@H](O)C |&1:2|', 'ketone_to_alcohol') == [
        ('reactions:46', 'C(C)C(C)=O>>C(C)[C@@H](O)C |&1:7|')]      # the racemate in its stored phase


def test_an_or_collection_across_two_precursors_comes_back_absolute():
    """`o1` over a centre of each half states their relative configuration; two precursors each `o1` would
    not, so each is drawn absolute with the target's signs."""
    assert _answers('C[C@H](N)C(=O)N[C@@H](C)c1ccccc1 |o1:1,6|', 'amidation') == [
        ('reactions:1', 'C([C@H](C)N)(=O)O.[C@H](C)(c1ccccc1)N>>O=C([C@H](C)N)N[C@@H](C)c1ccccc1 |a:1,6,17,21|'),
        ('reactions:526',
         'C([C@H](C)N)([O-])=O.[C@H](C)(c1ccccc1)N>>O=C([C@H](C)N)N[C@@H](C)c1ccccc1 |a:1,6,17,21|')]


def test_an_or_collection_is_met_by_its_drawn_signs_and_never_split():
    """The drawn signs of an OR collection name the isomer; `|o1:1,o2:6|` states no relative configuration."""
    from .._enumerate import _Target, _is_target
    target = _Target(_target('C[C@H](N)C(=O)N[C@@H](C)c1ccccc1 |o1:1,6|'))
    assert _is_target([read_smiles('C[C@H](N)C(=O)N[C@@H](C)c1ccccc1')], target)
    assert not _is_target([read_smiles('C[C@@H](N)C(=O)N[C@H](C)c1ccccc1')], target)
    assert not _is_target([read_smiles('C[C@H](N)C(=O)N[C@H](C)c1ccccc1')], target)
    assert not _is_target([read_smiles('C[C@H](N)C(=O)N[C@@H](C)c1ccccc1 |o1:1,o2:6|')], target)


def test_one_diastereomer_of_what_the_row_makes_is_the_target():
    """The row reduces beside a configured centre to a 1:1 pair of diastereomers; separation or the
    reaction's selectivity gives either, and the reaction states the mixture the row makes."""
    for drawn in ('C[C@H](O)[C@@H](C)c1ccccc1', 'C[C@@H](O)[C@@H](C)c1ccccc1'):
        assert _answers(drawn, 'ketone_to_alcohol') == [
            ('reactions:46', 'c1ccc(cc1)[C@H](C)C(C)=O>>c1ccccc1[C@H](C)[C@@H](C)O |&1:19|')]


def test_a_relative_configuration_is_separated_from_a_racemic_precursor():
    """`&1` over both centres is one racemic diastereomer; the racemic ketone gives it by separation."""
    assert _answers('C[C@H](O)[C@@H](C)c1ccccc1 |&1:1,3|', 'ketone_to_alcohol') != []


def test_one_isomer_of_unknown_configuration_is_separated_from_one_precursor_isomer():
    """`o1` over both centres: the ketone `o1` at its one centre, reduced and separated, is that isomer."""
    assert _answers('C[C@H](O)[C@@H](C)c1ccccc1 |o1:1,3|', 'ketone_to_alcohol') == [
        ('reactions:46', 'c1ccc(cc1)[C@H](C)C(C)=O>>c1ccccc1[C@H](C)[C@@H](C)O |&1:19,o1:6,17|')]


def test_one_enantiomer_of_a_racemate_is_never_separated():
    """A resolution is not a separation: with no centre outside a racemate, no pure isomer comes back."""
    assert _answers('C[C@H](O)CCc1ccccc1', 'ketone_to_alcohol') == []


def test_a_separated_centre_is_stated_absolute_beside_a_configured_one():
    """A deoxygenative coupling destroys the carbinol centre and makes the new one racemic; separated beside
    the precursor's own configured centre, the pair are diastereomers and the new centre is stated ABS."""
    answers = _answers('c1ccc(nc1)[C@@H]1C[C@@H](C(N2CCCCC2)=O)N(C(=O)OC(C)(C)C)C1 |a:6,8|',
                       'deoxygenative_coupling')
    assert [rule for rule, _ in answers] == ['reactions:94'] * 3 + ['reactions:95']
    assert all('[C@@H](CC(C1)O)' in reaction for _, reaction in answers[:3])


def test_an_achiral_configuration_is_separated_from_an_unconfigured_product():
    """cis-1,3-disubstituted cyclobutane is its own mirror image: picking it out of cis + trans is a
    separation; picking (R)-butan-2-ol out of a racemate is a resolution."""
    from .._enumerate import _Target, _is_target
    cis = _Target(_target('OC(=O)[C@H]1C[C@@H](c2ccccc2)C1'))
    assert not cis.chiral and _is_target([read_smiles('OC(=O)C1CC(c2ccccc2)C1')], cis)
    butanol = _Target(_target('C[C@H](O)CC'))
    assert butanol.chiral and not _is_target([read_smiles('CC(O)CC')], butanol)


def test_an_untouched_component_rides_with_the_first_precursor():
    assert _answers('CC(=O)NCC.[Na+].[Cl-]', 'amidation')[0] == (
        'reactions:1', 'C(C)(=O)O.[Na+].[Cl-].C(C)N>>C(=O)(NCC)C.[Cl-].[Na+] |f:0.1.2|')


def test_every_answer_is_one_react_gives_back():
    target = _target('CC(=O)Nc1ccccc1')
    for out in retro(target):
        first, *others = out.reaction.reactants
        forward = {format(o.reaction) for o in react(first, others, reaction=out.name)}
        assert format(out.reaction) in forward, out


def test_the_target_is_not_touched():
    target = _target('CC(=O)Nc1ccccc1')
    before = format(target)
    list(retro(target))
    assert format(target) == before


def test_an_unknown_reaction_raises_naming_the_corpus():
    with pytest.raises(ValueError, match='unknown reaction'):
        list(retro(_target('CCO'), reaction='no_such_reaction'))


# --- inputs no row above draws -------------------------------------------------------------------

BASE = _answers('CC(=O)Nc1ccccc1', 'amidation')


def _drawn(smiles, reaction):
    """As drawn: no `canonicalize()`, which would fold the hydrogens and aromatize before `retro()` does."""
    return [(out.rule_id, format(out.reaction)) for out in retro(read_smiles(smiles), reaction=reaction)]


def test_explicit_hydrogens_change_nothing():
    assert _drawn('[H]N(C(=O)C([H])([H])[H])c1ccccc1', 'amidation') == BASE


def test_a_kekule_drawing_changes_nothing():
    assert _drawn('CC(=O)NC1=CC=CC=C1', 'amidation') == BASE


def test_map_numbers_change_nothing():
    mapped = '[CH3:1][C:2](=[O:3])[NH:4][c:5]1[cH:6][cH:7][cH:8][cH:9][cH:10]1'
    assert _drawn(mapped, 'amidation') == BASE


@pytest.mark.parametrize('one, other, reaction', [
    ('c1ccc2[nH]ncc2c1', 'c1ccc2c(c1)c[nH]n2', 'indazole_formation'),
    ('Cc1cnc(Nc2ccccc2)[nH]1', 'Cc1c[nH]c(Nc2ccccc2)n1', 'imidazole_formation')])
def test_either_annular_tautomer_is_the_target(one, other, reaction):
    """A row closing an azole leaves the ring N-H for `kekule()` to settle on one nitrogen; the target may
    be drawn with it on either."""
    answers = _drawn(one, reaction)
    assert answers and answers == _drawn(other, reaction)


def test_nothing_reachable_yields_nothing():
    assert list(retro(MoleculeContainer())) == []
    assert list(retro(_target('[Ar]'))) == []


def test_an_isotope_label_survives_wherever_it_is():
    for labelled in ('[13CH3]C(=O)Nc1ccccc1', 'C[13C](=O)Nc1ccccc1'):
        answers = list(retro(_target(labelled), reaction='amidation'))
        assert len(answers) == len(BASE)
        assert all(any(atom.isotope for molecule in out.reaction.reactants for atom in molecule.atoms())
                   for out in answers)


def test_a_timeout_raises_after_the_answers_it_found():
    """`TimeoutError` says the enumeration is partial; a budget not reached changes nothing."""
    anilide = _target('CC(=O)Nc1ccccc1')
    with pytest.raises(TimeoutError):
        list(anilide.retro(timeout=0))
    assert [format(out.reaction) for out in anilide.retro(reaction='amidation', timeout=60)] == [
        format(out.reaction) for out in anilide.retro(reaction='amidation')]


def test_disconnections_group_every_answer_by_the_bonds_it_makes():
    """Acetanilide: the amide bond, the N-aryl bond, and a C-H made at each distinct ring position and at the
    methyl; the ring's mirror pairs fold, so ortho, meta and para are one disconnection each."""
    anilide = _target('CC(=O)Nc1ccccc1')
    groups = anilide.disconnections()
    assert sum(len(group.answers) for group in groups) == len(list(anilide.retro()))
    assert [(group.bonds, group.atoms) for group in groups] == [
        (((2, 4),), ()), (((4, 5),), ()), ((), (6,)), ((), (7,)), ((), (8,)), ((), (1,))]
    assert {answer.name for answer in groups[0].answers} >= {'amidation', 'acyl_halide_amidation'}
    assert {answer.name for answer in groups[1].answers} == {'buchwald_hartwig', 'chan_lam', 'snar'}


def test_symmetric_cuts_are_one_disconnection():
    """Biphenyl's one biaryl bond is one disconnection, and its ten ring C-H are three."""
    groups = _target('c1ccc(-c2ccccc2)cc1').disconnections()
    assert len(groups) == 4 and groups[0].bonds and all(not group.bonds for group in groups[1:])


def test_a_timeout_carries_the_disconnections_found():
    with pytest.raises(TimeoutError) as caught:
        _target('CC(=O)Nc1ccccc1').disconnections(timeout=0)
    assert caught.value.args[1] == []


def test_the_container_method_is_the_function():
    target = _target('CC(=O)Nc1ccccc1')
    assert [format(o.reaction) for o in target.retro(reaction='amidation')] == [answer for _, answer in BASE]


def test_the_method_takes_no_positional_partner():
    """A partner is `react()`'s question; `retro()` has one molecule and asks what made it."""
    with pytest.raises(TypeError):
        _target('CCO').retro('amidation')


# --- final review --------------------------------------------------------------------------------

def test_a_deuterium_at_the_centre_never_gives_a_hypervalent_precursor():
    """A drawn `[2H]` stays an atom through `implicify_hydrogens()`, so a reverse step raising a bond order
    beside it would make a five-valent carbon the forward row still accepts."""
    from ...core._core import valence_report
    for drawn in ('[2H]C(C)(O)CC', '[2H]OC(C)CC', 'CC([2H])(NC)c1ccccc1'):
        for out in retro(read_smiles(drawn)):
            for molecule in out.reaction.reactants:
                molecule = molecule.copy()
                molecule.kekule()
                assert not [v for v in valence_report(molecule) if v[1] == 'violation'], (drawn, format(out.reaction))


def test_only_a_stereogenic_unit_is_free():
    """A CH2 or CH3 is a stereo candidate and never a centre; counting it free walks every automorphism."""
    from .._enumerate import _Target
    target = _Target(read_smiles('C[C@H](O)CC(CC(C)(C)C)CC(C)(C)C'))
    assert target.configured and target.free == []
