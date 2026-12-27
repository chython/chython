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
"""Decisions for a chemist, referenced to the original molecule and its input evidence."""
from json import dumps, loads
from pickle import dumps as pickle, loads as unpickle

from pytest import mark

from chython.chemistry import Finding, RegistrationFinding, audit_stereo
from chython.chemistry._stereo_audit import _apply_fix, _Context, _HISTORY, _PASS_THROUGH
from chython.core import LogRecord, read_smiles


def register(text):
    return audit_stereo(read_smiles(text), registration=True)


def apply(molecule, fix):
    return _apply_fix(molecule, fix.action, fix.atoms, fix.args)


def test_registration_is_opt_in_and_one_decision_per_connected_component():
    mol = read_smiles('C[C@H](O)C/C=C/C.C[C@@H](F)CC.[Na+]')
    assert audit_stereo(mol).findings == ()
    report = audit_stereo(mol, registration=True)
    assert not report.clean
    assert report.findings == report.questions
    assert [f.atoms for f in report.questions] == [(2, (5, 6)), (9,)]
    for f in report.questions:
        assert isinstance(f, RegistrationFinding) and f.code == 'stereo-audit:unlabelled-sign'
        assert f.question.count('?') == 1 and all(word in f.question for word in ('absolute', 'relative', 'mixture'))
        assert [fix.args for fix in f.fixes] == [('ABS',), ('AND', 1), ('OR', 1)]
        for fix in f.fixes:
            assert fix.atoms == f.atoms and fix.action == 'set-group'
            again = audit_stereo(apply(mol, fix), registration=True)
            assert all(g.atoms != f.atoms for g in again.questions)


def test_an_abs_neighbour_or_no_relative_group_does_not_hide_an_unlabelled_sign():
    text = 'C[C@H](O)C[C@@H](N)[C@H](Cl)C'
    assert audit_stereo(read_smiles(text + ' |a:1|')).findings == ()
    [f] = register(text + ' |a:1|').questions
    assert f.atoms == (5, 7)
    assert not register(text + ' |a:1,4,6|').questions
    ordinary = audit_stereo(read_smiles(text + ' |o5:1|'))
    assert [f.atoms for f in ordinary.findings] == [(5,), (7,)]
    assert all(isinstance(f, Finding) and len(f) == 7 for f in ordinary.findings)
    assert not ordinary.questions
    [f] = register(text + ' |o5:1|').questions
    assert f.atoms == (5, 7)


def test_can_join_local_groups_and_create_a_new_one_without_reusing_an_id():
    m = read_smiles('C[C@H](O)C[C@@H](N)[C@H](Cl)C.C[C@H](F)CC |&1:1,o5:4,o3:10|')
    [f] = audit_stereo(m, registration=True).findings
    assert f.atoms == (7,)
    assert {x.args for x in f.fixes} == {('ABS',), ('AND', 2), ('OR', 1), ('AND', 1), ('OR', 5)}
    for x in f.fixes:
        edited = apply(m, x)
        assert edited.stereo_groups()[2, 3] == [11]
        if x.args == ('AND', 1):
            assert edited.stereo_groups()[3, 1] == [2, 7]
        if x.args == ('OR', 5):
            assert edited.stereo_groups()[2, 5] == [5, 7]


@mark.parametrize('label, kind', [('&', 'AND'), ('o', 'OR')])
def test_an_exhausted_namespace_offers_only_the_existing_live_group(label, kind):
    chain = 'C[C@H](O)[C@H](O)[C@@H](O)C' + 'C' * 62
    tail = ''.join(f',{label}{i}:{7 + i}' for i in range(1, 63))
    report = register(f'{chain} |{label}63:3,a:5{tail}|')
    [f] = [f for f in report.questions if f.code == 'stereo-audit:unlabelled-sign']
    assert [x.args for x in f.fixes if x.args[0] == kind] == [(kind, 63)]


def test_spiro_dependants_share_the_question_and_two_sign_choices():
    text = 'C[C@H]1CC2(C1)C[C@H](C)C2'
    assert len(audit_stereo(read_smiles(text)).findings) == 2
    [f] = register(text).findings
    assert (f.code, f.atoms, f.because) == ('stereo-audit:dead-waits-for', (2, 7), (4,))
    assert [(x.atoms, x.args) for x in f.fixes] == [((4,), (1,)), ((4,), (2,))]
    assert '4' in f.question
    [labelled] = register(text + ' |a:1,6|').questions
    assert labelled.atoms == f.atoms and labelled.group == (1, 0)


def test_spiro_centre_also_named_by_a_group_is_one_decision():
    [f] = register('C[C@H]1CC2(C1)C[C@H](C)C2 |a:3|').questions
    assert f.atoms == (2, 7) and f.because == (4,)
    assert {x.action for x in f.fixes} == {'set-sign', 'drop-label'}
    assert all(x.atoms == (4,) for x in f.fixes)


@mark.parametrize('label, signs', [('&1', 1), ('o1', 2), ('a', 2)])
def test_a_missing_sign_and_membership_have_one_question_and_both_readings(label, signs):
    mol = read_smiles(f'CC(O)CC |{label}:1|')
    before = mol.to_bytes(), tuple(mol.log)
    [f] = audit_stereo(mol, registration=True).findings
    assert f.code == 'stereo-audit:dead-unconfigured' and f.atoms == (2,)
    assert [x.action for x in f.fixes].count('set-sign') == signs
    assert [x.action for x in f.fixes].count('drop-label') == 1
    assert ('mixture' in f.question) == (label == '&1')
    assert (mol.to_bytes(), tuple(mol.log)) == before and not mol.parity_of(2)


@mark.parametrize('text, target, rule', [
    ('C[C@?H](O)CC', 2, 'smiles:stereo-unknown'),
    ('CC(O)CC |w:1.0|', 2, 'smiles:cx-wavy-bond'),
    ('CC(O)CC |w:1.9|', 2, 'smiles:cx-wavy-bad-index'),
    ('CC(O)CC |wU:1.9|', 2, 'smiles:cx-wedge-bad-index'),
    ('CC(O)CC |wU:1.0|', 2, 'smiles:cx-wedge-not-applied'),
    ('CC(O)CC |r|', 2, 'smiles:cx-relative-flag-unbacked'),
    ('CC=C=CC |w:1.0|', (2, 4), 'smiles:cx-wavy-bond'),
    ('C/C=C=CC', (2, 4), 'smiles:stereo-unused-dirs'),
    ('C/C=C=C/CC', (2, 4), 'smiles:stereo-unused-dirs'),
    ('CC=CC |ctu:1|', (2, 3), 'smiles:cx-cis-trans-unknown'),
    ('C/C=C=C=C/C |ctu:2|', (2, 5), 'smiles:cx-cis-trans-unknown'),
    ('C/C=CC', (2, 3), 'smiles:stereo-one-sided'),
    ('C(/F)(/Cl)=C/Br', (1, 4), 'smiles:stereo-same-side'),
    ('CC=[C@]=C=[C@@]=CC', (2, 6), 'smiles:stereo-allene-conflict'),
])
def test_unknown_and_its_input_evidence_are_one_question(text, target, rule):
    mol = read_smiles(text)
    [original] = [record for record in mol.log if record.rule == rule]
    mol.log.append(original)
    before = tuple(mol.log)
    [f] = audit_stereo(mol, registration=True).questions
    assert f.code == 'stereo-audit:unknown-unit' and f.atoms == (target,)
    assert f.severity == 'warning' and f.evidence == (original,)
    assert tuple(mol.log) == before


def test_unrelated_unused_directions_are_not_assigned_to_a_single_allene():
    report = register('C/C=C=CC.C/C')
    [source] = [f for f in report.questions if f.code == 'smiles:stereo-unused-dirs']
    assert source.atoms == (1, 2, 6, 7) and len(source.evidence) == 1
    [missing] = [f for f in report.questions if f.code == 'stereo-audit:unknown-unit']
    assert missing.atoms == ((2, 4),) and not missing.evidence


def test_evidence_survives_remapping_and_keeps_the_original_text():
    m = read_smiles('C/C=CC')
    m.remap({2: 70, 3: 19})
    [f] = audit_stereo(m, registration=True).findings
    assert f.atoms == ((19, 70),) and f.evidence[0].atoms == (70, 19)
    assert '19-70' in f.question and '2 and 3' in f.evidence[0].message


def test_collection_and_wedge_evidence_have_one_decision_at_the_strongest_severity():
    m = read_smiles('CC(O)CC |&4:1|')
    m.log.extend([LogRecord('v3000:collection-member-unconfigured', (2,), 'source', 'info', 'read'),
                  LogRecord('wedge:either-bond', (2, 3), 'unknown', 'lost', 'read'),
                  LogRecord('wedge:drawing-field-disagree', (2,), 'ambiguous', 'refused', 'read')])
    [f] = audit_stereo(m, registration=True).findings
    assert f.severity == 'error' and f.evidence == tuple(m.log) and f.group == (3, 4)
    assert f.code == 'stereo-audit:dead-unconfigured'


def test_unrelated_problems_on_the_same_atom_are_preserved():
    m = read_smiles('C[C@H](O)CC {A1=R;o1:1;a:1}')
    m.log.extend(list(m.log))
    report = audit_stereo(m, registration=True)
    assert {f.code for f in report.questions} == {'stereo-audit:cip-disagreement', 'smiles:stereo-group-duplicate'}
    assert all(f.atoms == (2,) for f in report.questions)
    assert sum(len(f.evidence) for f in report.questions) == 1


def test_malformed_fields_on_a_signed_site_ask_once_about_the_source_and_once_about_the_group():
    m = read_smiles('C[C@H](O)CC |w:1.9,wU:1.9|')
    assert [f.code for f in audit_stereo(m).findings] == ['smiles:cx-wavy-bad-index', 'smiles:cx-wedge-bad-index']
    source, grouping = audit_stereo(m, registration=True).questions
    assert source.atoms == grouping.atoms == (2,)
    assert source.evidence == tuple(m.log) and source.severity == 'warning'
    assert grouping.code == 'stereo-audit:unlabelled-sign' and not grouping.evidence


def test_out_of_range_marks_stay_with_the_source_and_are_split_by_the_decision():
    m = read_smiles('CC(O)CC |w:8.7,wD:9.7,ctu:9,&1:9,10,11|')
    report = audit_stereo(m, registration=True)
    source, groups, missing = report.questions
    assert not source.atoms and source.evidence == tuple(m.log[:3])
    assert not groups.atoms and groups.evidence == tuple(m.log[3:]) and 'group' in groups.question
    assert missing.atoms == (2,) and not missing.evidence
    assert len(audit_stereo(m).findings) == 7

    m = read_smiles('CC {A8=R;A7=S;A6=r}')
    [cip] = audit_stereo(m, registration=True).questions
    assert not cip.atoms and cip.evidence == tuple(m.log) and 'CIP' in cip.question


@mark.parametrize('coords', ['', '(0,0,;1,0,;1,1,;2,0,;3,0,;4,0,;5,0,;5,1,;6,0,;7,0,),'])
def test_each_unread_wedge_explains_only_its_own_missing_configuration(coords):
    report = register(f'CC(O)CC.CC(F)CC |{coords}wU:1.0,6.4,w:1.0|')
    a, b = report.questions
    assert a.atoms == (2,) and b.atoms == (7,)
    assert a.code == b.code == 'stereo-audit:unknown-unit'
    assert [r.rule for r in a.evidence] == ['smiles:cx-wavy-bond', 'smiles:cx-wedge-not-applied']
    assert [r.rule for r in b.evidence] == ['smiles:cx-wedge-not-applied']
    assert all(r.atoms == q.atoms for q in (a, b) for r in q.evidence)


def test_ambiguous_relative_flag_and_unlabelled_configuration_are_not_asked_twice():
    [f] = register('C[C@H](O)CC |r|').findings
    assert f.code == 'stereo-audit:unlabelled-sign'
    assert [r.rule for r in f.evidence] == ['smiles:cx-relative-flag-unbacked']


def test_the_global_relative_flag_follows_only_the_components_still_needing_a_group():
    m = read_smiles('C[C@H](O)CC.C[C@H](F)CC |r|')
    [flag] = m.log
    for remaining in ([(2,), (7,)], [(7,)], []):
        questions = audit_stereo(m, registration=True).questions
        assert [f.atoms for f in questions] == remaining
        assert all(f.evidence == (flag,) for f in questions)
        if questions:
            m = apply(m, next(x for x in questions[0].fixes if x.args[0] == 'OR'))
    assert m.stereo_groups() == {(2, 1): [2], (2, 2): [7]}
    assert [f.code for f in audit_stereo(m).findings if not f.atoms] == [flag.rule]


@mark.parametrize('text', ['C[C@?H](O)CC', 'CC=CC |ctu:1|', 'C/C=CC'])
def test_an_answered_configuration_does_not_reopen_from_the_original_log(text):
    m = read_smiles(text)
    [first] = audit_stereo(m, registration=True).questions
    signed = apply(m, first.fixes[0])
    [group] = audit_stereo(signed, registration=True).questions
    assert group.code == 'stereo-audit:unlabelled-sign' and group.evidence == first.evidence
    labelled = apply(signed, next(x for x in group.fixes if x.args == ('ABS',)))
    assert not audit_stereo(labelled, registration=True).questions
    assert labelled.log == m.log


@mark.parametrize('text, target', [('CC(O)CC |w:1.1,&4:1|', 2), ('CC=CC |ctu:1,&4:1|', (2, 3))])
def test_validated_unsigned_mixture_and_its_original_mark_have_one_confirmation(text, target):
    m = read_smiles(text)
    assert m.validate_stereo() == []
    [f] = audit_stereo(m, registration=True).questions
    assert f.atoms == (target,) and f.group == (3, 4) and 'mixture' in f.question
    assert f.evidence == tuple(m.log) and f.evidence[-1].rule == 'stereo:racemate-unsigned'
    assert len(f.evidence) == 2 and not f.fixes
    m.set_stereo_group(target, 1)
    assert not audit_stereo(m, registration=True).questions


def test_a_confirmed_mixture_closes_source_uncertainty_but_not_an_independent_conflict():
    m = read_smiles('CC(O)CC |w:1.1,&4:1|')
    [f] = audit_stereo(m, registration=True).questions
    signed = apply(m, next(x for x in f.fixes if x.action == 'set-sign'))
    report = audit_stereo(signed, registration=True)
    assert report.clean and not report.questions
    [mixture] = report.findings
    assert mixture.code == 'stereo-audit:and-single-member-racemate' and not mixture.evidence
    signed.log.append(LogRecord('wedge:drawing-field-disagree', (2,), 'source', 'refused', 'read'))
    [conflict] = audit_stereo(signed, registration=True).questions
    assert conflict.code == 'wedge:drawing-field-disagree' and conflict.severity == 'error'
    assert conflict.evidence == (signed.log[-1],)


def test_canonicalization_evidence_about_a_removed_label_follows_its_site():
    m = read_smiles('CC(O)CC |o1:1|')
    assert m.canonicalize()
    [unsigned] = audit_stereo(m, registration=True).findings
    assert unsigned.code == 'stereo-audit:unknown-unit' and unsigned.evidence == tuple(m.log)
    m = read_smiles('C[C@H](C)CC |a:1|')
    assert m.canonicalize()
    [cleared] = audit_stereo(m, registration=True).findings
    assert cleared.code == 'stereo:sign-cleared' and cleared.atoms == (2,)
    assert [r.rule for r in cleared.evidence] == ['stereo:sign-cleared', 'stereo-groups:dead']


def test_validation_keeps_the_target_of_a_cleared_sign():
    m = read_smiles('C[C@H](C)CC')
    assert m.validate_stereo() == [2]
    assert not m.validate_stereo()
    m.remap({2: 92})
    [f] = audit_stereo(m, registration=True).questions
    assert f.code == 'stereo:sign-cleared' and f.atoms == (92,)
    assert f.evidence == tuple(m.log) and '92' in f.question and not f.fixes
    assert m.log.repaired() == [f.evidence[0]] and not m.log.lost()
    assert not audit_stereo(m).findings


def test_cip_disagreement_remains_visible_after_explicit_reassignment():
    m = read_smiles('C[C@H](O)CC {A1=R}')
    assert m.assign_cip() and m.atom_cip_of(2) == 'S'
    [f] = audit_stereo(m, registration=True).questions
    assert f.code == 'cip:disagreed' and f.atoms == (2,) and 'CIP' in f.question
    assert f.evidence == (m.log[0],) and 'stated R, computed S' in f.message
    m.set_atom_cip(2, 'R')
    [f] = audit_stereo(m, registration=True).questions
    assert f.code == 'stereo-audit:cip-disagreement' and f.evidence == (m.log[0],)


def test_unresolved_ranking_and_the_resulting_dropped_claim_need_one_answer():
    m = read_smiles('C[C@H]1CCC(C)CC1 {A1=R}')
    assert not m.assign_cip()
    [f] = [f for f in audit_stereo(m, registration=True).questions if 'cip' in f.code]
    assert f.severity == 'error' and f.atoms == (2,)
    assert [r.rule for r in f.evidence] == ['cip:undecided', 'cip:dropped']


@mark.parametrize('text, target, code', [
    ('CC(O)CC {A1=1}', 2, 'unknown-unit'),
    ('CC=CC {B1,2=EE}', (2, 3), 'unknown-unit'),
    ('CC(O)CC {A1=X}', 2, 'unknown-unit'),
    ('C[C@H](O)CC {A1=R;A1=1;a:1}', 2, 'cip-disagreement'),
])
def test_invalid_descriptor_evidence_follows_the_site_in_question(text, target, code):
    m = read_smiles(text)
    [f] = audit_stereo(m, registration=True).questions
    assert f.code == f'stereo-audit:{code}' and f.atoms == (target,)
    assert f.severity == 'warning' and f.evidence == tuple(m.log)


def test_two_invalid_bond_descriptors_sharing_an_atom_have_separate_targets():
    report = register('CCC {B1,0=t;B1,2=k}')
    assert [f.atoms for f in report.questions] == [((1, 2),), ((2, 3),)]
    assert all('CIP' in f.question and len(f.evidence) == 1 for f in report.questions)


def test_standardization_of_a_mobile_amidine_retains_the_original_ez_event_once():
    m = read_smiles('C/C(NC)=N/C')
    m.standardize_isomers()
    [record] = m.log
    report = audit_stereo(m, registration=True)
    [event] = [x for x in report.findings if x.code == 'isomers:amidine-ez']
    assert event.atoms == record.atoms == (2, 5) and event.evidence == (record,)
    assert event.question is None and event.severity == 'info'
    assert all(x.code != record.rule for x in audit_stereo(m).findings)


def test_cleared_enrichment_conflicts_explain_the_missing_configurations_including_axes():
    m = read_smiles('C[C@H](N)C(=O)O.C/C=C/CO')
    source = read_smiles(r'C[C@@H](N)C(=O)O.C/C=C\CO')
    assert m.enrich_from(source, stereo='clear')
    [record] = m.log
    assert record.rule == 'enrich:parity-cleared' and record.atoms == (2, 8)
    questions = audit_stereo(m, registration=True).questions
    assert [f.atoms for f in questions] == [(2,), ((8, 9),)]
    assert all(f.code == 'stereo-audit:unknown-unit' and f.evidence == (record,) for f in questions)
    assert all(f.severity == 'warning' for f in questions)


@mark.parametrize('drawing, target', [('C[C@H](O)CC', 2), ('C/C=C/CO', (2, 3))])
def test_enrichment_asks_about_different_grouping_once_and_ignores_local_numbers(drawing, target):
    m = read_smiles(drawing + ' |&1:1|')
    assert not m.enrich_from(read_smiles(drawing + ' |&5:1|'))
    assert not audit_stereo(m, registration=True).questions
    assert not m.enrich_from(read_smiles(drawing + ' |o4:1|'))
    [f] = audit_stereo(m, registration=True).questions
    assert f.code == 'enrich:group-not-taken' and f.atoms == (target,)
    assert f.evidence == tuple(m.log) and 'OR' in f.message and 'group' in f.question
    assert m.stereo_groups() == {(3, 1): [target]}


def test_partial_group_overlap_informs_the_component_question():
    drawing = 'C[C@H](O)C[C@@H](N)C'
    m = read_smiles(drawing + ' |&1:1|')
    assert not m.enrich_from(read_smiles(drawing + ' |o1:1,4|'))
    [f] = audit_stereo(m, registration=True).questions
    assert f.code == 'stereo-audit:unlabelled-sign' and f.atoms == (5,)
    assert f.evidence == tuple(m.log) and f.evidence[0].atoms == (2, 5)


def test_previously_logged_impossible_signs_follow_the_coupled_set_until_correction():
    m = read_smiles('C[C@@]12CC[C@H](C1(C)C)CC2=O')
    str(m)
    [record] = m.log
    [bad] = audit_stereo(m, registration=True).questions
    assert bad.code == 'stereo-audit:bridgehead-unrealisable' and bad.evidence == (record,)
    [next_step] = audit_stereo(apply(m, bad.fixes[0]), registration=True).questions
    assert next_step.code == 'stereo-audit:unlabelled-sign' and not next_step.evidence
    assert m.validate_stereo() == [2, 5]
    [unknown] = audit_stereo(m, registration=True).questions
    assert unknown.code == 'stereo-audit:unknown-unit' and '2, 5' in unknown.question
    assert unknown.evidence == tuple(m.log) and unknown.severity == 'warning'


@mark.parametrize('tail, group', [('a:1,4', (1, 0)), ('&1:1,&2:4', ((3, 1), (3, 2)))])
def test_one_coupled_decision_withdraws_all_the_labels_it_names(tail, group):
    m = read_smiles(f'CC12CCC(C1(C)C)CC2=O |{tail}|')  # camphor
    [f] = audit_stereo(m, registration=True).questions
    assert f.group == group and '2, 5' in f.question
    assert ('mixture' in f.question) == tail.startswith('&')
    [drop] = [x for x in f.fixes if x.action == 'drop-label']
    assert drop.atoms == (2, 5) and drop.preserves_meaning
    assert not apply(m, drop).stereo_groups()


def test_the_sign_proposal_supports_a_label_on_the_second_coupled_bridgehead():
    [f] = register('CC12CCC(C1(C)C)CC2=O |a:4|').questions
    assert f.atoms == (5,) and f.because == (2,) and f.group == (1, 0)
    assert all(x.atoms == (5,) for x in f.fixes)


def test_joint_unsigned_ring_sites_request_the_relative_configuration():
    [f] = register('CC1CCC(C)CC1 |a:1,4|').questions
    assert f.atoms == (2, 5) and 'relative configuration' in f.question
    [fix] = f.fixes
    assert fix.action == 'drop-label' and fix.atoms == (2, 5)


@mark.parametrize('label, kind, code', [('&', 3, 'and'), ('o', 2, 'or')])
def test_merging_includes_the_stored_members_in_other_fragments(label, kind, code):
    mol = read_smiles(f'C[C@H](O)C[C@@H](N)C.C[C@H](O)CC |{label}1:1,{label}2:4,8|')
    for registration in (False, True):
        [f] = audit_stereo(mol, registration=registration).findings
        assert f.code == f'stereo-audit:{code}-split' and f.group == ((kind, 1), (kind, 2))
        [fix] = f.fixes
        assert fix.action == 'merge-groups' and fix.atoms == (2, 5, 9)
        assert not fix.preserves_meaning
        assert apply(mol, fix).stereo_groups() == {(kind, 1): [2, 5, 9]}
    assert mol.stereo_groups() == {(kind, 1): [2], (kind, 2): [5, 9]}


def test_same_pair_of_groups_on_two_fragments_is_one_split():
    [f] = register('C[C@H](O)C[C@@H](N)C.C[C@H](F)C[C@@H](Cl)C |&2:1,8,&5:4,11|').questions
    assert f.code == 'stereo-audit:and-split' and f.atoms == (2, 5, 9, 12)


def test_or_groups_are_checked_for_absorption_before_reporting_a_split():
    report = register('C[C@H]1CC[C@@H](C)CC1 |o1:1,o2:4|')
    [f] = report.findings
    assert f.code == 'stereo-audit:or-absorbed' and f.atoms == (2,) and f.because == (5,)
    assert f.fixes[0].preserves_meaning and report.clean and not report.questions
    assert not register('C[C@H](O)CC.C[C@H](O)CC |o1:1,o2:6|').questions


@mark.parametrize('text, n', [('C[C@H](C)CC', 2), ('C[C@H](O)[C@H](O)[C@@H](O)C', 4)])
def test_invalid_stored_sign_is_reported_once_even_without_a_group(text, n):
    mol = read_smiles(text)
    assert mol.copy().validate_stereo() == [n]
    [f] = [f for f in audit_stereo(mol, registration=True).questions if n in f.atoms]
    assert f.code == 'stereo-audit:sign-not-stereogenic' and f.atoms == (n,)
    assert f.fixes[0].action == 'clear-sign' and f.fixes[0].preserves_meaning
    mol.set_stereo_group(n, 1)
    [g] = [f for f in audit_stereo(mol, registration=True).questions if n in f.atoms]
    assert g.code == 'stereo-audit:dead-not-stereogenic' and g.fixes[0].action == 'clear-stereo'
    fixed = apply(mol, g.fixes[0])
    assert not fixed.parity_of(n) and not fixed.stereo_groups()
    assert not [f for f in audit_stereo(fixed, registration=True).questions if n in f.atoms]


def test_impossible_and_implied_bridgeheads_do_not_get_extra_questions():
    [bad] = register('C[C@@]12CC[C@H](C1(C)C)CC2=O').questions
    assert bad.code == 'stereo-audit:bridgehead-unrealisable'
    assert not register('C1C[C@@H]2CC[C@H]1C2').questions
    for drawing, sites in [('C[C@@]12CCC(C1(C)C)CC2=O', (2,)), ('C[C@@]12CC[C@@H](C1(C)C)CC2=O', (2, 5))]:
        mol = read_smiles(drawing)
        [f] = audit_stereo(mol, registration=True).questions
        assert f.atoms == sites
        for fix in f.fixes:
            assert fix.atoms == (2, 5)
            assert not audit_stereo(apply(mol, fix), registration=True).questions


@mark.parametrize('text, claim, computed', [
    ('C[C@H](O)CC', 'R', 'S'),
    ('C[C@H](O)CC', 's', 'S'),
    ('C[C@H](O)[C@H](O)[C@H](O)C', 'S', 's'),
    ('C[C@H](O)[C@@H](O)[C@H](O)C', 's', 'r'),
])
def test_cip_is_checked_case_sensitively_on_a_copy(text, claim, computed):
    n = 2 if len(text) < 15 else 4
    m = read_smiles(text + f' {{A{n - 1}={claim}}}')
    before = m.to_bytes(), tuple(m.log)
    report = audit_stereo(m, registration=True)
    [f] = [f for f in report.questions if f.code == 'stereo-audit:cip-disagreement']
    assert f.atoms == (n,) and not f.fixes
    assert f'descriptor {claim}' in f.message and f'computed {computed}' in f.message
    assert (m.to_bytes(), tuple(m.log)) == before and m.atom_cips()[n] == claim
    m.set_atom_cip(n, computed)
    assert not [f for f in audit_stereo(m, registration=True).questions if 'cip' in f.code]


def test_a_descriptor_cannot_supply_an_unknown_sign_or_verify_an_unsupported_axis():
    [f] = register('CC(O)CC {A1=R}').questions
    assert f.code == 'stereo-audit:cip-unconfigured' and len(f.fixes) == 2
    assert all(not fix.preserves_meaning for fix in f.fixes)
    [g] = register('C/C=C/C {B1,2=e;a:1}').questions
    assert g.atoms == ((2, 3),) and g.code == 'stereo-audit:cip-unverified'
    assert not g.fixes


def test_log_selection_uses_rule_ids_and_retains_scoped_history():
    mol = read_smiles('CCN |atomProp:0.chythonStereo.abcdef|')
    mol.log.extend([LogRecord('rdkit:note', (), 'stereo', 'lost', 'interop'),
                    LogRecord('rdkit:chiral-tag-unsupported', (3,), 'source', 'lost', 'interop'),
                    LogRecord('v2000:enhanced-stereo-not-written', (), 'writer', 'lost', 'write')])
    assert [f.code for f in audit_stereo(mol).findings] == ['smiles:stored-stereo-invalid']
    report = audit_stereo(mol, registration=True)
    assert [f.code for f in report.questions] == ['smiles:stored-stereo-invalid', 'rdkit:chiral-tag-unsupported']
    assert not _HISTORY & _PASS_THROUGH


def test_approximate_identity_and_truncated_perception_never_certify_a_fix():
    from chython.core.test.test_stereo_perception import _methylated_macrocycle_explicit_h

    large = read_smiles('C' + '[C@H](O)' * 16 + 'C |&63:1,3|')
    truncated = _methylated_macrocycle_explicit_h(6)
    for m, limit in ((large, 'identity-approximate'), (truncated, 'truncated')):
        report = audit_stereo(m, registration=True)
        assert [f.code for f in report.findings if not f.atoms] == [f'stereo-audit:{limit}']
        assert all(not x.preserves_meaning for f in report.findings for x in f.fixes)
        assert not _Context(m).fix('drop-label', (1,)).preserves_meaning  # even an unchanged result


def test_serialization_names_fixes_and_preserves_evidence_after_source_edits():
    m = read_smiles('C[C@?H](O)CC.C[C@H](F)CC')
    report = audit_stereo(m, registration=True)
    original = audit_stereo(m.copy(), registration=True).as_dict()
    m.remap({2: 20, 7: 70})
    del m.log[:]
    assert report.as_dict() == original
    data = loads(dumps(report.as_dict()))
    assert not data['clean'] and len(data['findings']) == 2
    assert data['findings'][0]['evidence'][0]['rule'] == 'smiles:stereo-unknown'
    assert data['findings'][0]['fixes'][0]['action'] == 'set-sign'
    assert data['findings'][1]['fixes'][0]['atoms'] == [7]
    assert unpickle(pickle(report)) == report


def test_serializing_questions_can_leave_fix_previews_deferred():
    report = register('C[C@H](O)CC |r|')
    [f] = report.questions
    data = loads(dumps(report.as_dict(include_fixes=False)))
    [row] = data['findings']
    assert row['question'] == f.question and row['evidence'][0]['rule'] == 'smiles:cx-relative-flag-unbacked'
    assert 'fixes' not in row and f.fixes._fixes is None
    assert len(report.as_dict()['findings'][0]['fixes']) == 3
