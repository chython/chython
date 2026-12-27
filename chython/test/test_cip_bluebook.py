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
"""Tetrahedral CIP labels from the public validation set of Hanson et al. (2018).

The SDF's CIP_LABELS property supplies the reference, independently of the wedges
from which the reader derives parity. Compare the descriptor at each atom, including
case, in the original drawing, its reflection, the aromatic graph and several SMILES orders.
"""
from collections import Counter
from random import Random

from chython.chemistry import audit_stereo
from chython.core import SU_CIS_TRANS, read_smiles, write_smiles
from chython.formats import SDFRead
from .test_stereo_bluebook import SDF


REFLECT = {'R': 'S', 'S': 'R', 'r': 'r', 's': 's'}


def _tetrahedral_claims(meta):
    return {int(s[:-1]): s[-1] for s in meta.get('CIP_LABELS', '').split() if s[-1] in REFLECT}


def _mirror(mol):
    signs = {u['anchor']: 3 - u['parity'] for u in mol.stereo_units()
             if u['kind'] != SU_CIS_TRANS and u['parity']}
    mirror = mol.copy()
    with mirror.edit() as edit:
        for n, sign in signs.items():
            edit.set_parity(n, sign)
    return mirror


def test_tetrahedral_descriptors_from_the_published_wedges(monkeypatch):
    monkeypatch.setattr('random.shuffle', Random(1729).shuffle)
    counts = Counter()
    cases = set()
    with SDFRead(str(SDF)) as records:
        for mol in records:
            key = records.meta['STRUCTURE_ID']
            cases.add(key)
            expected = _tetrahedral_claims(records.meta)
            assert mol.atom_cips() == {}, key
            if key == 'VS069':
                # The reader ignores both fixed bridgehead wedges of norbornene.
                assert expected == {6: 'S', 7: 'R'}
                assert not mol.parity_of(6) and not mol.parity_of(7)
                assert not mol.assign_cip() and not mol.atom_cips()
                continue
            if key == 'VS170':
                # Neither atom of the S#I bond has a known hydrogen count.
                assert expected == {1: 'S'}
                assert mol.implicit_h_of(4) is None and mol.implicit_h_of(5) is None
                assert not mol.assign_cip() and not mol.atom_cips()
                assert [r.rule for r in mol.log.by_stage('cip')] == ['cip:undecided', 'cip:assigned']
                continue
            mirror = _mirror(mol)
            aromatic = mol.copy()
            aromatic.thiele()
            for spec in ('', 'r', 'r', 'r'):
                text, order = write_smiles(mol, spec, return_order=True)
                reordered = read_smiles(text)
                assert reordered.assign_cip() is bool(expected), (key, text)
                got = {order[i - 1]: code for i, code in reordered.atom_cips().items()}
                assert got == expected, (key, text)
            assert mol.assign_cip() is bool(expected) and mol.atom_cips() == expected, key
            counts.update(mol.atom_cips().values())
            assert aromatic.assign_cip() is bool(expected) and aromatic.atom_cips() == expected, key
            assert mirror.assign_cip() is bool(expected), key
            assert mirror.atom_cips() == {n: REFLECT[code] for n, code in expected.items()}, key
    assert len(cases) == 300
    assert counts == {'R': 399, 'S': 390, 'r': 96, 's': 92}


def test_registration_checks_each_published_claim_and_groups_the_drawn_sites():
    """Present the reference letters as input claims, keeping the original wedges and reader evidence."""
    total, unresolved = 0, []
    with SDFRead(str(SDF)) as records:
        for mol in records:
            key = records.meta['STRUCTURE_ID']
            claims = _tetrahedral_claims(records.meta)
            total += len(claims)
            if claims:
                with mol.edit() as edit:
                    for atom, letter in claims.items():
                        edit.set_atom_cip(atom, letter)
            before = mol.to_bytes(), tuple(mol.log)
            questions = audit_stereo(mol, registration=True).questions
            assert (mol.to_bytes(), tuple(mol.log)) == before, key
            assert len({(f.atoms, f.question) for f in questions}) == len(questions), key
            unresolved.extend((key, f.code, f.atoms) for f in questions if f.code.startswith('stereo-audit:cip-'))
            grouped = [f.atoms for f in questions if f.code == 'stereo-audit:unlabelled-sign']
            if key == 'VS226':
                assert grouped == [tuple(range(25, 35))]
            seen = set()
            component = {n: i for i, atoms in enumerate(mol.connected_components) for n in atoms}
            for sites in grouped:
                parts = {component[x[0] if isinstance(x, tuple) else x] for x in sites}
                assert len(parts) == 1 and not parts & seen, key
                seen.update(parts)
    assert total == 980
    assert unresolved == [('VS069', 'stereo-audit:cip-unconfigured', (6,)),
                          ('VS069', 'stereo-audit:cip-unconfigured', (7,)),
                          ('VS170', 'stereo-audit:cip-unverified', (1,))]
