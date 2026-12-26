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
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public License
#  along with this program; if not, see <https://www.gnu.org/licenses/>.
#
"""Ring polyols from cyclopropanetriol to inositol, classified by their OH faces."""
from itertools import product
from random import Random

import pytest

from chython.core import read_smiles


def _invert(faces):
    return tuple(1 - face for face in faces)


def _isomer_key(faces):
    return min(ring[i:] + ring[:i] for ring in (faces, _invert(faces[::-1])) for i in range(len(ring)))


def _ring_smiles(faces):
    # The ring digits reverse the neighbour order at the first and last carbons.
    carbons = []
    for i, face in enumerate(faces):
        if face is None:
            carbons.append('C')
        else:
            sign = '@@' if face ^ (i in (0, len(faces) - 1)) else '@'
            carbons.append(f'[C{sign}H]')
    return f'O{carbons[0]}1' + ''.join(f'{c}(O)' for c in carbons[1:-1]) + f'{carbons[-1]}1O'


@pytest.mark.parametrize(('size', 'class_count'), [(3, 2), (4, 4), (5, 4), (6, 9)])
def test_ring_polyol_stereo_symmetry(size, class_count):
    by_key, by_smiles, by_bytes = {}, {}, {}
    for faces in product((0, 1), repeat=size):
        key = _isomer_key(faces)
        drawing = _ring_smiles(faces)
        molecule = read_smiles(drawing)
        molecule.canonicalize_stereo_groups()
        text, data = str(molecule), molecule.canonical_bytes
        context = f'{drawing} with OH faces {faces} and isomer key {key}'
        assert by_key.setdefault(key, (text, data)) == (text, data), f'Equivalent drawings disagree for {context}'
        assert by_smiles.setdefault(text, key) == key, f'Canonical SMILES merges distinct isomers for {context}'
        assert by_bytes.setdefault(data, key) == key, f'Canonical bytes merge distinct isomers for {context}'

        restored = read_smiles(text)
        assert str(restored) == text, f'SMILES roundtrip changed the canonical text for {context}'
        assert restored.canonical_bytes == data, f'SMILES roundtrip changed the canonical bytes for {context}'
        assert molecule.canonicalize_stereo_groups() is False, f'Second stereo rewrite reported changes for {context}'
        assert (str(molecule), molecule.canonical_bytes) == (text, data), f'Second stereo rewrite changed {context}'

    assert len(by_key) == class_count, f'Unexpected isomer count for ring size {size}'
    mirror_pairs = {(key, mirror) for key in by_key if key < (mirror := _isomer_key(_invert(key)))}
    expected_pairs = {((0, 0, 1, 0, 1, 1), (0, 0, 1, 1, 0, 1))} if size == 6 else set()
    assert mirror_pairs == expected_pairs, f'Unexpected enantiomer pairs for ring size {size}'


@pytest.mark.parametrize('size, count', [(3, 3), (4, 11)])
def test_open_ring_polyols_by_their_possible_isomers(size, count):
    """An adjacent trans pair on cyclobutanetetrol admits the same three isomers in either orientation."""
    by_set, by_string = {}, {}
    for faces in product((None, 0, 1), repeat=size):
        choices = [(0, 1) if face is None else (face,) for face in faces]
        possible = frozenset(_isomer_key(complete) for complete in product(*choices))
        drawing = _ring_smiles(faces)
        m = read_smiles(drawing)
        via_text = read_smiles(str(m))
        m.canonicalize_stereo_groups()
        via_text.canonicalize()
        assert via_text == m and not m.identity_approximate, drawing
        assert by_set.setdefault(possible, str(m)) == str(m), drawing
        assert by_string.setdefault(str(m), possible) == possible, drawing
        assert not m.canonicalize_stereo_groups(), drawing
    assert len(by_set) == len(by_string) == count


def _group_meaning(faces, group):
    """Fill each open site once per possibility. It stays fixed when the group inverts.

    An AND pair is one mixture. An OR pair gives two alternatives and records which one was drawn.
    """
    choices = [(0, 1) if face is None else (face,) for face in faces]
    drawn, other = set(), set()
    for complete in product(*choices):
        opposite = tuple(value if face is None else 1 - value for face, value in zip(faces, complete))
        first = frozenset([_isomer_key(complete)])
        second = frozenset([_isomer_key(opposite)])
        drawn.add(first | second if group == '&63' else first)
        if group == 'o63':
            other.add(second)
    return frozenset(drawn), frozenset(drawn | other)


@pytest.mark.parametrize('size, count', [(3, 5), (4, 18), (5, 27)])
def test_one_group_on_every_drawn_face_with_the_remaining_sites_open(size, count):
    """Compare all drawings to the sets of pure isomers or mixtures determined by ring symmetry."""
    slots = (1, *range(2, 2 * size, 2))
    by_meaning, by_string = {}, {}
    for faces in product((None, 0, 1), repeat=size):
        body = _ring_smiles(faces)
        members = ','.join(str(i) for i, face in zip(slots, faces) if face is not None)
        for group in ('a', 'o63', '&63'):
            drawing = f'{body} |{group}:{members}|' if members else body
            meaning = _group_meaning(faces, group)
            m = read_smiles(drawing)
            assert not m.identity_approximate and not m.stereo_truncated, drawing
            m.canonicalize_stereo_groups()
            text = str(m)
            assert by_meaning.setdefault(meaning, text) == text, drawing
            assert by_string.setdefault(text, meaning) == meaning, drawing
    assert len(by_meaning) == len(by_string) == count
    for text in by_string:
        back = read_smiles(text)
        assert not back.canonicalize_stereo_groups() and str(back) == text, text


def test_enhanced_inositols_by_their_possible_isomers():
    """Every fully signed inositol and a reproducible sample with some OH faces unspecified."""
    full = list(product((0, 1), repeat=6))
    partial = [x for x in product((None, 0, 1), repeat=6) if None in x]
    slots = (1, 2, 4, 6, 8, 10)
    by_bytes, by_meaning = {}, {}
    for faces in full + Random(23).sample(partial, 50):
        body = _ring_smiles(faces)
        members = ','.join(str(i) for i, face in zip(slots, faces) if face is not None)
        for group in ('a', '&63', 'o63'):
            meaning = _group_meaning(faces, group)
            text = f'{body} |{group}:{members}|' if members else body
            m = read_smiles(text)
            assert not m.identity_approximate and not m.stereo_truncated, text
            m.canonicalize_stereo_groups()
            assert by_meaning.setdefault(meaning, str(m)) == str(m), text
            assert by_bytes.setdefault(m.canonical_bytes, meaning) == meaning, text
            assert read_smiles(str(m)) == m and not m.canonicalize_stereo_groups(), text
    assert len(by_bytes) == len(by_meaning) == 79
