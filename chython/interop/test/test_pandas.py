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
"""
`patch_pandas`.

The patch is global -- it rebinds a name inside pandas -- so the `restored` fixture is not optional:
every test here must put the original back and reset the idempotence flag.
"""
from pytest import fixture, importorskip


importorskip('pandas', reason='patch_pandas patches pandas, which is an optional dependency')


@fixture
def restored():
    """Undo the patch, whatever it did, and let the next test start from an unpatched pandas."""
    from pandas.io.formats import printing

    from .. import _pandas

    original, was = getattr(printing, 'is_sequence', None), _pandas._patched
    _pandas._patched = False
    try:
        yield printing
    finally:
        if original is not None:
            printing.is_sequence = original
        _pandas._patched = was


def test_a_real_sequence_is_still_a_sequence(restored):
    from .. import patch_pandas

    values = ([1, 2, 3], (1, 2), 'CCO')
    before = [restored.pprint_thing(value) for value in values]
    patch_pandas()
    assert [restored.pprint_thing(value) for value in values] == before


def test_patching_twice_does_not_wrap_the_wrapper(restored):
    """It is documented as a notebook's first line, and a notebook's first cell gets re-run."""
    from .. import patch_pandas

    patch_pandas()
    once = getattr(restored, 'is_sequence', None)
    patch_pandas()
    assert getattr(restored, 'is_sequence', None) is once


def test_a_dataframe_of_molecules_renders_the_molecules(restored):
    """The end the patch exists for, asserted end to end rather than through the predicate alone."""
    from pandas import DataFrame

    from ...core import read_smiles
    from .. import patch_pandas

    mol = read_smiles('CCO')
    frame = DataFrame({'mol': [mol]})
    if hasattr(restored, 'is_sequence'):
        assert '(1, 2, 3)' in frame.to_string()
    patch_pandas()
    assert str(mol) in frame.to_string()
