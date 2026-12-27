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
"""Every row of `functional.tsv` against its own `example` and `decoys`.

WHY THE TABLE CARRIES ITS OWN PROBES.  A group that is absent from a molecule and a group whose pattern
can never match anything are the same missing key in `mol.functional_groups()`, so a typo in a `z` or an
`x` is silent.  Two hundred rows of hand-written SMARTS is exactly the situation where silence is
expensive.
"""
import pytest
from .._tables import functional_rules, read_table
from ...core import read_smiles


GROUPS = tuple(functional_rules().values())


@pytest.mark.parametrize('group', GROUPS, ids=lambda group: group.name)
def test_every_row_matches_its_own_example(group):
    """The one gate a new row cannot pass by accident."""
    molecule = read_smiles(group.example)
    assert next(group.query.get_mapping(molecule), None), (
        f'{group.id} ({group.name}) does not match its own example {group.example!r}: {group.smarts}')


@pytest.mark.parametrize('group', [g for g in GROUPS if g.decoys], ids=lambda group: group.name)
def test_no_row_matches_its_decoys(group):
    """A decoy is the near miss this pattern has to keep rejecting -- the neighbouring group it would
    collapse into if a constraint were dropped, recorded next to the constraint that separates them."""
    for decoy in group.decoys:
        molecule = read_smiles(decoy)
        assert not next(group.query.get_mapping(molecule), None), (
            f'{group.id} ({group.name}) matches its own decoy {decoy!r}: {group.smarts}')


def test_every_row_has_an_example():
    """The column is not optional, which is what makes the gate above a ratchet rather than a sample."""
    missing = [row['name'] for row in read_table('functional.tsv') if not row['example']]
    assert not missing, f'functional.tsv rows with no example: {missing}'


@pytest.mark.parametrize('group', [g for g in GROUPS if g.site], ids=lambda group: group.name)
def test_a_site_names_an_n_or_o_its_example_carries(group):
    """A `site` is the atom a protecting group sits on, so it is an N or an O, and the group's own example
    must match with that atom present."""
    prefix, atom = group.site
    example = read_smiles(group.example)
    elements = {example.atom(mapping[atom]).atomic_symbol for mapping in group.query.get_mapping(example)}
    assert elements and elements <= {'N', 'O'}, group.id


#: Rows whose group no canonical molecule holds, by design: a lactim is always written as its lactam, and
#: `lactim_oh` names the site an O-alkyl lactim reveals on a stripped, uncanonicalized form.
NOT_CANONICAL = {'lactim_oh'}


@pytest.mark.parametrize('group', [g for g in GROUPS if g.name not in NOT_CANONICAL], ids=lambda group: group.name)
def test_every_row_matches_its_own_example_canonicalized(group):
    """`canonicalize()` rewrites tautomers, charges and ion pairs, so a row whose example it rewrites can
    never match the canonical molecule a caller hands it: the example is one `canonicalize()` keeps."""
    molecule = read_smiles(group.example)
    molecule.canonicalize()
    assert next(group.query.get_mapping(molecule), None), (
        f'{group.id} ({group.name}) does not match its own example canonicalized, {molecule}: {group.smarts}')


@pytest.mark.parametrize('drawing', ['N=C(NO)c1ccccc1', 'NC(=NO)c1ccccc1'])
def test_both_amidoxime_drawings_retain_the_substituent_in_oxadiazole_formation(drawing):
    """Benzamidoxime from reactions 1160 and 1161 has the same reacting atoms in both drawings."""
    molecule = read_smiles(drawing)
    assert molecule.functional_groups()['amidoxime'] == 1
    outcomes = molecule.react(read_smiles('CC(=O)O'), reaction='oxadiazole')
    product, = (r.reaction.products[0] for r in outcomes if r.rule_id == 'reactions:2121')
    product.kekule()     # fill the hydrogens on the newly formed ring
    product.thiele()
    assert product == read_smiles('n1c(onc1-c1ccccc1)C')
