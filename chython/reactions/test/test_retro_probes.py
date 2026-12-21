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
"""Every row of `reactions.tsv` run backwards from its own `probe` product.

The mirror of `test_probes.py`: a row whose reverse query cannot match the product it makes, or whose
spellings rebuild something the forward row rejects, is a row `retro()` can never answer with.
"""
from collections import Counter
from .._enumerate import retro
from .._tables import reaction_rules
from ...core import read_smiles


RULES = tuple(rule for family in reaction_rules().values() for rule in family)


def _prepared(smiles):
    molecule = read_smiles(smiles)
    molecule.kekule()
    molecule.thiele()
    return molecule


def test_every_row_reverses_its_probe_and_counts_exact_reactants():
    """Every rule yields a result. The exact-match count allows for counterions and alternative reagents."""
    missing = []
    exact = 0
    for rule in RULES:
        reactants, _, product = rule.probe.partition('>>')
        hits = [out for out in retro(_prepared(product), reaction=rule.name) if out.rule_id == rule.id]
        if not hits:
            missing.append(f'{rule.id} ({rule.name}): {product!r}')
            continue
        want = Counter(m.canonical_bytes for m in _prepared(reactants).split())
        if any(Counter(p.canonical_bytes for m in out.reaction.reactants for p in m.split()) == want for out in hits):
            exact += 1
    assert not missing, ('Rules with no result for their probe product:\n' + '\n'.join(missing)
                         + '\nInspect `compose_retro(rule.groups, rule.product)` for the reverse query.')
    assert exact >= 644, f'{exact} of {len(RULES)} rows rebuild their probe reactants exactly; it was 644'
