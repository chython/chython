# -*- coding: utf-8 -*-
#
#  Copyright 2026, 2027 Ramil Nugmanov <nougmanoff@protonmail.com>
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
"""Prototropic variants verified against Chython's canonicalization pipeline."""
from collections import defaultdict, deque
from collections.abc import Iterator
from itertools import islice
from operator import index
from ._canonicalize import canonicalize
from ._implicit import check_valence
from ._isomers import _single_forms
from ._kekule_form import _stated
from ._resonance import alternating_paths
from ..core import H_IMPLICIT_MAX, INFO, AutomorphismBudgetExceeded, MoleculeContainer


__all__ = ['enumerate_tautomers', 'tautomer_targets']


_PATH_ELEMENTS = frozenset((6, 7, 8, 15, 16, 33))
_PATH_BUDGET = 1024  # Edge expansions per hydrogen donor.


def _localized(molecule: MoleculeContainer) -> MoleculeContainer | None:
    """Get definite bond orders and require a valid valence at every atom."""
    if molecule.aromatic_bond_count:
        molecule = molecule.copy()
        result = molecule.kekule(canonical=True)
        if result.unresolved or any(record.severity != INFO for record in result.log):
            return None
    return None if check_valence(molecule) else molecule


def _shift_candidates(molecule: MoleculeContainer, on_limit=None) -> Iterator[MoleculeContainer]:
    """Move one implicit hydrogen along an even path of compensating bond-order changes."""
    elements = {n: molecule.element_of(n) for n in molecule.atom_numbers}
    allowed = frozenset(n for n, z in elements.items() if z in _PATH_ELEMENTS and not molecule.radical_of(n))
    counts = {n: molecule.implicit_h_of(n) for n in allowed}
    acceptors = frozenset(n for n, h in counts.items() if h is not None and h < H_IMPLICIT_MAX
                          and any(m in allowed and molecule.order_of(n, m) in (2, 3) for m in molecule.neighbors_of(n)))
    hetero = frozenset(n for n in acceptors if elements[n] != 6)
    for donor in sorted(allowed):
        if not counts[donor]:
            continue
        # Require a heteroatom at one end of the shift.
        targets = (hetero if elements[donor] == 6 else acceptors) - {donor}
        if not targets:
            continue
        for path in alternating_paths(molecule, donor, targets, allowed, minimum_length=2,
                                      stop_at_target=False, budget=_PATH_BUDGET, on_limit=on_limit):
            if len(path) % 2:
                continue
            acceptor = path[-1][1]
            form = molecule.copy()
            with form.edit() as edit:
                for n, m, order in path:
                    edit.set_order(n, m, order)
                edit.set_hydrogens(donor, counts[donor] - 1)
                edit.set_hydrogens(acceptor, counts[acceptor] + 1)
            yield form


def _candidates(molecule: MoleculeContainer, localized: MoleculeContainer, on_limit=None
                ) -> Iterator[MoleculeContainer | None]:
    # A single system at a time. The outer search can combine verified shifts across systems.
    try:
        yield from _single_forms(molecule)
    except AutomorphismBudgetExceeded:
        if on_limit is not None:
            on_limit()
        yield None
    yield from _shift_candidates(localized, on_limit)


def _restores_target(form: MoleculeContainer, key: bytes, numbers: list[int],
                     hydrogens: tuple[int, ...]) -> bool:
    restored = form.copy()
    canonicalize(restored)
    # Molecular identity alone permits a symmetry to exchange the hydrogen labels.
    return (restored.atom_numbers == numbers
            and tuple(restored.implicit_h_of(n) for n in numbers) == hydrogens
            and restored.canonical_bytes == key)


def enumerate_tautomers(molecule: MoleculeContainer, *, limit: int = 32,
                        max_candidates: int = 256) -> Iterator[MoleculeContainer]:
    """Call canonicalize() first. Yield the supplied reference and verified prototropic variants.

    Each variant preserves the reference's formula, formal charges, connectivity, atom and map
    numbers. Default `canonicalize()` on any yielded form gives the same `canonical_bytes` and
    implicit hydrogen counts by atom number. The caller supplies the canonical target.
    Canonicalization during the search verifies proposed variants on separate copies.

    `limit` includes the reference. `max_candidates` counts proposed changes across all parents,
    including duplicates and failed trials. Both limits are positive. The search expands accepted
    forms in breadth-first order. The input and each yielded form are independent of the search.
    """
    if not isinstance(molecule, MoleculeContainer):
        raise TypeError('enumerate_tautomers() takes a MoleculeContainer')
    limit, max_candidates = index(limit), index(max_candidates)
    if limit < 1 or max_candidates < 1:
        raise ValueError('limit and max_candidates must be positive')
    if not molecule.atom_count:
        return

    reference = molecule.copy()
    try:
        localized = _localized(reference)
        numbers = reference.atom_numbers
        hydrogens = tuple(reference.implicit_h_of(n) for n in numbers)
        key = reference.canonical_bytes
        if localized is None or None in hydrogens:
            return
        stated = _stated(reference)
    except AutomorphismBudgetExceeded:
        return

    yield reference.copy()
    if limit == 1:
        return

    formula = reference.brutto_formula
    seen = {key}
    pending = deque([(reference, localized)])
    remaining = max_candidates
    while pending and remaining:
        parent, work = pending.popleft()
        for form in islice(_candidates(parent, work), remaining):
            remaining -= 1
            if form is None:
                continue
            try:
                form.thiele()
                counts = tuple(form.implicit_h_of(n) for n in numbers)
                if counts == hydrogens or None in counts or form.brutto_formula != formula:
                    continue
                form_key = form.canonical_bytes
                if form_key in seen or (stated and not stated <= _stated(form)):
                    continue
                localized = _localized(form)
                if localized is None or not _restores_target(form, key, numbers, hydrogens):
                    continue
            except AutomorphismBudgetExceeded:
                continue
            seen.add(form_key)
            pending.append((form, localized))
            yield form.copy()
            if len(seen) == limit:
                return


def tautomer_targets(form: MoleculeContainer, reference: MoleculeContainer) -> tuple[list[int], list[bool]]:
    """Return canonical implicit H counts and a loss mask in `form.atom_numbers` order.

    Pass a form and the first molecule from the same `enumerate_tautomers()` call. A true entry
    means the target is unambiguous under the symmetries of the form's default `state_view()`.
    The mask can exclude extra sites if the exact symmetry search exceeds its budget. Counts
    include the masked sites. Neither molecule is modified.
    """
    if not isinstance(form, MoleculeContainer) or not isinstance(reference, MoleculeContainer):
        raise TypeError('tautomer_targets() takes two MoleculeContainer instances')
    numbers = form.atom_numbers
    if numbers != reference.atom_numbers or any(
            form.element_of(n) != reference.element_of(n) or form.map_number_of(n) != reference.map_number_of(n)
            or form.neighbors_of(n) != reference.neighbors_of(n) for n in numbers):
        raise ValueError('form and reference must have matching atoms, map numbers and connectivity')
    if form.unknown_h_count or reference.unknown_h_count:
        raise ValueError('tautomer targets require known implicit hydrogen counts')
    targets = [reference.implicit_h_of(n) for n in numbers]

    # Element, drawn H and unweighted edges determine every column of the default state view.
    # The molecule's own orbits can split on an isotope, a charge or a bond order the model lacks.
    graph = MoleculeContainer()
    with graph.edit() as edit:
        ids = {n: edit.add_atom(form.element_of(n), implicit_h=form.implicit_h_of(n)) for n in numbers}
        for bond in form.bonds():
            edit.add_bond(ids[bond.n], ids[bond.m])
    try:
        orbits = graph.automorphism_orbits()
    except AutomorphismBudgetExceeded:
        # Refinement can merge distinct orbits, so this can only mask extra sites.
        orbits = graph.atoms_order
    groups = [orbits[ids[n]] for n in numbers]
    counts = defaultdict(set)
    for group, target in zip(groups, targets):
        counts[group].add(target)
    return targets, [len(counts[group]) == 1 for group in groups]
