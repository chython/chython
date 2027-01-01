# -*- coding: utf-8 -*-
#
#  Copyright 2027 Ramil Nugmanov <nougmanoff@protonmail.com>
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
"""Bounded exploration of prototropic and acid–base states."""
from collections.abc import Iterator
from operator import index
from typing import NamedTuple

from ._canonicalize import canonicalize
from ._hydrogens import implicify_hydrogens
from ._protomers import _positions
from ._tables import ionization_rules
from ._tautomers import _candidates, _localized
from ..core import H_IMPLICIT_MAX, INFO, AutomorphismBudgetExceeded, LogRecord, MoleculeContainer, recording


__all__ = ['Microstate', 'MicrostateGraph', 'MicrostateTransition', 'microstate_graph']


class Microstate(NamedTuple):
    """A molecular drawing and its net formal charge."""

    molecule: MoleculeContainer
    charge: int


class MicrostateTransition(NamedTuple):
    """A directed move. Endpoints index the graph's states, and atoms are stable ids in each state.

    `delta_protons` is +1 for protonation, -1 for deprotonation and 0 for a relocation.
    The target atom ids account for symmetry when a generated drawing matches an existing state.
    """

    source: int
    target: int
    delta_protons: int
    atoms: tuple[int, ...]
    target_atoms: tuple[int, ...]
    rule_ids: tuple[str, ...]


class MicrostateGraph(NamedTuple):
    """Bounded structural candidates, beginning at the supplied proton placement."""

    states: tuple[Microstate, ...]
    transitions: tuple[MicrostateTransition, ...]
    truncated: bool


class _Site(NamedTuple):
    atom: int
    delta: int
    rule_id: str


def _matches(molecule, endpoint) -> set[int]:
    query, anchor = endpoint
    return {hit[anchor] for hit in query.get_mapping(molecule, automorphism_filter=False)}


def _sites(molecule: MoleculeContainer) -> tuple[_Site, ...]:
    positions = _positions(molecule)
    out = set()
    for rule in ionization_rules():
        excluded = _matches(molecule, rule.exclude) if rule.exclude else ()
        for endpoint, delta in ((rule.acid, -1), (rule.base, 1)):
            for n in _matches(molecule, endpoint).difference(excluded):
                h = molecule.implicit_h_of(n)
                if h is not None and 0 <= h + delta <= H_IMPLICIT_MAX:
                    out.add(_Site(n, delta, rule.id))
    return tuple(sorted(out, key=lambda site: (positions[site.atom], site.atom, site.delta, site.rule_id)))


def _proton_moves(molecule, charge, lower, upper) -> Iterator[tuple[_Site, ...]]:
    sites = _sites(molecule)
    for site in sites:
        if lower <= charge + site.delta <= upper:
            yield (site,)
    acceptors = [site for site in sites if site.delta > 0]
    for donor in sites:
        if donor.delta < 0:
            for acceptor in acceptors:
                if donor.atom != acceptor.atom:
                    yield donor, acceptor


def _edit_protons(molecule, sites):
    form = molecule.copy()
    counts = [(s.atom, molecule.implicit_h_of(s.atom) + s.delta, molecule.charge_of(s.atom) + s.delta)
              for s in sites]
    with form.edit() as edit:
        for n, h, q in counts:
            edit.set_hydrogens(n, h)
            edit.set_charge(n, q)
    with recording(form, stage='microstate') as log:
        for site in sites:
            action = 'gained' if site.delta > 0 else 'lost'
            log.append(LogRecord(site.rule_id, (site.atom,), f'atom {site.atom} {action} one proton', INFO))
    return form


def _compound_key(molecule, key, cache):
    """Verify proposed tautomer moves on copies. Never use the compound key as a state identity."""
    if key not in cache:
        work = molecule.copy()
        canonicalize(work, keep_kekule=True)
        cache[key] = work.canonical_bytes
    return cache[key]


def _proposals(molecule, localized, charge, lower, upper, on_limit):
    for sites in _proton_moves(molecule, charge, lower, upper):
        yield sites, None
    for form in _candidates(molecule, localized, on_limit):
        yield (), form


def _atom_payload(molecule):
    numbers = molecule.atom_numbers
    return (tuple(molecule.implicit_h_of(n) for n in numbers), tuple(molecule.charge_of(n) for n in numbers))


def microstate_graph(molecule: MoleculeContainer, *, charge_range: tuple[int, int] | None = None,
                     max_states: int = 64, max_candidates: int = 1024) -> MicrostateGraph:
    """Explore valence-checked microstates of one connected molecule, without changing the input.

    Call canonicalize() explicitly before enumeration. The first state keeps the supplied proton
    placement, with ordinary explicit hydrogen atoms folded.
    The inclusive charge range, if supplied, also applies to the first state. Each accepted state
    is searched again for proton exchanges, local proton transfers and prototropic tautomers.
    `max_candidates` counts trials, including duplicates and refused products. The rule set and
    both budgets bound the result. Its nodes have neither pH-dependent weights nor a stability order.
    """
    if not isinstance(molecule, MoleculeContainer):
        raise TypeError('microstate_graph() takes a MoleculeContainer')
    if molecule.connected_components_count != 1:
        raise ValueError('microstate_graph() requires one nonempty connected molecule')
    max_states, max_candidates = index(max_states), index(max_candidates)
    if max_states < 1 or max_candidates < 1:
        raise ValueError('max_states and max_candidates must be positive')

    initial = molecule.copy()
    implicify_hydrogens(initial)
    initial.thiele()
    localized = _localized(initial)
    if localized is None or initial.unknown_h_count:
        raise ValueError('microstate_graph() requires valid valence and known hydrogen counts')
    charge = sum(initial.charge_of(n) for n in initial.atom_numbers)
    lower, upper = map(index, charge_range) if charge_range is not None else (-float('inf'), float('inf'))
    if not lower <= charge <= upper:
        raise ValueError('charge_range must include the input charge')

    states = [Microstate(initial, charge)]
    working = [localized]
    # Compare definite bond orders while keeping the proton and charge placement of each state.
    seen = {localized.canonical_bytes: 0}
    # The caller supplies the reference. Only generated states need verification.
    compound_keys = {localized.canonical_bytes: localized.canonical_bytes}
    transitions = {}
    trials = 0
    truncated = False

    def on_limit():
        nonlocal truncated
        truncated = True

    for source, (parent, parent_charge) in enumerate(states):
        parent_key = working[source].canonical_bytes
        parent_h, parent_q = _atom_payload(parent)
        for sites, form in _proposals(parent, working[source], parent_charge, lower, upper, on_limit):
            if trials == max_candidates:
                return MicrostateGraph(tuple(states), tuple(transitions), True)
            trials += 1
            if sites:
                form = _edit_protons(parent, sites)
            if form is None:
                continue
            try:
                form.thiele()
                if form.unknown_h_count or (work := _localized(form)) is None:
                    continue
                h, q = _atom_payload(form)
                if _atom_payload(work) != (h, q):
                    continue
                delta = sum(s.delta for s in sites)
                if sum(h) - sum(parent_h) != delta or sum(q) - parent_charge != delta:
                    continue
                key = work.canonical_bytes
                if key == parent_key:
                    continue
                if sites:
                    reverse = set(_sites(form))
                    if any(_Site(s.atom, -s.delta, s.rule_id) not in reverse for s in sites):
                        continue
                    atoms = tuple(s.atom for s in sites)
                    rules = tuple(s.rule_id for s in sites)
                else:
                    if h == parent_h or q != parent_q:
                        continue
                    reference = _compound_key(parent, parent_key, compound_keys)
                    if _compound_key(form, key, compound_keys) != reference:
                        continue
                    atoms = tuple(n for n, before, after in zip(parent.atom_numbers, parent_h, h) if before != after)
                    rules = ('tautomers:prototropic',)

                target = seen.get(key)
                if target is None:
                    if len(states) == max_states:
                        return MicrostateGraph(tuple(states), tuple(transitions), True)
                    target = seen[key] = len(states)
                    states.append(Microstate(form, parent_charge + delta))
                    working.append(work)
                    target_atoms = atoms
                else:
                    target_positions = {pos: n for n, pos in working[target].canonical_order().items()}
                    positions = work.canonical_order()
                    target_atoms = tuple(target_positions[positions[n]] for n in atoms)
                transitions[MicrostateTransition(source, target, delta, atoms, target_atoms, rules)] = None
            except AutomorphismBudgetExceeded:
                truncated = True
    return MicrostateGraph(tuple(states), tuple(transitions), truncated)
