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
"""Enumerate and retain the provenance of plausible small-molecule metabolic edits."""
from itertools import count
from operator import index
from typing import NamedTuple

from ._tables import metabolism_rules
from ..core import INFO, AutomorphismBudgetExceeded, MoleculeContainer, ReactionContainer
from ..core._core import valence_report


__all__ = ['METABOLISM_SPECIES', 'MetabolicStep', 'MetabolismGraph', 'enumerate_metabolites']

METABOLISM_SPECIES = ('human', 'rat', 'mouse', 'dog', 'monkey')


class MetabolicStep(NamedTuple):
    """One mapped substrate transformation. Indices refer to the graph's molecules."""

    source: int
    products: tuple[int, ...]
    reaction: ReactionContainer
    rule_id: str
    family: str
    phase: int
    site_atoms: tuple[int, ...]
    reference: str


class MetabolismGraph(NamedTuple):
    """A substrate at index zero, unique products, and the steps that lead to them."""

    molecules: tuple[MoleculeContainer, ...]
    steps: tuple[MetabolicStep, ...]
    species: str | None
    truncated: bool

    @property
    def products(self) -> tuple[MoleculeContainer, ...]:
        return self.molecules[1:]


class _CandidateLimit(Exception):
    pass


def _localize(molecule):
    """Localize aromatic bonds, rejecting any system that needs chemical repair."""
    if molecule.aromatic_bond_count:
        result = molecule.kekule(canonical=True)
        if result.unresolved or any(record.severity != INFO for record in result.log):
            return False
    return True


def _map_numbers(molecule, reserved):
    """Assign each atom a consistent number across the outgoing steps, including cleavage."""
    numbers = {n: molecule.map_number_of(n) for n in molecule.atom_numbers}
    assigned = [number for number in numbers.values() if number]
    used = set(assigned)
    if len(used) != len(assigned):
        raise ValueError('metabolism requires unique nonzero substrate map numbers')
    used.update(reserved)
    fresh = (i for i in count(1) if i not in used)
    return {n: number or next(fresh) for n, number in numbers.items()}


def _correspondence(substrate, numbers):
    """Translate paired template maps and leave deleted atoms unmapped."""
    maps = {}
    changes = []
    for n in substrate.atom_numbers:
        number = substrate.map_number_of(n)
        if number:
            maps[number] = numbers[n], substrate.isotope_of(n)
            if numbers[n] != number:
                changes.append((n, numbers[n]))
    if changes:
        with substrate.edit() as edit:
            for n, number in changes:
                edit.set_map_number(n, number)
    return maps


def _prepare(product, maps):
    changes = []
    for n in product.atom_numbers:
        number = product.map_number_of(n)
        # Transferred donor atoms have no corresponding atom in the substrate.
        target = maps.get(number, (0, product.isotope_of(n)))
        if target != (number, product.isotope_of(n)):
            changes.append((n, *target))
    if changes:
        with product.edit() as edit:
            for n, number, isotope in changes:
                edit.set_map_number(n, number)
                edit.set_isotope(n, isotope)
    if not _localize(product):
        return False
    if product.unknown_h_count:
        for n in product.atom_numbers:
            if product.implicit_h_of(n) is None:
                product.calc_implicit(n)
    if product.unknown_h_count or valence_report(product):
        return False
    product.thiele()
    product.validate_stereo()
    return True


def _outcomes(form, rule, numbers, spend):
    excluded = ()
    if rule.exclude is not None:
        query, anchor = rule.exclude
        excluded = {m[anchor] for m in query.get_mapping(form, automorphism_filter=False)}

    def accept(mapping):
        spend()
        return (mapping[rule.site_query_ids[0]] not in excluded
                and all(mapping[n] in numbers for n in rule.site_query_ids)
                and (rule.donor_query_id is None or mapping[rule.donor_query_id] not in numbers))

    inputs = (form,) if rule.donor is None else (form, rule.donor)
    for reaction, reported in rule.template(*inputs, report=True, dedupe=False, accept=accept):
        substrate = reaction.reactants[0]
        maps = _correspondence(substrate, numbers)
        if not all(_prepare(p, maps) for p in reaction.products):
            continue
        if rule.donor is not None:
            record = ReactionContainer((substrate,), products=reaction.products)
            record.log.absorb('react', reaction.log.by_stage('react'))
            reaction = record
        sites = tuple(reported[m] for m in rule.site_maps)
        if rule.interchangeable:
            sites = tuple(sorted(sites))
        anchors = {reported[m] for m in rule.product_maps}
        products = [p for p in reaction.products if anchors.intersection(p.atom_numbers)]
        yield reaction, sites, products


def enumerate_metabolites(molecule: MoleculeContainer, *, species: str | None = None,
                          phases: tuple[int, ...] = (1, 2), category: str | None = None, family: str | None = None,
                          max_depth: int = 1,
                          max_products: int = 128, max_candidates: int = 4096) -> MetabolismGraph:
    """Apply metabolism rules to one connected substrate and return the products and mapped steps.

    Call molecule.canonicalize() before enumeration to standardize the input drawing.
    Species is an assay context chosen from `METABOLISM_SPECIES`. The profiles share the structural
    rules. The result records the applied rule and its reference, with no estimate of abundance.
    `phases`, `category`, and `family` select rules from `metabolism_catalogue()`.
    `max_depth` counts steps from the input. The product limit counts unique structures other than
    the input. The candidate limit counts matched embeddings, including refused and duplicate ones.
    """
    if not isinstance(molecule, MoleculeContainer):
        raise TypeError('enumerate_metabolites() takes a MoleculeContainer')
    if molecule.connected_components_count != 1:
        raise ValueError('enumerate_metabolites() requires one nonempty connected molecule')
    if species is not None and species not in METABOLISM_SPECIES:
        raise ValueError(f'unknown metabolism species profile {species!r}')
    phases = frozenset(map(index, phases))
    if not phases or phases - {1, 2}:
        raise ValueError('phases must select 1, 2, or both')
    max_depth, max_products, max_candidates = map(index, (max_depth, max_products, max_candidates))
    if min(max_depth, max_products, max_candidates) < 1:
        raise ValueError('max_depth, max_products and max_candidates must be positive')

    rules = metabolism_rules()
    if category is not None and all(rule.category != category for rule in rules):
        raise ValueError(f'unknown metabolism reaction category {category!r}')
    if family is not None and all(rule.family != family for rule in rules):
        raise ValueError(f'unknown metabolism reaction family {family!r}')
    selected = [rule for rule in rules if rule.phase in phases and (category is None or rule.category == category)
                and (family is None or rule.family == family)]
    initial = molecule.copy()
    try:
        initial.implicify_hydrogens()
    except ImportError:
        # The chemistry registration is optional when the reactions package is used by itself.
        pass
    if not _localize(initial) or initial.unknown_h_count or valence_report(initial):
        raise ValueError('enumerate_metabolites() requires valid valence and known hydrogen counts')

    initial.thiele()
    reserved = {initial.map_number_of(n) for n in initial.atom_numbers}
    molecules = [initial]
    depths = [0]
    steps = []
    seen_steps = set()
    known = {initial.canonical_bytes: 0}
    candidates = 0
    truncated = False

    def spend():
        nonlocal candidates
        if candidates == max_candidates:
            raise _CandidateLimit
        candidates += 1

    for source, parent in enumerate(molecules):
        depth = depths[source]
        if depth == max_depth:
            break
        numbers = _map_numbers(parent, reserved)
        try:
            try:
                forms, limited = parent.isomer_forms(report=True)
            except ImportError:
                forms, limited = [parent], False
            truncated |= limited
            for form in forms:
                form_key = form.canonical_bytes
                for rule in selected:
                    for reaction, sites, products in _outcomes(form, rule, numbers, spend):
                        keys = tuple(p.canonical_bytes for p in products)
                        new = {k: p for k, p in zip(keys, products) if k not in known}
                        if len(molecules) + len(new) > max_products + 1:
                            return MetabolismGraph(tuple(molecules), tuple(steps), species, True)
                        for k, product in new.items():
                            known[k] = len(molecules)
                            molecules.append(product.copy())
                            depths.append(depth + 1)
                        targets = tuple(known[k] for k in keys)
                        step_key = (source, form_key, rule.id, sites, targets)
                        if any(t != source for t in targets) and step_key not in seen_steps:
                            seen_steps.add(step_key)
                            steps.append(MetabolicStep(source, targets, reaction, rule.id, rule.family,
                                                       rule.phase, sites, rule.reference))
        except _CandidateLimit:
            return MetabolismGraph(tuple(molecules), tuple(steps), species, True)
        except AutomorphismBudgetExceeded:
            truncated = True
    return MetabolismGraph(tuple(molecules), tuple(steps), species, truncated)
