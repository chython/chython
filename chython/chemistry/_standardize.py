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
"""The rewrite-rule engine: match a repair rule, apply its patch, recompute what the patch invalidated.

A repair pass the caller asks for -- no reader or writer runs it.  The patch language is a signed
charge delta and an optional absolute radical flag per matched atom, plus a new order in {1,2,3,8}
per matched bond; no rule touches the atom or bond set, an isotope, an aromatic order or a hydrogen
count.  A patch is validated in full before any of it is written.

`standardize()` completes one-coordinate zinc or magnesium before running the same salt repair
as `fix_salt_charges()`. A halide used to complete an organometallic bond is no longer available
as a counter-ion. Both stages can change the net charge.
"""
from collections.abc import MutableSequence
from ._implicit import calc_implicit, check_valence
from ._organometallics import unite_organometallics
from ._salts import _repair_salt_charges
from ._tables import Rule, groups_rules, hydrogen_repairs, metals_rules
from ..core import REFUSED, REPAIRED, LogRecord, MoleculeContainer, recording


# `LogRecord` lives in `chython.core._log` because the SMIRKS patcher needs it and cannot import this
# package.  Re-exported, never re-defined: two NamedTuples with the same fields are two types.
__all__ = ['LogRecord', 'standardize']


# The core's charge span.  A patch that would leave an atom outside it is refused whole rather than
# clipped: clipping would silently change the formal charge the rule was written to produce.
_CHARGE_MIN, _CHARGE_MAX = -4, 8


def _write(molecule: MoleculeContainer, charges, radicals, orders):
    with molecule.edit() as edit:
        for n, charge in charges:
            edit.set_charge(n, charge)
        for n, radical in radicals:
            edit.set_radical(n, radical)
        for u, v, order in orders:
            edit.set_order(u, v, order)


def _overvalent_nitrogen(molecule: MoleculeContainer, n: int) -> bool:
    """A neutral nitrogen drawn with a double bond and two other heavy neighbours."""
    if (molecule.element_of(n) != 7 or molecule.charge_of(n) or molecule.radical_of(n)
            or molecule.degree_of(n) != 3):
        return False
    neighbors = tuple(molecule.neighbors_of(n))
    return (all(molecule.element_of(x) != 1 for x in neighbors)
            and sorted(molecule.order_of(n, x) for x in neighbors) == [1, 1, 2])


def _valid_shift(molecule: MoleculeContainer, written, charges, radicals, orders, stale, overvalent) -> bool:
    """Validate the hydrogen transfer. The edit drops signs whose stereo frames disappear."""
    trial = molecule.copy()
    # With fix_hydrogens=False a preceding row can leave a stale count, e.g. on [C-]#[N+].
    before = {n: calc_implicit(trial, n) if n in stale else molecule.implicit_h_of(n) for n in written}
    _write(trial, charges, radicals, orders)
    if int(trial) != int(molecule):
        return False
    delta = 0
    for n, h in before.items():
        after = calc_implicit(trial, n)
        if n in overvalent:
            # Four bonds to heavy atoms already exceed neutral N's valence. A stated
            # implicit H there is invalid too. Require the donor to lose exactly one H
            # and the repaired N to have three single bonds and no implicit H.
            if after != 0 or trial.charge_of(n):
                return False
            delta += 1
            continue
        if h is None:
            return False
        if after is None:
            # A repair can leave an already unsupported centre such as the sulfur in N=S(C)(C)(C)O.
            # Never introduce an unknown count on a valid atom or leave one on a nitrogen.
            if h or molecule.element_of(n) == 7 or n not in dict(check_valence(molecule)):
                return False
            continue
        delta += after - h
    return delta == 0


def _apply(molecule: MoleculeContainer, rule: Rule, mapping: dict[int, int],
           log: MutableSequence, refused: set[tuple[int, ...]], stale) -> set[int] | None:
    """Apply one rule's patch at one match, or refuse it whole.  Returns the atoms written.

    All-or-nothing: every charge is computed and range-checked before the first write.  `None` means
    nothing was written and a log line says why.
    """
    written: set[int] = set()
    charges: list[tuple[int, int]] = []
    radicals: list[tuple[int, bool]] = []

    for number, delta, radical in rule.atom_fix:
        n = mapping[rule.numbers[number]]
        if delta:
            charge = molecule.charge_of(n) + delta
            if charge < _CHARGE_MIN or charge > _CHARGE_MAX:
                log.append(LogRecord(rule.id, tuple(sorted(mapping.values())),
                                     f'refused: atom {n} would take charge {charge}, outside '
                                     f'{_CHARGE_MIN}..{_CHARGE_MAX}; nothing was written'))
                return None
            charges.append((n, charge))
            written.add(n)
        if radical is not None and molecule.radical_of(n) != radical:
            radicals.append((n, radical))
            written.add(n)

    orders: list[tuple[int, int, int]] = []
    for a, b, order in rule.bonds_fix:
        u, v = mapping[rule.numbers[a]], mapping[rule.numbers[b]]
        if molecule.order_of(u, v) != order:
            orders.append((u, v, order))
            written.update((u, v))

    if not written:
        return None

    # SMARTS matches the starting state. Check the product against the valence rules before writing
    # any part of a shift. Only an implicit H can move, so an explicit isotope stays on its atom.
    overvalent = {n for u, v, order in orders if rule.tautomer and order == 1 and molecule.order_of(u, v) == 2
                  for n in (u, v) if _overvalent_nitrogen(molecule, n)}
    if rule.tautomer and not _valid_shift(molecule, written, charges, radicals, orders, stale, overvalent):
        # Permutations of the same neighbours can offer the same refused site more than once.
        site = tuple(sorted(mapping.values()))
        if site not in refused:
            refused.add(site)
            log.append(LogRecord(rule.id, site, 'tautomer shift could not preserve valid valences, hydrogen count '
                                 'and charge', REFUSED))
        return None

    _write(molecule, charges, radicals, orders)
    if overvalent:
        reason = f'repaired overvalent nitrogen {tuple(sorted(overvalent))} to three single bonds and no H'
        log.append(LogRecord(rule.id, tuple(sorted(mapping.values())), reason, REPAIRED))
    else:
        log.append(LogRecord(rule.id, tuple(sorted(mapping.values())), rule.why))
    return written


def _pass(molecule: MoleculeContainer, rules: tuple[Rule, ...],
          log: MutableSequence, fix_tautomers: bool = True, fix_hydrogens: bool = False) -> set[int]:
    """Run one rule table over `molecule`.  Returns every atom any patch wrote.

    The overlap policy is asymmetric on purpose: a match is rejected when any of its atoms has been
    seen, but what a match *contributes* to the seen set is only its site -- the matched atoms minus
    the rule's shared anchors.  Test the whole match, record the site.  Excluding anchors from the
    update is what lets several ligands share one metal (`Fe(CO)3` is three matches on one iron);
    excluding them from the test as well lets a match overlapping an already-repaired site by exactly
    its own wildcard slip through and undo it.  The set is per rule, not per table, so a rule listed
    twice can catch what the first copy's own dedupe rejected.  Cross-rule ordering is handled by the
    mutation itself: rules run in file order against the molecule as it now stands.  `fix_hydrogens`
    recomputes the written atoms' counts after each patch, so a later row's `h` reads the hydrogen an
    earlier row moved: `groups:42` takes the CH of 4-nitrosopyrazolone, and `groups:56` must not see it.
    """
    written: set[int] = set()
    for rule in rules:
        if not fix_tautomers and rule.tautomer:
            continue
        # the cheap screen: answers 'definitely not' from the feature words, with no embedding search
        if not rule.query.may_match(molecule):
            continue
        anchors = {rule.numbers[number] for number in rule.anchors}
        seen: set[int] = set()
        refused: set[tuple[int, ...]] = set()
        # materialised before the first patch: iterating lazily while mutating would search a graph
        # that is changing underneath the search
        mappings = list(rule.query.get_mapping(molecule))
        if len(mappings) > 1:
            # overlapping matches compete for one site, so the winner is fixed by the molecule and not
            # by its atom order: lighter elements first in query order, then canonical position.
            # Instance: the hydroxy and the mercapto site of `Oc1cc(S)nc(O)n1` want one ring nitrogen.
            rank = molecule.canonical_order()
            order = sorted(rule.numbers.values())
            # If both ring nitrogens accept the shift, repair a malformed N first.
            # Otherwise the later iminium rule would charge the remaining C=N.
            reduced = {rule.numbers[i] for a, b, target in rule.bonds_fix if rule.tautomer and target == 1
                       for i in (a, b)}
            mappings.sort(key=lambda m: (not any(_overvalent_nitrogen(molecule, m[q]) for q in reduced),
                                         [molecule.element_of(m[q]) for q in order], [rank[m[q]] for q in order]))
        for mapping in mappings:
            # the test is the whole match; the update below is the site.  See the docstring.
            if not set(mapping.values()).isdisjoint(seen):
                continue
            touched = _apply(molecule, rule, mapping, log, refused, () if fix_hydrogens else written)
            if touched or not rule.tautomer:
                # A refused transfer from O-D leaves a neighbouring O-H free to react.
                seen |= {molecule_atom for query_atom, molecule_atom in mapping.items()
                         if query_atom not in anchors}
            if touched:
                written |= touched
                if fix_hydrogens:
                    for n in sorted(touched):
                        calc_implicit(molecule, n)
    return written


def _repair_counts(molecule: MoleculeContainer, log: MutableSequence) -> bool:
    """Correct specific invalid bracket counts before testing H conservation on a shift."""
    changed = False
    for row in hydrogen_repairs():
        if not row.query.may_match(molecule):
            continue
        for mapping in list(row.query.get_mapping(molecule)):
            sites = tuple(mapping[i] for i in row.sites)
            if any(molecule.radical_of(n) or any(molecule.order_of(n, m) == 8 for m in molecule.neighbors_of(n))
                   for n in sites):
                continue
            trial = molecule.copy()
            counts = {n: calc_implicit(trial, n) for n in sites}
            if any(h is None or h == molecule.implicit_h_of(n) for n, h in counts.items()):
                continue
            with molecule.edit() as edit:
                for n, h in counts.items():
                    edit.set_hydrogens(n, h)
            log.append(LogRecord(row.id, sites, row.description, REPAIRED))
            changed = True
    return changed


def standardize(molecule: MoleculeContainer, *, fix_hydrogens: bool = True,
                fix_tautomers: bool = True) -> bool:
    """Repair functional groups, metal-organic bonding and missing salt charges in place. Did anything change?

    With `fix_hydrogens=True`, correct specific invalid bracket counts before local tautomer shifts.
    Run the functional-group rules, then the metal-organic ones, then complete any organozinc or
    Grignard that arrived one-coordinate -- bonding a free halide to it, or charging it when the drawing
    offers none -- then move the charges a salt was drawn without, and then recompute the implicit
    hydrogen count of every atom a patch wrote -- charge, radical state and bond order all change what
    the valence collection gives an atom.  `fix_hydrogens=False` skips that recompute, for a caller about
    to kekulise anyway.  `molecule.log` takes a record per patch applied and per patch refused.

    `fix_tautomers=False` withholds the group rules whose repair displaces a hydrogen between heavy
    atoms; no rule writes a hydrogen count, so that is a `tautomer` column on the row rather than
    something the engine can infer.  Aromatic bonds are left alone: no valence row admits an order-4
    environment, so kekulise first or an aromatic atom whose charge a patch changed gets `H_UNKNOWN`.
    """
    with recording(molecule, stage='standardize') as lg:
        corrected = fix_hydrogens and _repair_counts(molecule, lg)
        written = _pass(molecule, groups_rules(), lg, fix_tautomers, fix_hydrogens)
        written |= _pass(molecule, metals_rules(), lg, fix_tautomers, fix_hydrogens)
        # third: bonds a free halide to a one-coordinate metal.  No `metals:` row matches a sigma
        # metal-carbon bond, so stages 1 and 2 cannot see the ion pair this reads or the covalent form
        # it writes.  Stage 4 must follow: counting anion equivalents before this would count a halide
        # about to stop being free.  `CC[Zn].[Cl-].CC(=O)O.[Na]` is the record that forces the order.
        written |= unite_organometallics(molecule, lg)
        written |= _repair_salt_charges(molecule, lg, fix_hydrogens=False)
    if not written:
        return corrected
    if fix_hydrogens:
        for n in sorted(written):
            calc_implicit(molecule, n)
    return True
