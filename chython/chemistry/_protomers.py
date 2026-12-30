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
"""Proton transfer between charged sites and validation of individual proton changes.

Reads `tables/acids.tsv` and moves an implicit proton from a cation to an anion. An amidinium
can donate from a nitrogen conjugated to the positive charge by shifting its double bonds.

NOTHING OVERSHOOTS ZERO.  A move is admissible when it takes every component it touches closer to
charge zero, or when it is a pair inside ONE component, which leaves that component's charge alone.
That single rule is what stops nitrate's second oxygen being protonated into `H2NO3+` while sulfate's
second still gives sulfuric acid, and it is why `keep_charge=False` is one branch rather than a
different algorithm.
"""
from collections.abc import MutableSequence
from ._implicit import check_valence, environment_of
from ._tables import AcidRow, acids_rules_by_role
from ..core import INFO, REFUSED, AutomorphismBudgetExceeded, LogRecord, MoleculeContainer, recording
from ..core._core import valence_check


__all__ = ['neutralize']


def _positions(molecule: MoleculeContainer, *, seed: dict[int, int] | None = None) -> dict[int, int]:
    """`canonical_order`, or `atoms_order` past the search budget -- the tie-break between sites.

    A symmetry class cannot pick k of its members: EDTA's four carboxyls share one `atoms_order` rank,
    and two of them chosen by atom number put both charges on one nitrogen in one atom order and one on
    each in another.  Canonical positions are unique up to automorphism, so the first k are the same
    sites in every order.
    """
    try:
        return molecule.canonical_order(seed)
    except AutomorphismBudgetExceeded:
        return molecule.atoms_order


def _dipolar_nitrogen(molecule: MoleculeContainer, n: int) -> bool:
    """A nitrogen in a dipole with a multiply bonded N+ centre that cannot donate a proton."""
    if molecule.element_of(n) != 7:
        return False
    charge = molecule.charge_of(n)
    if charge == -1:
        return any(molecule.element_of(m) == 7 and molecule.charge_of(m) == 1 and molecule.total_h_of(m) == 0
                   and molecule.hybridization_of(m) in (2, 3, 5) for m in molecule.neighbors_of(n))
    return (charge == 1 and molecule.total_h_of(n) == 0 and molecule.hybridization_of(n) in (2, 3, 5)
            and any(molecule.element_of(m) in (7, 8) and molecule.charge_of(m) == -1
                    for m in molecule.neighbors_of(n)))


def _candidates(molecule: MoleculeContainer, role: str, positions: dict[int, int], *,
                paths: dict[int, tuple[int, ...]] | None = None) -> dict[int, AcidRow]:
    """Site atom -> the first row that claimed it, in file order, keyed in canonical position order.

    Every row of a role demands the same charge, so the first claim is as good as any and the id in
    the log is the most specific pattern the table had.
    """
    out: dict[int, AcidRow] = {}
    for row in acids_rules_by_role()[role]:
        for mapping in row.query.get_mapping(molecule):
            n = mapping[row.anchor]
            if role == 'acid' and len(trace := row.path) > 1:
                if paths is None or _dipolar_nitrogen(molecule, n):
                    continue
                path = tuple(mapping[i] for i in trace)
                if not molecule.implicit_h_of(path[-1]) or any(
                        molecule.order_of(u, v) == 8 for u in path for v in molecule.neighbors_of(u)):
                    continue
                if n in paths and tuple(positions[i] for i in paths[n]) <= tuple(positions[i] for i in path):
                    continue
                paths[n] = path
            # [N-] beside [N+]#X matches the degree and bond orders of an amide anion.
            if role == 'base' and _dipolar_nitrogen(molecule, n):
                continue
            # SMARTS D1 ignores coordination. A cyanide ligand can bind through either end.
            if row.id == 'acids:cyanide' and any(molecule.degree_of(i) != 1 for i in mapping.values()):
                continue
            out.setdefault(n, row)
    return {n: out[n] for n in sorted(out, key=positions.__getitem__)}


def _proton_count(molecule: MoleculeContainer, n: int, delta: int, rule: str, log: MutableSequence) -> int | None:
    """Check one implicit proton change for neutralization or salt repair. Return the new H count."""
    count = molecule.implicit_h_of(n)
    if count is None:
        log.append(LogRecord(rule, (n,), f'atom {n} has no derivable implicit hydrogen count', REFUSED))
        return None
    count += delta
    if count < 0:
        log.append(LogRecord(rule, (n,), f'atom {n} has no implicit hydrogen to remove', REFUSED))
        return None
    charge = molecule.charge_of(n) + delta
    order_sum, environment, aromatic = environment_of(molecule, n)
    # The valence table needs localized bond orders. Aromatic pyridinium can still give up a proton.
    if not aromatic and valence_check(molecule.element_of(n), charge, molecule.radical_of(n),
                                      order_sum, count, environment) == 'violation':
        log.append(LogRecord(rule, (n,), f'atom {n} at charge {charge:+d} with {count} implicit hydrogen(s) '
                                         f'would be a valence violation', REFUSED))
        return None
    return count


def _deprotonate(edit, path, count):
    """An ordinary donor has a one-atom path. An amidinium shifts N+=C-NH to N-C=N."""
    edit.set_charge(path[0], 0)
    edit.set_hydrogens(path[-1], count)
    for i, (u, v) in enumerate(zip(path, path[1:])):
        edit.set_order(u, v, 1 + i % 2)


def _admitted(molecule: MoleculeContainer, candidates: dict[int, AcidRow], delta: int,
              counts: dict[int, int], lines: list[LogRecord], paths=None) -> dict[int, AcidRow]:
    """Record each admitted site's new hydrogen count before opening the edit scope."""
    out: dict[int, AcidRow] = {}
    used = set()
    for n, row in candidates.items():
        if paths and n in paths:
            path = paths[n]
            count = molecule.implicit_h_of(path[-1]) - 1
            trial = molecule.copy()
            with trial.edit() as edit:
                _deprotonate(edit, path, count)
            if not used.isdisjoint(path) or any(i in path for i, _ in check_valence(trial)):
                lines.append(LogRecord(row.id, path, 'overlapping or invalid conjugated proton transfer', REFUSED))
                continue
            used.update(path)
        else:
            count = _proton_count(molecule, n, delta, row.id, lines)
        if count is not None:
            out[n] = row
            counts[n] = count
    return out


def _charges(molecule: MoleculeContainer, labels: dict[int, int]) -> dict[int, int]:
    """Component label -> its total formal charge."""
    out: dict[int, int] = {}
    for n, label in labels.items():
        out[label] = out.get(label, 0) + molecule.charge_of(n)
    return out


def neutralize(molecule: MoleculeContainer, *, keep_charge: bool = True) -> bool:
    """Move every proton the acid/base table can move from a cation onto an anion.  Anything moved?

    `[NH3+]CC(=O)[O-]` becomes `NCC(=O)O` and `C[NH3+].[Cl-]` becomes `CN.Cl`.  Charges and implicit
    hydrogen counts change. A conjugated amidinium donor also shifts its double bonds.
    Connectivity and component membership stay intact.

    `keep_charge=True` moves protons in PAIRS, so the total charge is exactly preserved and a record
    that cannot be balanced comes back partly neutral -- `[NH3+]CC[NH3+].[O-][N+](=O)[O-]` gives
    ethylenediamine's monocation beside nitric acid, since the second nitrate oxygen would take the
    nitrate past zero.  `keep_charge=False` lets a site act alone, as far as its own component's charge
    allows: `C[NH3+]` alone becomes `CN`.

    Sites are found by `tables/acids.tsv`, whose `h` primitive counts drawn hydrogen atoms too, but a
    proton is moved only off an implicit count, so a molecule carrying explicit hydrogen atoms wants
    `implicify_hydrogens()` first.  A site whose hydrogen count
    is not derivable, and one whose neutral form no valence row accepts, is refused and logged.
    """
    lines: list[LogRecord] = []
    positions = _positions(molecule)
    paths = {}
    acids = _candidates(molecule, 'acid', positions, paths=paths)
    bases = _candidates(molecule, 'base', positions)
    if not acids and not bases:
        return False
    if keep_charge and not (acids and bases):
        return False    # nothing to pair with, so no decision was made and there is nothing to log

    counts: dict[int, int] = {}
    donors = _admitted(molecule, acids, -1, counts, lines, paths)
    acceptors = _admitted(molecule, bases, 1, counts, lines)
    labels = molecule.component_labels()
    charges = _charges(molecule, labels)
    site_charges = {n: molecule.charge_of(n) for n in (*donors, *acceptors)}

    # a pair inside one component leaves its charge alone, so those go first and unconditionally.
    grouped: dict[int, tuple[list[int], list[int]]] = {}
    for n in donors:
        grouped.setdefault(labels[n], ([], []))[0].append(n)
    for n in acceptors:
        grouped.setdefault(labels[n], ([], []))[1].append(n)

    moves: list[tuple[int | None, int | None]] = []
    spare_donors: list[int] = []
    spare_acceptors: list[int] = []
    for label in sorted(grouped):
        inside, outside = grouped[label]
        paired = min(len(inside), len(outside))
        moves.extend(zip(inside[:paired], outside[:paired]))
        spare_donors.extend(inside[paired:])
        spare_acceptors.extend(outside[paired:])
    spare_donors.sort(key=positions.__getitem__)
    spare_acceptors.sort(key=positions.__getitem__)

    # what is left crosses a component boundary, and both ends must move toward zero.  One side of
    # every component is exhausted by now, so a spare donor and a spare acceptor are never the same
    # component and the two tests are independent.
    if keep_charge:
        available = list(spare_acceptors)
        for n in spare_donors:
            if charges[labels[n]] <= 0:
                lines.append(_stranded(n, donors[n], 'deprotonating', charges[labels[n]]))
                continue
            for m in available:
                if charges[labels[m]] < 0:
                    moves.append((n, m))
                    charges[labels[n]] -= 1
                    charges[labels[m]] += 1
                    available.remove(m)
                    break
            else:
                lines.append(LogRecord(donors[n].id, (n,),
                                       f'atom {n} stays at charge {site_charges[n]}: no anion '
                                       f'is left that could take its proton without being taken past '
                                       f'charge zero', REFUSED))
        for m in available:
            lines.append(LogRecord(acceptors[m].id, (m,),
                                   f'atom {m} stays at charge {site_charges[m]}: no cation is '
                                   f'left with a proton to give it', REFUSED))
    else:
        for n in spare_donors:
            if charges[labels[n]] > 0:
                moves.append((n, None))
                charges[labels[n]] -= 1
            else:
                lines.append(_stranded(n, donors[n], 'deprotonating', charges[labels[n]]))
        for m in spare_acceptors:
            if charges[labels[m]] < 0:
                moves.append((None, m))
                charges[labels[m]] += 1
            else:
                lines.append(_stranded(m, acceptors[m], 'protonating', charges[labels[m]]))

    if not moves:
        with recording(molecule, stage='neutralize') as log:
            log.extend(lines)
        return False

    with molecule.edit() as edit:
        for n, m in moves:
            if n is not None:
                _deprotonate(edit, paths.get(n, (n,)), counts[n])
            if m is not None:
                edit.set_charge(m, site_charges[m] + 1)
                edit.set_hydrogens(m, counts[m])

    with recording(molecule, stage='neutralize') as log:
        log.extend(lines)
        for n, m in moves:
            if n is None:
                log.append(LogRecord(acceptors[m].id, (m,),
                                     f'atom {m} took a proton and is neutral; keep_charge=False, so '
                                     f'no cation paid for it', INFO))
            elif n in paths:
                path = paths[n]
                target = f'to atom {m}' if m is not None else 'with keep_charge=False'
                log.append(LogRecord(donors[n].id, path if m is None else (*path, m),
                                     f'atom {path[-1]} donated a proton {target}, neutralizing atom {n}', INFO))
            elif m is None:
                log.append(LogRecord(donors[n].id, (n,),
                                     f'atom {n} gave its proton up and is neutral; keep_charge=False, '
                                     f'so no anion took it', INFO))
            else:
                log.append(LogRecord(donors[n].id, (n, m),
                                     f'the proton on {n} moved to {m} ({acceptors[m].id}); both ends '
                                     f'are neutral and the total charge is unchanged', INFO))
    return True


def _stranded(n: int, row: AcidRow, doing: str, charge: int) -> LogRecord:
    """The refusal for a site whose own component would be taken past charge zero."""
    return LogRecord(row.id, (n,),
                     f'atom {n} stays charged: its component is at charge {charge}, so {doing} it '
                     f'would take that component away from zero rather than toward it', REFUSED)
