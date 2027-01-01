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
"""Canonical placement of mobile hydrogens and charges in conjugated nitrogen systems.

* Exocyclic imines and open conjugated chains share N-H donors.
  `_choose_imines` favours benzene rings, selected pyrazolone side-chain N-H donors,
  endocyclic double bonds and amides.
* Aromatic rings and conjugated rings stored in Kekule form use the same placement algorithm.
  `_aromatized` spells lactams aromatic on a copy and `_ring_orders` recovers their bond orders.
* Amidines and guanidines outside these rings include partially saturated cyclic amidines.
  `_amidine_systems` joins units sharing a nitrogen, which can accept only one double bond.

Ring, chain and amidine placements use a common ranking with mobile hydrogens, charges and bond orders
removed. Hydrogen and charge can move independently. In 1-methylimidazolium (`Cn1cc[nH+]c1` or
`C[n+]1cc[nH]c1`) the substituted nitrogen may take the charge alone. Each placement preserves the
formula and net charge. Local tautomer repairs are rows of `standardize_groups.tsv`.
"""
from collections.abc import Iterable, Iterator, Sequence
from itertools import combinations, product
from math import comb
from ._implicit import check_valence
from ._kekule_form import standardize_kekule
from ._protomers import _dipolar_nitrogen
from ._standardize import standardize
from ._tables import pyrazolone_preferences
from ..core import INFO, LOST, AutomorphismBudgetExceeded, LogRecord, MoleculeContainer, recording


__all__ = ['isomer_forms', 'standardize_isomers']


#: Table-qualified, as every rule id must be -- never a bare index.  Three and not one: a consumer
#: filtering the log can tell a hydrogen that moved from a ring whose bond orders were rewritten with
#: it, which is the more invasive edit even though the compound is the same either way.
_RULE = 'isomers:placement'
_RULE_KEKULE = 'isomers:kekule-placement'
_RULE_AMIDINE = 'isomers:amidine'
_RULE_AMIDINE_EZ = 'isomers:amidine-ez'
_RULE_IMINE = 'isomers:exocyclic-imine'
_RULE_CHAIN = 'isomers:chain'
_RULE_BUDGET = 'isomers:placement-budget'
_RULE_REFUSED = 'isomers:placement-refused'

#: The elements whose ring hydrogen is mobile.  O and S are absent deliberately: the classification
#: table answers must-not for them at every count, so furan's and thiophene's hydrogens never moved.
_MOBILE = frozenset((7, 15, 33))

#: Admitted into a ring system that is about to be spelled aromatic, as the lone-pair donor a furan
#: oxygen is.  Never a site: see the module docstring on enols.
_DONOR = frozenset((8, 16))

#: Per group, not per molecule: that is what makes the answer independent of the other groups.  A
#: five-site group with two protons and one charge is 30 trials, and reaching the cap is a `LOST`
#: record rather than a silent truncation.
_TRIALS_MAX = 512

#: `isomer_forms()`'s cap on the product over a molecule's systems, the drawn form included.  Two
#: imidazoles and an amidine are 2 x 2 x 2: the cap is what a polyazole is not allowed to multiply into.
_FORMS_MAX = 16


def _sites(molecule: MoleculeContainer) -> list[int]:
    """Every atom whose hydrogen or charge the ring decides.

    A non-radical N, P or As carrying at most one unit of charge and exactly two aromatic bonds.
    A fused ion may be drawn with both hydrogens on one [nH2+]. It can supply both to the search,
    which puts at most one on each two-coordinate site. Explicit hydrogens stay on their atoms.

    Cationic as well as anionic: which nitrogen of an imidazolium carries the `+` is a fact about the
    spelling and not about the ion, so it is as mobile as the hydrogen beside it.  A SUBSTITUTED nitrogen
    is a site on the charge alone: 1-methylimidazolium is drawn `Cn1cc[nH+]c1` and `C[n+]1cc[nH]c1` for
    the one ion, its `+` mobile where its hydrogen is not, which is why the two are dealt separately in
    `_choose` and why a third bond does not disqualify.

    Pure reads, and it must stay that way: the container refuses a read once an edit session is open.
    """
    out: list[int] = []
    for n in molecule.atom_numbers:
        if molecule.element_of(n) not in _MOBILE or molecule.radical_of(n):
            continue
        if molecule.charge_of(n) not in (-1, 0, 1):
            continue
        h = molecule.implicit_h_of(n)
        if h is None:
            continue
        orders = [molecule.order_of(n, m) for m in molecule.neighbors_of(n)]
        if orders.count(4) != 2 or any(o not in (1, 4) for o in orders):
            continue
        if h > 1 and not (h == 2 and len(orders) == 2 and molecule.element_of(n) == 7 and molecule.charge_of(n) == 1):
            continue
        out.append(n)
    return out


def _groups(molecule: MoleculeContainer, sites: list[int]) -> list[list[int]]:
    """The sites split by aromatic ring SYSTEM, so each system is decided on its own.

    Connected components over aromatic bonds, walked from the sites and through any atom, because two
    nitrogens of one fused system are one problem however many carbons lie between them.
    """
    marked = set(sites)
    seen = set()
    out: list[list[int]] = []
    for start in sites:
        if start in seen:
            continue
        stack = [start]
        seen.add(start)
        members = []
        while stack:
            v = stack.pop()
            if v in marked:
                members.append(v)
            for w in molecule.neighbors_of(v):
                if w not in seen and molecule.order_of(v, w) == 4:
                    seen.add(w)
                    stack.append(w)
        members.sort()
        out.append(members)
    return out


def _ranks(molecule: MoleculeContainer, sites: Iterable[int],
           bonds: Iterable[tuple[int, int]] = ()) -> dict[int, int]:
    """`atoms_order` of a copy with every site stripped -- the spelling-independent frame.

    Ranking the molecule as written cannot decide where a hydrogen goes, since the ranks depend on where
    it already is; stripped, two tautomers of one compound are the same graph and rank identically.  The
    stripped copy need not be kekulizable, nothing being asked of it but its canonical order.

    Per connected component, and that is load-bearing rather than an optimisation: `atoms_order` is a
    total order over the whole molecule, so it must separate two automorphic components, and eight
    identical pyrazoles ranked in one frame got eight different placements.  `substructure` preserves
    stable ids, so the dicts merge; ranks collide across components, harmlessly, since two groups are
    never compared with each other.

    `bonds` is stripped too, to order one.  A ring hydrogen is the whole difference between two annular
    spellings, but an amidine's is not: its C=N moves with it, so the frame must forget the double bond
    as well or the two drawings rank differently and each keeps its own.
    """
    work = molecule.copy()
    with work.edit():
        for u, v in bonds:
            work.set_order(u, v, 1)
        for n in sites:
            work.set_charge(n, 0)
            work.set_hydrogens(n, 0)
    components = work.connected_components
    if len(components) == 1:
        return work.atoms_order
    out: dict[int, int] = {}
    for component in components:
        out.update(work.substructure(component).atoms_order)
    return out


def _budget(molecule: MoleculeContainer, sites: Iterable[int]) -> tuple[int, dict[int, int]]:
    """What the sites arrived holding: how many hydrogens in total, and the multiset of their charges.

    A placement deals both back out over the same sites, which is what conserves the formula and every
    component's charge: a hydrogen and a `+` may move from one site to another and neither may be created.
    Net charge is `neutralize()`'s question and none of this pass's.

    Two budgets and not one multiset of `(hydrogens, charge)` pairs, because the two do not travel
    together: a substituted nitrogen takes a `+` and no hydrogen, so 1-methylimidazolium holds the pairs
    `(0, +1), (1, 0)` drawn one way and `(0, 0), (1, +1)` the other.  Dealing pairs could never bring
    those two drawings together; dealing one hydrogen and one `+` over the same two sites does.  The
    charge multiset rather than the net: a `+` and a `-` on one system is a charge separation, which is
    `fix_resonance()`'s to remove and never this pass's to invent.
    """
    charges: dict[int, int] = {}
    hydrogens = 0
    for n in sites:
        hydrogens += molecule.implicit_h_of(n) or 0
        q = molecule.charge_of(n)
        charges[q] = charges.get(q, 0) + 1
    return hydrogens, charges


def _deal(sites: tuple[int, ...], states: tuple[tuple, ...]):
    """Every distinct way to deal the states over the sites, as `{site: state}`.

    One state per site and every state dealt, so an assignment is a permutation of the multiset.  Both
    paths deal their charges with this, zeros included so that every site is covered; hydrogens are a
    count rather than a multiset and are chosen with `combinations` beside it on the ring path, and follow
    from the double bond on the amidine one.
    """
    if not states:
        yield {}
        return
    (state, count), rest = states[0], states[1:]
    for chosen in combinations(sites, count):
        remaining = tuple(n for n in sites if n not in chosen)
        for tail in _deal(remaining, rest):
            yield {**{n: state for n in chosen}, **tail}


def _valid_placement(work: MoleculeContainer, expected: dict[int, tuple[int, int]]) -> bool:
    """The localised trial must carry the requested H and charges at valid valences.

    A matching alone can leave a two-coordinate [N+] or three bonds on [NH-]. An unrelated
    component with a valence error does not disqualify this placement.
    """
    return (all((work.implicit_h_of(n), work.charge_of(n)) == state for n, state in expected.items())
            and not any(n in expected for n, _ in check_valence(work)))


def _admissible(molecule: MoleculeContainer, group: list[int],
                placement: dict[int, tuple[int, int]]) -> int | None:
    """How many bonds `thiele()` writes aromatic, or `None` when the placement has no valid Kekule form.

    This group's systems and not the whole molecule's: one ring nobody can kekulise (`c1cccc1`) would
    otherwise make every placement of every other ring inadmissible.

    Asking the oracle is not enough on its own, because `kekule()` repairs by design: handed a ring that
    cannot carry the hydrogens it was given, it drops one and logs it, and handed a neutral nitrogen that
    has to be a cation it charges it.  A placement that kekulises only because the kekuliser rewrote it
    is a placement of a different molecule, so the counts are read back and compared with what was asked
    for -- which is also what tells a `+` this pass placed from one the kekuliser added.  1,2,4-triazol-3-
    one taught this: protonating both nitrogens flanking its lone ring carbon leaves that carbon no
    partner for a double bond, and the relaxation hid it by taking the hydrogens away.
    """
    work = molecule.copy()
    with work.edit():
        for n, (hydrogens, charge) in placement.items():
            work.set_charge(n, charge)
            work.set_hydrogens(n, hydrogens)
    members = frozenset(group)
    # canonically: the count `thiele()` gives depends on the form, and ranking placements by a count
    # that follows the atom order would place the hydrogen by the atom order
    if any(members.intersection(system) for system in work.kekule(canonical=True).unresolved):
        return None
    if not _valid_placement(work, placement):
        return None
    work.thiele()
    return work.aromatic_bond_count


def _placed(molecule: MoleculeContainer, states: dict[int, tuple[int, int]],
            orders: Sequence[tuple[int, int, int]] = ()) -> tuple[bytes, int, bytes]:
    """Rank a placement by constitution, surviving signs and finally the stereo identity.

    The tie-break after the rank key.  `atoms_order` is a partition and not a permutation, so on a
    symmetric skeleton two placements that no automorphism relates can share every rank -- porphine's
    two N-H on adjacent and on opposite pyrroles -- and the first one enumerated, which follows the atom
    order, would win. On identical constitutions prefer keeping a configured bond. Moving an
    oxime C=N onto a symmetry-equivalent nitrogen would otherwise needlessly discard E/Z.
    """
    work = molecule.copy()
    with work.edit() as edit:
        for u, v, order in orders:
            edit.set_order(u, v, order)
        for n, (hydrogens, charge) in states.items():
            edit.set_charge(n, charge)
            edit.set_hydrogens(n, hydrogens)
    signed = work.canonical_bytes
    cleared = work.clean_stereo()
    return work.canonical_bytes, -len(cleared.get('parities', ())), signed


def _choose(molecule: MoleculeContainer, group: list[int], ranks: dict[int, int]):
    """The canonical placement for one group, `None` when nothing must move, `'budget'` when too big.

    The hydrogens and the charges are read off the group rather than assumed, and dealt back over it.  The
    key is the aromatic bond count `thiele()` gives the placement, most first, then the hydrogens beside a
    C=O or C=S carbon, then the hydrogens on five-membered rings, each most first, then the sorted ranks
    of the sites holding the hydrogens, then of those holding each charge in turn, and last the canonical
    bytes of the placed molecule (`_placed`), which leaves no tie for the enumeration order to break.

    A lactam N-H sits next to its carbonyl: 6-methylpyrimidin-4(3H)-one, not its 1H form.  An azole N-H
    outranks an azine N-H whenever both forms are equally aromatic, so every 7-azaindole reads 1H
    (`c1cnc2[nH]ccc2c1`), its carboxylic acid too.  Ring size and bond order are graph facts, so both
    terms are as spelling-independent as the ranks after them.

    Aromaticity leads because a fused system spelled aromatic joins rings a hydrogen cannot cross for
    free: pyrido[4,3-d]pyrimidine-2,4-dione `O=C1NC(=O)c2cnccc2N1` with its N1-H moved onto the pyridine
    N kekulises, as a quinoid imine with no pyridine sextet.  Only nitrogen sites deal here and `thiele()`
    leaves a lactam non-aromatic, so the term never weighs an enol against its ketone.

    A hydrogen deals over the sites with two heavy neighbours and a charge over all of them, which is the
    whole difference a substituted nitrogen makes.  That much is not left to the oracle: `kekule()` decides
    bond orders and not valences, and it will happily find a Kekule form for a 1-methylpyrazolium whose
    hydrogen was put on its methylated nitrogen -- four bonds on a neutral nitrogen, kekulised and
    over-valent.
    """
    hydrogens, charges = _budget(molecule, group)
    carriers = [n for n in group if len(tuple(molecule.neighbors_of(n))) == 2]
    order = tuple((q, charges[q]) for q in sorted(charges))
    trials, rest = comb(len(carriers), hydrogens), len(group)
    for _, count in order:
        trials *= comb(rest, count)
        rest -= count
        if trials > _TRIALS_MAX:
            return 'budget'
    if trials == 1:
        return None                       # one way to deal them: there is no distribution to choose
    signs = [q for q in sorted(charges) if q]
    azole = {n for n in carriers if 5 in molecule.ring_sizes_of(n)}
    lactam = {n for n in carriers
              if any(any(molecule.order_of(c, x) == 2 and molecule.element_of(x) in _DONOR
                         for x in molecule.neighbors_of(c)) for c in molecule.neighbors_of(n))}
    current = {n: (molecule.implicit_h_of(n) or 0, molecule.charge_of(n)) for n in group}
    best = None
    tied: list[dict[int, tuple[int, int]]] = []
    for protonated in combinations(carriers, hydrogens):
        for dealt in _deal(tuple(group), order):
            placement = {n: (1 if n in protonated else 0, dealt[n]) for n in group}
            aromatic = _admissible(molecule, group, placement)
            if aromatic is None:
                continue
            key = [[-aromatic, -sum(n in lactam for n in protonated), -sum(n in azole for n in protonated)],
                   sorted(ranks[n] for n in protonated)]
            key.extend(sorted(ranks[n] for n in group if dealt[n] == q) for q in signs)
            if best is None or key < best:
                best, tied = key, [placement]
            elif key == best:
                tied.append(placement)
    if best is None:
        return None
    if len(tied) == 1:
        return None if tied[0] == current else tied[0]
    keys = [_placed(molecule, p) for p in tied]      # one identity per placement: each is a whole molecule
    least = min(keys)
    chosen = tied[keys.index(least)]
    if chosen == current:
        return None
    here = keys[tied.index(current)] if current in tied else _placed(molecule, current)
    return None if here == least else chosen


# ---------------------------------------------------------------------------------------------------
# The kekule ring systems.  A lactam is stored non-aromatic on purpose, so the sites above cannot see
# it; rather than a second placement algorithm the system is spelled aromatic on a working copy and
# handed to the one above.
# ---------------------------------------------------------------------------------------------------

def _ring_systems(molecule: MoleculeContainer) -> list[tuple[frozenset[int], tuple[tuple[int, int], ...]]]:
    """Ring systems as `(atoms, ring bonds)` after cutting the saturated carbons.

    A fused saturated ring can put a C=N outside a conjugated cycle. Recompute cycles after the cut
    so only the pyridine of tetrahydronaphthyridine remains. A partially saturated cyclic amidine
    with no such cycle is then placed by the amidine pass.
    """
    rings = molecule.sssr
    members = {n for ring in rings for n in ring}
    saturated = {n for n in members if molecule.element_of(n) == 6 and molecule.hybridization_of(n) == 1}
    if saturated:
        if len(rings) == 1 or len(members) - len(saturated) < 3:
            return []
        rings = molecule.substructure(members - saturated).sssr

    adjacency: dict[int, set] = {}
    for ring in rings:
        for i, a in enumerate(ring):
            b = ring[i - 1]
            adjacency.setdefault(a, set()).add(b)
            adjacency.setdefault(b, set()).add(a)
    seen = set()
    out = []
    for start in adjacency:
        if start in seen:
            continue
        stack, atoms = [start], set()
        seen.add(start)
        while stack:
            v = stack.pop()
            atoms.add(v)
            for w in adjacency[v]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        system = frozenset(atoms)
        if _conjugated(molecule, system):
            out.append((system, tuple(sorted((a, b) for a in atoms for b in adjacency[a] if a < b))))
    return out


def _conjugated(molecule: MoleculeContainer, atoms: frozenset[int]) -> bool:
    """Is every atom of this system sp2, holding either one double bond or a lone pair?

    Conjugation is invariant under an N-H shift. Requiring a C=C instead would switch a triazinone
    between the ring and amidine passes according to which tautomer arrived. A saturated carbon is
    never part of the matching, so barbituric acid keeps its CH2.

    An atom already carrying an aromatic bond is passed over: it belongs to an aromatic system, whose
    own gates are `_sites`, and its valence bookkeeping is the one `kekule()` owns.  That is what lets a
    part-aromatic fused system -- guanine's imidazole beside its pyrimidinone -- be decided as one.
    """
    for n in atoms:
        if molecule.radical_of(n):
            return False
        h = molecule.implicit_h_of(n)
        if h is None:
            return False
        orders = [molecule.order_of(n, m) for m in molecule.neighbors_of(n)]
        if any(o not in (1, 2, 4) for o in orders):
            return False                  # a triple or a dative bond is not this shape
        if molecule.charge_of(n):
            # A substituted pyridinium participates in the matching with its charge fixed.
            if (molecule.charge_of(n) == 1 and molecule.element_of(n) == 7 and not h and len(orders) == 3
                    and (4 in orders or orders.count(2) == 1)):
                continue
            return False
        if 4 in orders:
            continue
        element = molecule.element_of(n)
        doubles = orders.count(2)
        if element == 6:
            if doubles != 1 or len(orders) + h != 3:
                return False              # exactly one double bond, and nothing sp3
        elif element in _MOBILE:
            if doubles > 1 or len(orders) + h != (2 if doubles else 3):
                return False              # `=N-` accepts a hydrogen, `-NH-` and `-N(C)-` donate one
        elif element in _DONOR:
            if doubles or len(orders) != 2 or h:
                return False              # a ring oxygen or sulfur lends its lone pair, as furan does
        else:
            return False
    return True


def _aromatized(molecule: MoleculeContainer, rings):
    """A working copy with every eligible kekule ring system spelled aromatic.

    Returns `(copy, systems)` with `(atoms, ring bonds, was partly aromatic)` per system, or
    `(None, ())` when none qualifies.  Systems are taken one at a time and each is verified before it is
    kept: the aromatic spelling has to kekulise back and has to leave every hydrogen count where it was.
    A system the core cannot carry that way is skipped, never forced -- and skipping one does not cost
    the others.
    """
    candidates = []
    for atoms, bonds in rings:
        rewrite = tuple(b for b in bonds if molecule.order_of(*b) != 4)
        if not rewrite:
            continue
        if sum(molecule.element_of(n) in _MOBILE and len(tuple(molecule.neighbors_of(n))) == 2
               for n in atoms) < 2:
            continue                       # one candidate nitrogen is one placement; there is no choice
        candidates.append((atoms, bonds, rewrite))
    if not candidates:
        return None, ()

    work = molecule.copy()
    taken = []
    for atoms, bonds, rewrite in candidates:
        probe = work.copy()
        expected = {n: (molecule.implicit_h_of(n), molecule.charge_of(n)) for n in atoms}
        with probe.edit():
            for u, v in rewrite:
                probe.set_order(u, v, 4)
            for n, (h, _) in expected.items():
                probe.set_hydrogens(n, h)
        # the count is restored explicitly above and re-read here: an aromatic pnictogen whose class the
        # ring decides answers `unknown`, and an unknown is not a placement anybody may choose.
        check = probe.copy()
        if check.kekule().unresolved:
            continue
        if not _valid_placement(check, expected):
            continue
        work = probe
        taken.append((atoms, bonds, len(bonds) != len(rewrite)))
    return (work, tuple(taken)) if taken else (None, ())


# ---------------------------------------------------------------------------------------------------
# Amidines and guanidines outside the conjugated rings, and imines sharing a hydrogen with a ring.
# ---------------------------------------------------------------------------------------------------

def _amidine_carbon(molecule: MoleculeContainer, n: int, ring_path: frozenset[int]) -> bool:
    """A neutral, non-radical sp2 carbon holding exactly one double bond, or a sulfonimidamide sulfur, outside
    every ring system the ring path decides.

    Carbon-local, so it can be answered before any nitrogen is classified: `_amidine_site` needs the
    carbon set and `_amidines` closes the loop between the two.  A ring carbon is one too -- a cyclic
    guanidine of a triazinane is an amidine whose ring no aromatic placement reaches.
    """
    if molecule.element_of(n) not in (6, 16) or n in ring_path:
        return False
    if molecule.charge_of(n) or molecule.radical_of(n):
        return False
    h = molecule.implicit_h_of(n)
    if h is None:
        return False
    neighbors = tuple(molecule.neighbors_of(n))
    orders = [molecule.order_of(n, m) for m in neighbors]
    if any(o not in (1, 2) for o in orders):
        return False
    if molecule.element_of(n) == 16:
        # a sulfonimidamide, RS(=O)(=NR')NR'': its S=O stays, and the one S=N moves as an amidine C=N does
        doubles = [m for m, o in zip(neighbors, orders) if o == 2]
        return (not h and len(neighbors) == 4 and len(doubles) == 2
                and sorted(molecule.element_of(m) for m in doubles) == [7, 8])
    if orders.count(2) != 1:
        return False
    return len(neighbors) + h == 3


def _amidine_site(molecule: MoleculeContainer, n: int, carbon: int, carbons: set[int],
                  excluded: frozenset[int]) -> bool:
    """A nitrogen whose hydrogen count is decided by whether it takes this carbon's double bond.

    Non-radical, carrying at most one unit of charge, at most three heavy neighbours, and no multiple bond
    of its own anywhere else, which is what keeps a nitro or an azo group out.  A double bond to another
    amidine carbon is the one exception: that bond is mobile too, so the site set of a biguanide's bridge is
    the same whichever of the two carbons the drawing happened to put it on, which is what makes both
    drawings rank in one frame.

    A charged nitrogen is a site like any other, and its charge is placed with the double bond: which
    nitrogen of a guanidinium holds the `+` follows from which one holds the hydrogen.  Room is a question
    for the valence identity in `_choose_amidines` and not for a neighbour count, and it has to be: a
    tertiary nitrogen has no room for a hydrogen at all neutral, one as a cation, so gating on the count
    would make metformin's site set depend on where its `+` was drawn.  Four heavy neighbours is the count
    that decides, holding neither hydrogen nor double bond under any charge in range.
    """
    if molecule.element_of(n) != 7 or n in excluded:
        return False
    charge = molecule.charge_of(n)
    if charge not in (-1, 0, 1) or molecule.radical_of(n):
        return False
    if molecule.implicit_h_of(n) is None or molecule.hybridization_of(n) not in (1, 2):
        # In particular, neither a triple bond nor the two C=N bonds of C=[N+]=C can be reassigned.
        return False
    neighbors = tuple(molecule.neighbors_of(n))
    if len(neighbors) > 3 or molecule.order_of(n, carbon) not in (1, 2):
        return False
    # A shift onto a metal ligand can turn the M-N bond into a dative contact on the next
    # repair pass. Recomputing the ligand's valence would then add another hydrogen.
    if any(molecule.atom(m).is_metal for m in neighbors):
        return False
    # Adjacent opposite charges in an azide, nitrile imine or nitrone belong to the dipole.
    # A single N-N bond in R-[N-]-[N+]#N does not make the first nitrogen an amidine site.
    if charge and _dipolar_nitrogen(molecule, n):
        return False
    return all(molecule.order_of(n, m) == 1 or (molecule.order_of(n, m) == 2 and m in carbons)
               for m in neighbors if m != carbon)


def _retains_geometry(molecule: MoleculeContainer, carbon: int, n: int) -> bool:
    """Oximes and amidrazones carry E/Z when the chosen tautomer retains their C=N."""
    neighbors = {molecule.element_of(m) for m in molecule.neighbors_of(n)}
    return 8 in neighbors or (7 in neighbors and molecule.element_of(carbon) == 6
                              and sum(molecule.element_of(m) == 7 for m in molecule.neighbors_of(carbon)) < 3)


def _amidines(molecule: MoleculeContainer, ring_path: frozenset[int] = frozenset(), *,
              keep_geometry: bool = False) -> list[tuple[int, list[int]]]:
    """`(carbon, its mobile nitrogens)` per amidine or guanidine unit, acyclic or in a ring.

    No atom of `ring_path`, the ring systems `_aromatized` hands the ring path, on either count, so an
    amidine unit never overlaps one and the two answers cannot contradict each other.

    A unit is kept only when its one double bond lands on a site -- which is what an amide's C=O fails --
    and dropping a carbon can take a site away from its neighbour, so the two halves are iterated to a
    fixed point rather than computed once.  One site is a unit: the acceptor is forced, but a forced
    acceptor still denies a shared nitrogen to the unit next to it.
    """
    carbons = {n for n in molecule.atom_numbers if _amidine_carbon(molecule, n, ring_path)}
    if not carbons:
        return []
    # The placement equations conserve H only for a valid starting count.
    excluded = ring_path.union(n for n, _ in check_valence(molecule))
    carbons.difference_update(excluded)
    if keep_geometry:
        # Reaction forms retain configured oximes and amidrazones. Standardization needs
        # the same set of mobile sites for ranking with or without the drawing's signs.
        carbons = {c for c in carbons if not any(
            molecule.element_of(n) == 7 and molecule.order_of(c, n) == 2
            and (molecule.parity_of(n) or molecule.parity_of(c)) and _retains_geometry(molecule, c, n)
            for n in molecule.neighbors_of(c))}
    while True:
        sites = {c: sorted(m for m in molecule.neighbors_of(c) if _amidine_site(molecule, m, c, carbons, excluded))
                 for c in carbons}
        dropped = {c for c in carbons if not any(molecule.order_of(c, m) == 2 for m in sites[c])}
        if not dropped:
            return [(c, sites[c]) for c in sorted(carbons)]
        carbons -= dropped


def _carbohydrazide(molecule: MoleculeContainer, carbon: int, neighbors, partner: int) -> bool:
    """Couple the N-N groups of a monosubstituted carbohydrazide or thiocarbohydrazide.

    HN=N-C(=S)-NH-NH-R can pass through HN=N-C(SH)=N-NH-R and H2N-N=C(SH)-N=N-R.
    The net transfer of two hydrogens leaves the C=S and both C-N bonds fixed.
    """
    if len(neighbors) != 3 or molecule.implicit_h_of(carbon) != 0 or len(tuple(molecule.neighbors_of(partner))) != 1:
        return False
    ends = []
    for n in neighbors:
        if n == partner:
            continue
        if molecule.element_of(n) != 7 or molecule.order_of(carbon, n) != 1:
            return False
        outer = [m for m in molecule.neighbors_of(n) if m != carbon]
        if len(outer) != 1 or molecule.element_of(outer[0]) != 7:
            return False
        ends.append(len(tuple(molecule.neighbors_of(outer[0]))))
    return sorted(ends) == [1, 2]


def _chain_atom(molecule: MoleculeContainer, n: int, *, allow_oxime: bool = False) -> bool:
    """A carbon or nitrogen that can pass a double bond along a conjugated chain."""
    element = molecule.element_of(n)
    if element not in (6, 7) or molecule.charge_of(n) or molecule.radical_of(n):
        return False
    neighbors = tuple(molecule.neighbors_of(n))
    orders = [molecule.order_of(n, m) for m in neighbors]
    if any(o not in (1, 2) for o in orders):
        return False
    if 2 in orders:
        # A fixed double bond cannot relay a hydrogen. Leave azides, diazo groups and the ends
        # of cumulated systems such as N=C=O outside the placement search.
        partner = neighbors[orders.index(2)]
        if (molecule.charge_of(partner) or molecule.radical_of(partner)
                or molecule.hybridization_of(partner) not in (2, 4)):
            return False
        if element == 6 and molecule.element_of(partner) in _DONOR:
            return _carbohydrazide(molecule, n, neighbors, partner)
        if molecule.element_of(partner) not in (6, 7):
            return False
    if element == 6:
        return orders.count(2) == 1 and molecule.implicit_h_of(n) == 3 - len(neighbors)
    if len(neighbors) > 2 or molecule.implicit_h_of(n) != 3 - sum(orders):
        return False
    for m in neighbors:
        if molecule.element_of(m) in (1, 6, 7):
            continue
        if molecule.element_of(m) == 16:     # sulfonamide
            if sum(molecule.element_of(x) == 8 and molecule.order_of(m, x) == 2 for x in molecule.neighbors_of(m)) == 2:
                continue
        if molecule.element_of(m) == 8 and not molecule.charge_of(m) and not molecule.radical_of(m):
            # Open chains and pyrazolone side chains need the same sites from either drawing.
            # Other exocyclic oximes keep their C=N.
            if allow_oxime or (molecule.implicit_h_of(m) == 1 and molecule.implicit_h_of(n) == 1):
                continue
        return False
    return True


def _open_chains(molecule: MoleculeContainer):
    """The acyclic C/N trees that can carry an N-H shift beyond a local amidine.

    Begin at an imine or azo nitrogen. Ring atoms belong to the exocyclic and ring passes.
    """
    seen = set()
    for n in molecule.atom_numbers:
        if (n in seen or molecule.element_of(n) != 7 or molecule.hybridization_of(n) != 2
                or molecule.in_ring_of(n) or not _chain_atom(molecule, n, allow_oxime=True)):
            continue
        queue, links = [n], []
        seen.add(n)
        for u in queue:
            for v in molecule.neighbors_of(u):
                if v in seen or molecule.in_ring_of(v) or not _chain_atom(molecule, v, allow_oxime=True):
                    continue
                seen.add(v)
                queue.append(v)
                links.append((u, v, molecule.order_of(u, v)))
        # Alternating C-N bonds alone belong to the amidine pass, including chains of biguanides.
        if (any(molecule.element_of(u) == 7 and molecule.hybridization_of(u) == 1 for u in queue)
                and any(molecule.element_of(u) == molecule.element_of(v) for u, v, _ in links)):
            yield queue, (), links, {}


def _benzene_rings(molecule: MoleculeContainer, atoms):
    """Six-carbon rings that can alternate between benzenoid and quinoid forms."""
    for ring in molecule.sssr:
        if len(ring) == 6 and all(n in atoms and molecule.element_of(n) == 6 for n in ring):
            yield tuple((n, ring[i - 1]) for i, n in enumerate(ring))


def _has_pyrazolone_ring(molecule: MoleculeContainer, atoms) -> bool:
    """Screen for a possible pyrazolone using only the ring skeleton."""
    return any(len(ring) == 5 and all(n in atoms for n in ring) and sum(molecule.element_of(n) == 7 for n in ring) == 2
               for ring in molecule.sssr)


def _pyrazolone_sites(molecule: MoleculeContainer):
    """Find eligible C4 side chains after aromatization."""
    for query, numbers in pyrazolone_preferences():
        for mapping in query.get_mapping(molecule):
            yield tuple(mapping[n] for n in numbers)


def _imine_systems(molecule: MoleculeContainer, rings):
    """Contract each conjugated ring system to one vertex. Its links to other vertices form a tree.

    Start at a ring with an exocyclic double bond, a fused quinoid, or a pyrazolone with an eligible
    C4 side chain. Walk the attached conjugated chains and other rings competing for the same hydrogen.
    """
    blocks = {min(atoms): (atoms, bonds) for atoms, bonds in rings}
    owner = {n: root for root, (atoms, _) in blocks.items() for n in atoms}
    preferred_carbons, donors = set(), set()
    if blocks and _has_pyrazolone_ring(molecule, owner):
        # The aryl substituent can arrive in Kekule form outside canonicalize().
        probe = molecule.copy()
        probe.thiele()
        for carbon, _, donor, _, _ in _pyrazolone_sites(probe):
            preferred_carbons.add(carbon)
            donors.add(donor)
    seen = set()
    for root, (ring, edges) in blocks.items():
        if root in seen:
            continue
        # A fused quinoid can regain a benzene ring by forming an exocyclic imine.
        quinoid = len(edges) > len(ring) and any(
            any(molecule.order_of(*edge) != 4 for edge in cycle) for cycle in _benzene_rings(molecule, ring))
        if ring.isdisjoint(preferred_carbons) and not any(
                x not in ring and ((molecule.order_of(c, x) == 2 and molecule.element_of(x) in (6, 7))
                                   or (quinoid and molecule.element_of(x) == 7))
                for c in ring if molecule.element_of(c) == 6 for x in molecule.neighbors_of(c)):
            continue
        queue, parents = [root], {root: None}
        seen.add(root)
        atoms, bonds, links = set(), [], []
        cyclic = False
        for node in queue:
            members, edges = blocks.get(node, ((node,), ()))
            atoms.update(members)
            bonds.extend(edges)
            for u in members:
                if node in blocks and molecule.element_of(u) != 6:
                    continue
                for v in molecule.neighbors_of(u):
                    other = owner.get(v, v)
                    if other == node or (u, v) == parents[node] or molecule.order_of(u, v) not in (1, 2):
                        continue
                    if other in blocks:
                        if molecule.element_of(v) != 6:
                            continue
                    elif not _chain_atom(molecule, v, allow_oxime=v in donors):
                        continue
                    if other in parents:
                        cyclic = True
                        continue
                    parents[other] = (v, u)
                    seen.add(other)
                    queue.append(other)
                    links.append((u, v, molecule.order_of(u, v)))
        if links and not cyclic:
            yield atoms, bonds, links, owner


def _link_orders(molecule: MoleculeContainer, owner, links, counts):
    """The unique chain bond changes for these N-H counts, or None for an impossible placement.

    In any branch, an internal bond contributes twice to the sum of valences. The bond to the
    parent must therefore flip exactly when the change in hydrogen count is odd. Check each chain
    atom's valence on the way back to the root. The kekuliser checks the ring vertices.
    """
    delta = {}
    for n, h in counts.items():
        node = owner.get(n, n)
        delta[node] = delta.get(node, 0) + h - molecule.implicit_h_of(n)
    flips = []
    for u, v, order in reversed(links):
        child, parent = owner.get(v, v), owner.get(u, u)
        d = delta.get(child, 0)
        if d % 2:
            flips.append((u, v, 3 - order))
            d += 3 - 2 * order
            delta[parent] = delta.get(parent, 0) + 3 - 2 * order
        if d and v not in owner:
            return None
    if not owner and delta.get(links[0][0]):
        return None                       # the root of an open chain also has a fixed valence
    return flips


def _amide_sites(molecule: MoleculeContainer, sites: Iterable[int]):
    """Nitrogens bonded to a carbonyl, thiocarbonyl or sulfonyl group."""
    def acyl_or_sulfonyl(c):
        return molecule.element_of(c) in (6, 16) and any(
            molecule.element_of(x) in _DONOR and molecule.order_of(c, x) == 2 for x in molecule.neighbors_of(c))

    return {n for n in sites if any(acyl_or_sulfonyl(c) for c in molecule.neighbors_of(n))}


def _imine_ends(molecule: MoleculeContainer, sites: Iterable[int]):
    """Nitrogens which form an oxime or a hydrazone when assigned a C=N."""
    oxime, hydrazone = set(), set()
    for n in sites:
        for m in molecule.neighbors_of(n):
            if molecule.element_of(m) == 8:
                oxime.add(n)
            elif molecule.element_of(m) == 7:
                hydrazone.add(n)
    return oxime, hydrazone


def _chain_key(trial: MoleculeContainer, sites: Iterable[int], oxime: set[int], hydrazone: set[int], targets):
    """Keep amide N-H, then oxime and hydrazone C=N, then terminal amino groups."""
    carbonyls = 0
    if targets:
        # Score the amide or ketone the table can produce. Only the N-H shift is written
        # to the original. The functional group rule owns the O-H or S-H shift.
        trial = trial.copy()
        standardize(trial)
        carbonyls = sum(trial.order_of(c, x) == 2 for c, x in targets)
        if not carbonyls:
            return None
    amino = 0
    amines = set()
    imines = set()
    for n in sites:
        if trial.hybridization_of(n) == 1:
            amino += trial.total_h_of(n) == 2
            amines.add(n)
        elif any(trial.element_of(m) == 6 and trial.order_of(n, m) == 2 for m in trial.neighbors_of(n)):
            imines.add(n)
    return -carbonyls, -len(_amide_sites(trial, amines)), -len(imines & oxime), -len(imines & hydrazone), -amino


def _choose_imines(molecule: MoleculeContainer, atoms, bonds, links, owner, ranks, enols):
    """Resolve all the competing N-H sites of one chain or ring system together."""
    fixed = {n: 2 - len(tuple(molecule.neighbors_of(n))) for n in atoms if molecule.element_of(n) == 7}
    fixed = {n: h for n, h in fixed.items() if h >= 0 and molecule.implicit_h_of(n) in (h, h + 1)}
    total = sum(molecule.implicit_h_of(n) - h for n, h in fixed.items())
    if not total or total == len(fixed):
        return None
    if comb(len(fixed), total) > _TRIALS_MAX:
        return 'budget'

    expected = {n: (molecule.implicit_h_of(n), molecule.charge_of(n)) for n in atoms}
    if bonds:
        # A lactam may need to give up its N-H to let a ring C=N take a methylene hydrogen.
        # The ring pass places it after the repair. Only pendant amides break this tie.
        amides = _amide_sites(molecule, (n for n in fixed if not molecule.in_ring_of(n)))
        benzenes = tuple(_benzene_rings(molecule, atoms))
        check_pyrazolones = _has_pyrazolone_ring(molecule, atoms)
        fused = len(bonds) > len(atoms.intersection(owner))
    else:
        oxime, hydrazone = _imine_ends(molecule, fixed)
        targets = [(c, x) for c, x in enols if c in atoms]
    best = chosen = tie = None
    for occupied in combinations(fixed, total):
        counts = {n: h + (n in occupied) for n, h in fixed.items()}
        flips = _link_orders(molecule, owner, links, counts)
        if flips is None:
            continue
        trial = molecule.copy()
        trial.clean_stereo()
        with trial.edit() as edit:
            for u, v, order in flips:
                edit.set_order(u, v, order)
            for n, h in counts.items():
                edit.set_hydrogens(n, h)
        if bonds:
            result = trial.kekule(aromatic_bonds=bonds, canonical=True)
            if result.unresolved or any(r.severity != INFO for r in result.log):
                continue
        expected.update((n, (h, 0)) for n, h in counts.items())
        if not _valid_placement(trial, expected):
            continue
        if bonds:
            # A matching can lend the double bonds of a small ring to a fused larger
            # one. Score the same Kekule form that canonicalization will store.
            if fused:
                standardize_kekule(trial)
            trial.thiele()
            aromatic = sum(all(trial.order_of(*edge) == 4 for edge in ring) for ring in benzenes)
            # A quinoid substituent can become aryl only after this trial's N-H shift.
            sites = _pyrazolone_sites(trial) if check_pyrazolones else ()
            preferred = {c for c, x, donor, ring_n, ring_c in sites
                         if atoms.issuperset((c, x, donor, ring_n, ring_c))
                         and trial.order_of(c, x) == 2 and trial.implicit_h_of(donor)
                         and trial.order_of(ring_n, ring_c) == 2}
            exocyclic = sum(trial.order_of(u, v) == 2 for u, v, _ in links if u in owner or v in owner)
            preference = (-aromatic, -len(preferred), exocyclic, -trial.aromatic_bond_count,
                          -sum(n in amides for n in occupied))
            moved = any(u in owner or v in owner for u, v, _ in flips)
        else:
            score = _chain_key(trial, counts, oxime, hydrazone, targets)
            if score is None:
                continue
            preference = score, sorted(ranks[n] for n in occupied)
            # The amidine pass owns the remaining C-N choices at a fixed C-C and N-N pattern.
            moved = any(molecule.element_of(u) == molecule.element_of(v) for u, v, _ in flips)
        if best is None or preference < best:
            best, chosen, tie = preference, (counts, flips, trial, moved), None
        elif preference == best:
            # Only ties need the whole constitution. Ignore signs that can disappear
            # with a shift, and transfer only the winning orders to the original.
            if tie is None:
                tie = chosen[2].canonical_bytes, chosen[3]
            key = trial.canonical_bytes, moved
            if key < tie:
                chosen, tie = (counts, flips, trial, moved), key
    return chosen[:3] if chosen and chosen[3] else None


def _imine_handover(molecule: MoleculeContainer, systems, lines: list, ranks=None, enols=()) -> bool:
    """Write the selected exocyclic or open-chain shifts one system at a time."""
    changed = False
    for atoms, bonds, links, owner in systems:
        try:
            answer = _choose_imines(molecule, atoms, bonds, links, owner, ranks, enols)
        except AutomorphismBudgetExceeded:
            answer = 'budget'
        if answer is None:
            continue
        if answer == 'budget':
            lines.append((_RULE_BUDGET, tuple(sorted(atoms)), 'conjugated imine placement exceeded its search budget'))
            continue

        counts, flips, trial = answer
        orders = [(u, v, trial.order_of(u, v)) for u, v in bonds if trial.order_of(u, v) != molecule.order_of(u, v)]
        gained = sorted(n for n in counts if counts[n] > molecule.implicit_h_of(n))
        donors = sorted(n for n in counts if counts[n] < molecule.implicit_h_of(n))
        carbons = sorted(n for u, v, order in flips if order == 1 for n in (u, v) if n in owner)
        with molecule.edit():
            for u, v, order in orders + flips:
                molecule.set_order(u, v, order)
            for n, h in counts.items():
                molecule.set_hydrogens(n, h)
        rule = _RULE_IMINE if bonds else _RULE_CHAIN
        lines.append((rule, tuple(gained + carbons + donors), f'nitrogen(s) {tuple(gained)} took hydrogen '
                      f'from nitrogen(s) {tuple(donors)} in the conjugated system'))
        changed = True
    return changed


def _amidine_systems(groups: list[tuple[int, list[int]]]) -> list[list[tuple[int, list[int]]]]:
    """The units merged where they share a nitrogen -- one system per connected component.

    A bridging nitrogen accepts one C=N and not two, so two units sharing one are not independent and a
    biguanide decided as two amidines puts a double bond on its bridge twice.
    """
    owners: dict[int, list[int]] = {}
    for carbon, sites in groups:
        for n in sites:
            owners.setdefault(n, []).append(carbon)
    lookup = dict(groups)
    seen: set[int] = set()
    out = []
    for start, _ in groups:
        if start in seen:
            continue
        stack, members = [start], []
        seen.add(start)
        while stack:
            c = stack.pop()
            members.append(c)
            for n in lookup[c]:
                for other in owners[n]:
                    if other not in seen:
                        seen.add(other)
                        stack.append(other)
        members.sort()
        out.append([(c, lookup[c]) for c in members])
    return out


def _choose_amidines(molecule: MoleculeContainer, unit: list[tuple[int, list[int]]],
                     ranks: dict[int, int]):
    """`({carbon: acceptor}, {site: charge})` for one system, `None` when it already has it, `'budget'`
    when too big.

    A nitrogen with charge `q` and `d` heavy neighbours carries `3 + q - d` hydrogens single-bonded and
    `2 + q - d` double-bonded, so with the charges dealt the total over the system is fixed whichever
    nitrogens accept and there is nothing to prove admissible -- only a count no nitrogen can carry to
    reject.  What has to be enforced is that each nitrogen accepts at most once, which makes an assignment
    a perfect matching of the carbons onto their sites.

    A ring makes the candidate graph cyclic, so two assignments can share an acceptor set; the canonical
    bytes that close the key tell them apart. Prefer endocyclic C=N, then keep an amide N-H
    and prefer oxime and hydrazone C=N as on open chains. Break ties by the ranks of the nitrogens
    keeping a hydrogen, the ranks holding each charge, then the canonical bytes (`_placed`).
    """
    carbons = [c for c, _ in unit]
    all_sites = sorted({n for _, sites in unit for n in sites})
    degrees = {n: len(tuple(molecule.neighbors_of(n))) for n in all_sites}
    current = {c: next((n for n in sites if molecule.order_of(c, n) == 2), None) for c, sites in unit}
    # a nitrogen already holding two C=N is over-valent, and repairing one is `standardize()`'s job
    if len(set(current.values())) != len(current):
        return None
    charged = {n: molecule.charge_of(n) for n in all_sites}
    counts: dict[int, int] = {}
    for n in all_sites:
        counts[charged[n]] = counts.get(charged[n], 0) + 1
    order = tuple((charge, counts[charge]) for charge in sorted(counts))

    trials, rest = 1, len(all_sites)
    for _, count in order:
        trials *= comb(rest, count)
        rest -= count
    for _, sites in unit:
        trials *= len(sites)
    if trials > _TRIALS_MAX:
        return 'budget'

    lactam = {n for n in all_sites if any(
        c not in carbons and any(molecule.order_of(c, x) == 2 and molecule.element_of(x) in (8, 16)
                                 for x in molecule.neighbors_of(c))
        for c in molecule.neighbors_of(n))}
    oxime, hydrazone = _imine_ends(molecule, all_sites)
    endocyclic = {(c, n) for c, sites in unit for n in sites if molecule.bond_in_ring(c, n)}
    # In a dihydropyrimidine the N-H beside the ring C=C is the 1,4 form. Both
    # alternatives have an endocyclic C=N, independent of the substituents.
    enamine = {n for n in all_sites if any(
        c not in carbons and molecule.element_of(c) == 6 and molecule.bond_in_ring(n, c)
        and any(molecule.element_of(x) == 6 and molecule.order_of(c, x) == 2 and molecule.bond_in_ring(c, x)
                for x in molecule.neighbors_of(c)) for c in molecule.neighbors_of(n))}
    best = None
    tied: list[tuple[dict[int, int], dict[int, int]]] = []
    for charges in _deal(tuple(all_sites), order):
        free = {n: 3 + charges[n] - degrees[n] for n in all_sites}
        for choice in product(*(sites for _, sites in unit)):
            taken = frozenset(choice)
            if len(taken) != len(choice):
                continue                  # two carbons cannot share one acceptor
            if any(free[n] < (1 if n in taken else 0) for n in all_sites):
                continue                  # a nitrogen asked for a hydrogen it cannot carry
            key = [[-sum((c, n) in endocyclic for c, n in zip(carbons, choice)),
                    -len(lactam - taken), -len(oxime & taken), -len(hydrazone & taken), -len(enamine - taken)],
                   sorted(ranks[n] for n in all_sites if n not in taken)]
            key.extend(sorted(ranks[n] for n in all_sites if charges[n] == charge)
                       for charge, _ in order)
            if best is None or key < best:
                best, tied = key, [(dict(zip(carbons, choice)), charges)]
            elif key == best:
                tied.append((dict(zip(carbons, choice)), charges))
    if best is None:
        return None
    if len(tied) == 1:
        chosen = tied[0]
    else:
        keys = [_placed(molecule, *_amidine_edits(molecule, unit, *t)) for t in tied]
        least = min(keys)
        chosen = tied[keys.index(least)]
        drawn = (current, charged)
        here = keys[tied.index(drawn)] if drawn in tied else _placed(
            molecule, *_amidine_edits(molecule, unit, current, charged))
        if here == least:
            return None
    if chosen == (current, charged):
        return None
    return chosen


def _amidine_edits(molecule: MoleculeContainer, unit: list[tuple[int, list[int]]],
                   accepted: dict[int, int], charges: dict[int, int]):
    """`(states, orders)` for `_placed`: what writing this assignment sets, as `_place_amidines` writes it."""
    acceptors = frozenset(accepted.values())
    sites = {n for _, s in unit for n in s}
    states = {n: ((2 if n in acceptors else 3) + charges[n] - len(tuple(molecule.neighbors_of(n))), charges[n])
              for n in sites}
    orders = [(carbon, n, 2 if n == accepted[carbon] else 1) for carbon, s in unit for n in s]
    return states, orders


# ---------------------------------------------------------------------------------------------------
# The pass.
# ---------------------------------------------------------------------------------------------------

def _ring_orders(molecule: MoleculeContainer, work: MoleculeContainer, systems, placed):
    """Recover whole ring orders for a placement, including the aromatic part of a fused system.

    A porphyrin can have two Kekule matchings with the same N-H sites. Each leaves a different
    pyrrole aromatic. Reconstruct all the bonds together and restore aromaticity on systems that
    already used it. An entirely localised input keeps its localised representation.
    """
    with work.edit():
        for n, (hydrogens, charge) in placed.items():
            work.set_charge(n, charge)
            work.set_hydrogens(n, hydrogens)
    if work.kekule(canonical=True).unresolved:
        return None
    expected = {n: (molecule.implicit_h_of(n), molecule.charge_of(n)) for atoms, _, _ in systems for n in atoms}
    expected.update(placed)    # includes placements on rings that were fully aromatic
    if not _valid_placement(work, expected):
        return None

    aromatic = None
    orders = []
    for _, bonds, mixed in systems:
        if mixed and aromatic is None:
            aromatic = work.copy()
            aromatic.thiele()
        source = aromatic if mixed else work
        orders.extend((u, v, source.order_of(u, v)) for u, v in bonds
                      if molecule.order_of(u, v) != source.order_of(u, v))
    return orders


def _place_rings(molecule: MoleculeContainer, work, systems, sites: list[int],
                 ranks: dict[int, int], lines: list[tuple[str, tuple[int, ...], str]]) -> bool:
    """Decide each ring's hydrogen and charge placement, then apply the complete plan once."""
    target = work if work is not None else molecule
    if len(sites) < 2:
        return False

    placed = {}
    unchanged = set()
    messages = []
    rule = _RULE if work is None else _RULE_KEKULE
    for group in _groups(target, sites):
        if len(group) < 2:
            continue
        answer = _choose(target, group, ranks)
        if answer is None:
            if any(target.implicit_h_of(n) or target.charge_of(n) for n in group):
                unchanged.update(group)
            continue
        if answer == 'budget':
            lines.append((_RULE_BUDGET, tuple(group),
                          f'ring system {tuple(group)!r} exceeds the {_TRIALS_MAX}-trial placement budget'))
            continue
        placed.update(answer)
        messages.append((rule, tuple(group), f'ring system {tuple(group)!r} has mobile hydrogen(s) on '
                         f'{tuple(n for n in group if answer[n][0])!r} and charge(s) on '
                         f'{tuple(n for n in group if answer[n][1])!r}'))

    # A mixed aromatic system needs a canonical matching even if its N-H sites already agree.
    rematch = [(atoms, bonds, mixed) for atoms, bonds, mixed in systems
               if not atoms.isdisjoint(placed) or (mixed and not atoms.isdisjoint(unchanged))]
    orders = []
    if rematch:
        orders = _ring_orders(molecule, work, rematch, placed)
        if orders is None:
            lines.append((_RULE_REFUSED, tuple(sorted(n for atoms, _, _ in rematch for n in atoms)),
                          'the ring matching could not preserve valences, hydrogen counts or charges'))
            return False
        for atoms, _, mixed in rematch:
            if mixed and atoms.isdisjoint(placed) and any(u in atoms for u, _, _ in orders):
                messages.append((_RULE_KEKULE, tuple(sorted(atoms)),
                                 'canonical bond orders for a partially aromatic ring system'))
    if not orders and not placed:
        return False
    with molecule.edit():
        for n, (hydrogens, charge) in placed.items():
            molecule.set_charge(n, charge)
            molecule.set_hydrogens(n, hydrogens)
        for u, v, order in orders:
            molecule.set_order(u, v, order)
    lines.extend(messages)
    return True


def _place_amidines(molecule: MoleculeContainer, groups: list[tuple[int, list[int]]],
                    ranks: dict[int, int],
                    lines: list[tuple[str, tuple[int, ...], str]]) -> bool:
    """Place the amidines and guanidines outside conjugated rings. Did anything move?

    Rank the same sites with and without E/Z. Preserve geometry on a surviving oxime or amidrazone.
    """
    if not groups:
        return False
    # Clear labile amidine E/Z even if the drawing already puts C=N on the preferred nitrogen.
    # The edit itself clears a configured oxime or amidrazone when its double bond moves.
    ez = {frozenset(u['owners']): u['anchor'] for u in molecule.stereo_units()
          if u['kind'] == 1 and u['parity'] and isinstance(u['owners'], tuple)}
    labile = [(carbon, n, ez[frozenset((carbon, n))]) for unit in _amidine_systems(groups)
              if len({n for _, s in unit for n in s}) > 1 for carbon, sites in unit for n in sites
              if frozenset((carbon, n)) in ez and not _retains_geometry(molecule, carbon, n)]
    if labile:
        with molecule.edit():
            for _, _, anchor in labile:
                molecule.set_parity(anchor, 0)
        for carbon, n, _ in labile:
            lines.append((_RULE_AMIDINE_EZ, (carbon, n), f'amidine C=N {carbon}={n}: the bond moves between the '
                          f'nitrogens of its unit, so its drawn E/Z is no configuration and is dropped'))
    plan: list[tuple[list[tuple[int, list[int]]], dict[int, int], dict[int, int], dict[int, int]]] = []
    for unit in _amidine_systems(groups):
        sites = sorted({n for _, s in unit for n in s})
        answer = _choose_amidines(molecule, unit, ranks)
        if answer is None:
            continue
        if answer == 'budget':
            lines.append((_RULE_BUDGET, tuple(sites),
                          f'amidine system {tuple(sites)!r} has more placements than the '
                          f'{_TRIALS_MAX}-trial budget allows; it was left as drawn rather than '
                          f'half-searched'))
            continue
        accepted, charges = answer
        acceptors = frozenset(accepted.values())
        hydrogens = {n: (2 if n in acceptors else 3) + charges[n] - len(tuple(molecule.neighbors_of(n)))
                     for n in sites}
        if min(hydrogens.values()) < 0:
            continue                      # no nitrogen may be asked for a hydrogen it does not have
        plan.append((unit, accepted, charges, hydrogens))
        lines.append((_RULE_AMIDINE, tuple(sites),
                      f'amidine at atom(s) {tuple(c for c, _ in unit)!r}: the double bond(s) to '
                      f'{tuple(sites)!r} placed on {tuple(accepted[c] for c, _ in unit)!r} and '
                      f'charge(s) on {tuple(n for n in sites if charges[n])!r}, the canonical assignment '
                      f'for this skeleton, and the hydrogens follow it'))

    if not plan:
        return bool(labile)
    with molecule.edit():
        for unit, accepted, charges, hydrogens in plan:
            for carbon, sites in unit:
                for n in sites:
                    molecule.set_order(carbon, n, 2 if n == accepted[carbon] else 1)
            for n, h in hydrogens.items():
                molecule.set_charge(n, charges[n])
                molecule.set_hydrogens(n, h)
    return True


def standardize_isomers(molecule: MoleculeContainer) -> bool:
    """Put every mobile hydrogen and charge where the canonical order says it goes.  Did it move?

    Resolve exocyclic imines first. Use common ranks for the remaining rings, open chains,
    amidines and guanidines. A lactam can arrive in Kekule form, so
    `CC1=CC=NC(=O)N1` and `CC1=NC(=O)NC=C1` land on the same molecule.

    `molecule.log` gets one `INFO` record per group whose placement changed -- information and not a
    repair, since every form involved was a valid molecule -- and one `LOST` record per group left as it
    arrived, whether for exceeding the trial budget or because the placement could not be written whole.
    Never raises.
    """
    return _place_isomers(molecule, chains=True)


def _orient_enols(molecule: MoleculeContainer) -> bool:
    """Resolve competing N-H shifts before a local O-H or S-H transfer cuts their path.

    N=C(O)C=CNC and NC(O)=CC=NC can reach different amides via groups:47 and groups:100.
    Only a chain with an acyclic enol or imidic acid needs this early choice.
    """
    enols = [(c, x) for x in molecule.atom_numbers
             if molecule.element_of(x) in _DONOR and molecule.implicit_h_of(x) == 1
             and not molecule.charge_of(x) and not molecule.radical_of(x)
             for c in molecule.neighbors_of(x) if molecule.element_of(c) == 6
             and molecule.hybridization_of(c) == 2 and not molecule.in_ring_of(c)
             and _chain_atom(molecule, c, allow_oxime=True)]
    if not enols:
        return False
    return _place_isomers(molecule, chains=True, enols=enols)


def _place_isomers(molecule: MoleculeContainer, *, chains: bool, enols=()) -> bool:
    """Use a common ranking for all mobile sites, even when only orienting enol-bearing chains."""
    lines: list[tuple[str, tuple[int, ...], str]] = []
    rings = _ring_systems(molecule)
    handed = not enols and _imine_handover(molecule, _imine_systems(molecule, rings), lines)
    paths = list(_open_chains(molecule)) if chains else []
    if enols:
        carbons = {c for c, _ in enols}
        selected = [path for path in paths if not carbons.isdisjoint(path[0])]
        if not selected:
            return False
    work, systems = _aromatized(molecule, rings)
    target = work if work is not None else molecule
    # Reserve the entire conjugated ring, including one with only a single nitrogen. The amidine
    # pass must never take back a C=N the ring just placed.
    ring_path = frozenset(n for atoms, _ in rings for n in atoms)
    groups = _amidines(molecule, ring_path)
    sites = _sites(target)

    # Strip every mobile site in the same frame. The chain on an imidazole must get the same
    # tie-break whichever nitrogen on the ring has the hydrogen, and conversely.
    mobile = set(sites)
    mobile.update(n for _, ns in groups for n in ns)
    bonds = {(carbon, n) for carbon, ns in groups for n in ns}
    for atoms, _, links, _ in paths:
        mobile.update(n for n in atoms if molecule.element_of(n) == 7)
        bonds.update((u, v) for u, v, _ in links)
    ranks = _ranks(target, mobile, bonds)

    if enols:
        changed = _imine_handover(molecule, selected, lines, ranks, enols)
    else:
        changed = _place_rings(molecule, work, systems, sites, ranks, lines) or handed
        if paths and _imine_handover(molecule, paths, lines, ranks):
            # A flipped C=C can expose an amidine carbon, or consume its C=N.
            groups = _amidines(molecule, ring_path)
            changed = True
        changed = _place_amidines(molecule, groups, ranks, lines) or changed

    with recording(molecule, stage='isomers') as log:
        for rule, atoms, message in lines:
            log.append(LogRecord(rule, atoms, message,
                                 LOST if rule in (_RULE_BUDGET, _RULE_REFUSED) else INFO))
    return changed


# ---------------------------------------------------------------------------------------------------
# Hydrogen placements for reaction matching and tautomer enumeration.
# ---------------------------------------------------------------------------------------------------

def _ring_assignments(target: MoleculeContainer, group: list[int]) -> Iterator[dict[int, tuple[int, int]]]:
    """Distribute the ring hydrogens with the charges fixed, before testing any Kekule forms."""
    hydrogens, _ = _budget(target, group)
    carriers = [n for n in group if len(tuple(target.neighbors_of(n))) == 2]
    if comb(len(carriers), hydrogens) > _TRIALS_MAX:
        return
    for protonated in combinations(carriers, hydrogens):
        yield {n: (1 if n in protonated else 0, target.charge_of(n)) for n in group}


def _ring_placements(target: MoleculeContainer, group: list[int]) -> list[dict[int, tuple[int, int]]]:
    """Every hydrogen placement of one ring system as aromatic as the best one, charges as drawn.

    `_choose`'s enumeration with its first key only: a placement that costs aromaticity -- the quinoid
    imine of a fused pyridopyrimidinedione -- is a different reading of the ring and not a second drawing of
    the one compound.  The charges stay where they are, a `+` placement being `standardize_isomers()`'s
    question and never a reactive site of its own.
    """
    best, out = None, []
    for placement in _ring_assignments(target, group):
        aromatic = _admissible(target, group, placement)
        if aromatic is None:
            continue
        if best is None or aromatic > best:
            best, out = aromatic, [placement]
        elif aromatic == best:
            out.append(placement)
    return out


def _amidine_placements(molecule: MoleculeContainer, unit: list[tuple[int, list[int]]]):
    """Every acceptor assignment of one amidine system as `(states, orders)`, charges as drawn.

    `_choose_amidines`' matching: each carbon takes one of its sites, no site twice, and no nitrogen is
    asked for a hydrogen it has no room for.
    """
    sites = sorted({n for _, s in unit for n in s})
    charges = {n: molecule.charge_of(n) for n in sites}
    degrees = {n: len(tuple(molecule.neighbors_of(n))) for n in sites}
    trials = 1
    for _, s in unit:
        trials *= len(s)
    if trials > _TRIALS_MAX:
        return
    for choice in product(*(s for _, s in unit)):
        if len(set(choice)) != len(choice):
            continue
        accepted = dict(zip((c for c, _ in unit), choice))
        if any((2 if n in accepted.values() else 3) + charges[n] - degrees[n] < 0 for n in sites):
            continue
        yield _amidine_edits(molecule, unit, accepted, charges)


def _form_systems(molecule: MoleculeContainer):
    """Find the mobile sites without enumerating their placements."""
    rings = _ring_systems(molecule)
    work, systems = _aromatized(molecule, rings)
    target = work if work is not None else molecule
    ring_path = frozenset(n for atoms, _ in rings for n in atoms)
    units = _amidine_systems(_amidines(molecule, ring_path, keep_geometry=True))
    sites = _sites(target)
    groups = [group for group in _groups(target, sites) if len(group) > 1] if len(sites) > 1 else []
    return work, systems, groups, units


def _single_forms(molecule: MoleculeContainer) -> Iterator[MoleculeContainer | None]:
    """Yield one changed placement at a time, including None for each failed Kekule trial."""
    work, systems, groups, units = _form_systems(molecule)
    target = work if work is not None else molecule

    def moved(states):
        return any(molecule.implicit_h_of(n) != h for n, (h, _) in states.items())

    for group in groups:
        for states in _ring_assignments(target, group):
            if moved(states):
                yield _form(molecule, work, systems, (('ring', states),))
    for unit in units:
        for states, orders in _amidine_placements(molecule, unit):
            if moved(states):
                yield _form(molecule, work, systems, (('amidine', (states, orders)),))


def isomer_forms(molecule: MoleculeContainer, *, report: bool = False
                 ) -> list[MoleculeContainer] | tuple[list[MoleculeContainer], bool]:
    """Ring, amidine and guanidine hydrogen placements for reaction template matching.

    The drawn form comes first and unmodified, with at most `_FORMS_MAX` forms in all. Each form
    keeps the drawn charges. Exocyclic imines are settled by `standardize_isomers()` before matching.
    For `CC1=NNC=C1` the two ring placements let one alkylation template read either nitrogen.

    A copy each, keeping the atom numbers and map numbers of `molecule`.  A form that does not kekulise as
    a whole, though each system did alone, is not offered. With report=True return (forms, truncated).
    """
    work, systems, groups, units = _form_systems(molecule)
    target = work if work is not None else molecule
    choices: list[list[tuple[str, object]]] = []
    for group in groups:
        placements = _ring_placements(target, group)
        if len(placements) > 1:
            choices.append([('ring', p) for p in placements])
    for unit in units:
        placements = list(_amidine_placements(molecule, unit))
        if len(placements) > 1:
            choices.append([('amidine', p) for p in placements])
    if not choices:
        forms = [molecule.copy()]
        return (forms, False) if report else forms

    drawn = molecule.canonical_bytes
    forms, seen = [molecule.copy()], {drawn}
    for combination in product(*choices):
        if not report and len(forms) >= _FORMS_MAX:
            break
        form = _form(molecule, work, systems, combination)
        if form is None:
            continue
        key = form.canonical_bytes
        if key not in seen:
            if len(forms) >= _FORMS_MAX:
                return forms, True
            seen.add(key)
            forms.append(form)
    return (forms, False) if report else forms


def _form(molecule: MoleculeContainer, work, systems, combination) -> MoleculeContainer | None:
    """One combination of placements written onto a copy, or `None` when the whole has no Kekule form."""
    states: dict[int, tuple[int, int]] = {}
    orders: list[tuple[int, int, int]] = []
    for kind, placement in combination:
        if kind == 'ring':
            states.update(placement)
        else:
            unit_states, unit_orders = placement
            states.update(unit_states)
            orders.extend(unit_orders)
    ring = {n for kind, p in combination if kind == 'ring' for n in p}
    if work is not None and ring:
        active = [(atoms, bonds, mixed) for atoms, bonds, mixed in systems if not atoms.isdisjoint(ring)]
        rewritten = _ring_orders(molecule, work.copy(), active, {n: states[n] for n in ring})
        if rewritten is None:
            return None
        orders.extend(rewritten)
    form = molecule.copy()
    labile = [u['anchor'] for u in form.stereo_units()
              if u['kind'] == 1 and u['parity'] and isinstance(u['owners'], tuple)
              and any(frozenset(u['owners']) == frozenset((a, b)) for a, b, _ in orders)]
    with form.edit():
        for anchor in labile:
            form.set_parity(anchor, 0)
        for u, v, order in orders:
            form.set_order(u, v, order)
        for n, (hydrogens, charge) in states.items():
            form.set_charge(n, charge)
            form.set_hydrogens(n, hydrogens)
    if work is None and form.copy().kekule(canonical=True).unresolved:
        return None
    return form
