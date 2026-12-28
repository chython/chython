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
"""`canonicalize()` -- the pre-pass that makes `canonical_bytes` a compound identity rather than a
drawing identity, so equal compounds hash equal and a corpus deduplicates by hash.  The stage order
is a correctness constraint, not taste: `kekule()`, `validate_stereo()`, `standardize()`,
`implicify_hydrogens()`, `neutralize()`, `standardize_kekule()`, `thiele()`, `standardize_isomers()`,
`kekule()` again only under `keep_kekule=True`, and `canonicalize_stereo_groups()`.  Each ordering pair
is justified at its numbered step below.

A repair, neutralization or mobile-hydrogen placement can expose a site to an earlier rule.
Steps 3 to 8 therefore run to a fixed point in step 9.
"""
from ._hydrogens import implicify_hydrogens
from ._isomers import _orient_enols, _place_isomers
from ._kekule_form import standardize_kekule
from ._protomers import neutralize
from ._standardize import standardize
from ..core import INFO, LOST, LogRecord, MoleculeContainer, recording


__all__ = ['canonicalize']


_RULE_ROUNDS = 'canonicalize:rounds'

#: A rule can enable an earlier one. Bound their interaction and report any unfinished placement.
_ROUNDS_MAX = 5


def _alkylidene_pins(molecule: MoleculeContainer, ranks: dict[int, int]):
    """Shared edges needed as double bonds by the 2- and 4-alkylidene rows.

    Starting at the N-H, remove it and the alkylidene carbon from the six-ring. The four remaining
    carbons form two pairs. A fused aromatic ring can hold either pair's double bond outside this ring.
    """
    for ring in molecule.sssr:
        if len(ring) != 6:
            continue
        for i, n in enumerate(ring):
            if molecule.element_of(n) != 7 or molecule.hybridization_of(n) != 1 or molecule.implicit_h_of(n) != 1:
                continue
            chain = ring[i + 1:] + ring[:i]
            for j in (0, 2, 4):
                c = chain[j]
                if molecule.element_of(c) != 6:
                    continue
                for x in molecule.neighbors_of(c):
                    if x in ring or molecule.element_of(x) != 6 or molecule.order_of(c, x) != 2:
                        continue
                    a, b, d, e = chain[:j] + chain[j + 1:]
                    pins = tuple(edge for edge in ((a, b), (d, e)) if molecule.order_of(*edge) == 4)
                    if pins:
                        yield ranks[x], ranks[n], x, c, 1, pins


def _pin_tautomer(molecule: MoleculeContainer) -> bool:
    """Try another Kekule form when a local rule needs a particular aromatic bond to be double.

    A lactim needs a C=N beside its O-H or S-H. An alkylidene dihydropyridine may need a double
    bond on a fused edge. Require the table itself to make the expected change on a copy before
    pinning those edges for the next round of standardize().
    """
    if not molecule.aromatic_bond_count:
        return False
    ranks = molecule.atoms_order
    sites = []
    for o in molecule.atom_numbers:
        if molecule.element_of(o) not in (8, 16) or molecule.charge_of(o) or molecule.implicit_h_of(o) != 1:
            continue
        neighbors = tuple(molecule.neighbors_of(o))
        if len(neighbors) != 1 or molecule.order_of(o, neighbors[0]) != 1:
            continue
        c = neighbors[0]
        for n in molecule.neighbors_of(c):
            if (molecule.element_of(n) == 7 and molecule.order_of(c, n) == 4 and not molecule.charge_of(n)
                    and not molecule.implicit_h_of(n) and len(tuple(molecule.neighbors_of(n))) == 2):
                sites.append((ranks[o], ranks[n], o, c, 2, ((c, n),)))
    for _, _, x, c, order, pins in sorted(sites) + sorted(_alkylidene_pins(molecule, ranks)):
        trial = molecule.copy()
        with trial.edit():
            for u, v in pins:
                trial.set_order(u, v, 2)
        result = trial.kekule(canonical=True)
        if result.unresolved or any(r.severity != INFO for r in result.log):
            continue
        if any(trial.order_of(*edge) != 2 for edge in pins):
            continue
        standardize(trial)
        if trial.order_of(x, c) != order:
            continue
        with molecule.edit():
            for u, v in pins:
                molecule.set_order(u, v, 2)
        molecule.kekule(canonical=True)
        return True
    return False


def _repair(molecule: MoleculeContainer, fix_tautomers: bool) -> bool:
    """Choose the N-H distribution while the enol still connects the chain."""
    oriented = fix_tautomers and _orient_enols(molecule)
    return standardize(molecule, fix_tautomers=fix_tautomers) or oriented


def canonicalize(molecule: MoleculeContainer, *, fix_tautomers: bool = True,
                 keep_kekule: bool = False, stereo_groups: bool = True,
                 recover_racemate: bool = False) -> bool:
    """Bring `molecule` to the representation two drawings of one compound share.  Did it change?

    Run before deduplicating by `canonical_bytes`, `__hash__` or `__eq__`, which otherwise answer "same
    drawing" rather than "same compound".

    `molecule.log` gets one record per thing done or declined, tagged with the stage that wrote it, so
    `mol.log.by_stage('standardize')`, `mol.log.repaired()` and `mol.log.lost()` all answer afterwards.
    `fix_tautomers=False` withholds local tautomer repairs and open-chain N-H shifts. Ring and
    amidine placements stay active. For example, `Oc1ccccn1` and `O=c1cccc[nH]1` stop hashing equal.
    `keep_kekule=True` costs a second kekulisation rather than a skipped `thiele()`, the placement stage
    needing the aromatic form.  `stereo_groups=False` skips step 11 and keeps the stored collection
    labels and AND phases, which a reaction needs for a collection joined across its arrow.
    `recover_racemate` is forwarded to `validate_stereo()`: a bridgehead pair no bicycle realises is then
    read as the racemate instead of cleared.

    CHARGES ARE PAIRED OFF, not preserved atom by atom: glycine's zwitterion and its neutral drawing
    share a key, because step 5 runs `neutralize()`.  `neutralize()` leaves the NET charge untouched, so
    sodium acetate stays sodium acetate -- there is no proton in it to move -- while ammonium acetate
    becomes acetic acid and ammonia, both drawings of one salt.

    `standardize()` moves the net charge wherever a drawing omitted one: the organometallic completion
    charges a metal nobody drew a halide for. The metal charge stage pairs each free metal with the acid
    that belongs to it, deprotonating the acid and charging the metal only when it arrives neutral -- a
    metal already drawn charged takes the proton and the total falls.  Both say so in the log, and
    `neutralize()` two steps later leaves the repair alone: `acids.tsv`'s rows are charged sites only,
    so a sodium cation is no donor to any of them.
    """
    # A refusal at the answer boundary, which is the only place one belongs.  `smiles()` returns
    # whichever container its string describes, so a `>>` in a structure column arrives here as a
    # reaction; without this the first read of `canonical_bytes` fails with an `AttributeError` naming
    # a private attribute, which tells a caller nothing about what the pass takes.
    if not isinstance(molecule, MoleculeContainer):
        raise TypeError(f'canonicalize() takes a MoleculeContainer, got '
                        f'{type(molecule).__name__}; a ReactionContainer has its own canonicalize(), '
                        f'which runs this pass on each of its molecules')

    # the bool is measured, not accumulated: steps 1 and 6 are a round trip, so summing the stages'
    # own flags would report a change through both ends of a no-op on an already-canonical molecule.
    before = molecule.canonical_bytes

    # 1. Kekule first, so the group rules see definite bond orders.  An aromatic system with no Kekule
    #    form does not stop the pipeline: it is reported and the rest still runs.  `kekule()` also
    #    heals the hydrogen counts its own orders made derivable, so nothing here does that -- the
    #    pipeline is literally the manual steps.
    #    Nothing is recorded here about `result.unresolved`: the kekuliser writes a `LOST` record per
    #    system to `molecule.log` itself, naming it in `atoms`, so a second one here would summarise an
    #    event already reported.  `check_valence()` is still how those atoms are found.
    #    Canonically, so the group rules see one form of the compound whatever the atom order.  A drawing
    #    already in a Kekule form is aromatised first, or the rules would read whichever form was drawn:
    #    the two Kekule drawings of HBTU's benzotriazole oxide repair to two resonance forms.
    molecule.thiele()
    molecule.kekule(canonical=True)

    # 2. Drop the parities the constitution does not justify, on the localised form and before step 6
    #    hides a bond order behind an aromatic one.  A cis/trans sign on a double bond an alternating
    #    cycle can move states which Kekule form was drawn, not the compound's geometry, and it enters
    #    `canonical_bytes` whether or not the unit is stereogenic -- so the two bond-shift drawings of
    #    1,2-dimethylcyclooctatetraene keep two keys until it is gone. Validation records the cleared
    #    sites in the molecule log. A coupled bridgehead set signed as no bicycle is built is cleared, or with
    #    `recover_racemate` read as the racemate its drawer most likely meant.
    molecule.validate_stereo(recover_racemate=recover_racemate)

    # 3. Explicit hydrogens are a `canonical_bytes` difference, so they have to go -- before step 4,
    #    whose rows read implicit counts and move no hydrogen atom: `[H]Oc1ccncc1` would flip to the
    #    4-pyridone with its hydrogen atom still on the oxygen.
    implicify_hydrogens(molecule)

    # 4. Repair the drawing.
    repaired = _repair(molecule, fix_tautomers)

    # 5. Pair off the charges an acid/base row can pair off, so a zwitterion and its neutral drawing
    #    hash equal.  AFTER step 3, because `acids.tsv` reads implicit hydrogens: a cation drawn with
    #    hydrogen ATOMS is invisible to it until they have been folded in.  `keep_charge` stays at its
    #    default -- the net charge is part of the compound, so a canonical form may move a proton but
    #    never create or destroy one.  A quaternary ammonium keeps its counterion: it has no proton to
    #    give, so the pass finds no donor and declines.  A repair or a pairing moves bonds and hydrogens
    #    step 2 judged, so it is asked again: a parity a moved hydrogen leaves on an alternating cycle
    #    would be dropped by the next canonicalisation, and the first answer would not be a fixed point.
    neutralized = neutralize(molecule)
    if neutralized or repaired:
        molecule.validate_stereo(recover_racemate=recover_racemate)

    # 6. Which Kekule form, decided before step 7 reads one.  `thiele()` refuses a candidate ring whose
    #    atom holds its double bond outside the ring, so a compound with several Kekule forms has one
    #    aromatic form per form until this stage picks between them; a ring too big for `thiele()` to
    #    consider gets a canonical alternation here instead, nothing later collapsing its two.  AFTER
    #    step 4, whose group rules are written against the orders the drawing carried, and after step 2,
    #    whose parities would otherwise pin the very bond this stage moves.
    standardize_kekule(molecule)

    # 7. Back to the aromatic form, which is the representation callers compare.  Ahead of step 8,
    #    because a mobile hydrogen is a property of the aromatic form: step 1's definite orders already
    #    say where the hydrogen is, leaving the placement stage nothing to choose.
    #    `result.refused` is not recorded on top of the pass's own records either, and for the same
    #    reason -- with the severity the aromatiser itself states, which is `REFUSED` and not a loss.
    molecule.thiele()

    # 8. Canonical placement of mobile hydrogens and charges -- what makes the two N-H forms of
    #    4-methylimidazole hash equal. Open-chain shifts include the azoalkene transfer of groups:98
    #    and must respect the same switch.
    moved = _place_isomers(molecule, chains=fix_tautomers)

    # 9. Steps 3 to 8 again while a stage can unblock a repair. A late row can expose an earlier
    #    one, and two enols may overlap in a single pass of groups:86. `Oc1[nH]cnc2nncc1-2` is
    #    the shape: its mobile hydrogen sits on the one ring nitrogen the hydroxy-azine rows need free,
    #    so step 4 declines, and by the time step 8 has moved it the repair is behind us -- the drawing
    #    kept its hydroxy form and the same compound drawn the other way got the oxo form and a
    #    different key. Neutralization can also expose a site to step 4. For example, the dipolar
    #    amide [O-]C=[NH+]C gives OC=NC, which the next repair converts to O=CNC.
    #
    #    `kekule()` leads, and not for the reason step 1 does: the `tautomer` rows are written against
    #    definite bond orders, so on the aromatic form step 7 left behind they match nothing at all and
    #    re-running step 4 would be a guaranteed no-op.  Step 5 is re-entered every round: a repair and
    #    the placement both hand it charged sites it has not seen -- the placement moves an N-oxide's
    #    charge onto an azole NH, `c1ccc2[nH]cnc2[n+]1[O-]` to `c1ccc2nc[nH+]c2n1[O-]`, a zwitterion
    #    step 5 pairs off -- and what it pairs off can unblock the placement again. Step 6 rides
    #    with the aromatisation and not with the repair: the kekulisation above is free to come back with
    #    a different Kekule form than the one it was handed, which is the form step 7 would then read.
    #    Step 2 is re-entered every round, on the localised form ahead of step 6: the placement moved a
    #    hydrogen, and which double bonds an alternating cycle can move depends on where it sits.
    #
    #    A fused ring can hold a double bond a lactim or alkylidene rule needs. Try another
    #    Kekule form only when the table confirms a repair on that form.
    for _ in range(_ROUNDS_MAX):
        if moved or neutralized or repaired:
            molecule.kekule(canonical=True)
        elif not (fix_tautomers and _pin_tautomer(molecule)):
            break
        repaired = _repair(molecule, fix_tautomers)
        if repaired:
            implicify_hydrogens(molecule)
        neutralized = neutralize(molecule)
        molecule.validate_stereo(recover_racemate=recover_racemate)     # the placement moved a hydrogen
        standardize_kekule(molecule)
        molecule.thiele()
        moved = (repaired or neutralized) and _place_isomers(molecule, chains=fix_tautomers)
    else:
        with recording(molecule, stage='canonicalize') as log:
            log.append(LogRecord(_RULE_ROUNDS, (), f'repair and placement were still changing the '
                                 f'molecule after {_ROUNDS_MAX} rounds; the pipeline stopped there, so '
                                 f'this molecule is not a fixed point and two drawings of it may not '
                                 f'share a key', LOST))

    # 10. `keep_kekule` undoes step 7 rather than skipping it: skipping 7 would skip 8 with it, and the
    #     flag would then decide which tautomer the caller gets.  Step 6 is not re-run behind it and
    #     would have nothing to do: an aromatic ring is unwound into a ring holding every double bond it
    #     has room for, and which of its alternations comes back is the kekuliser's answer to give --
    #     canonical, so the flag keeps the guarantee.
    if keep_kekule:
        molecule.kekule(canonical=True)

    # 11. Store the collections the canonical SMILES states: dead labels dropped, canonical ids, each AND
    #     collection in its canonical phase.  Last, because every stage above can move a parity or a
    #     unit.  `canonical_bytes` does not see it, so its answer is ORed in.
    grouped = stereo_groups and molecule.canonicalize_stereo_groups()

    return molecule.canonical_bytes != before or grouped
