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
"""`mol.react()`, `mol @ mol`, `mol.retro()`, `mol.functional_groups()`, `mol.protective_groups()`,
`mol.deprotect()`.

This file decides only WHICH templates to try; applying one is the core's `template(*molecules)`.  Every
input goes to the matcher at once, so argument order cannot matter and a mixture handed in as one
container works; an outcome is then kept only when it touched every input.  Deprotection is the second
half, and the primitive it adds is the CLAIM -- see `_claims`.

A TEMPLATE IS MATCHED AGAINST EVERY DRAWING OF A MOBILE HYDROGEN, not the one stored: `_forms`.  The
annular N-H of an azole and the C=N of an amidine are one compound however drawn, so one row alkylates
either nitrogen of `CC1=NNC=C1` and no table carries a second spelling for the other one.
"""
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
from itertools import chain, combinations, product as cartesian
from re import compile as _regex
from time import monotonic
from typing import NamedTuple
from ._tables import (PROTECTS_ELEMENTS, ProtectiveGroup, ReactionRule,
                      functional_rules as _group_table, protective_rules, reaction_rules, retro_templates)
from ..core import (STEREO_ABS, STEREO_AND, STEREO_OR, AutomorphismBudgetExceeded, MoleculeContainer,
                    ReactionContainer, ReactionTemplate)
from ..core._core import valence_report


__all__ = ['Disconnection', 'EnumeratedDeprotection', 'EnumeratedReaction', 'GroupHit', 'deprotect',
           'disconnections', 'functional_group_hits', 'functional_groups', 'protective_group_hits',
           'protective_groups', 'react', 'retro']


class EnumeratedReaction(NamedTuple):
    """One enumerated outcome: the rule's name, the reaction it produced, and the row it came from.

    `name` is the family of conditions (`'suzuki'`), shared by every row run under them, and is what
    `reaction=` selects on.  `rule_id` is the row (`'reactions:8'`): only the id says which spelling
    earned the hit, which is what a coverage measurement counts on.
    """
    name: str
    reaction: ReactionContainer
    rule_id: str = ''


class Disconnection(NamedTuple):
    """One way to take the target apart, and every answer that takes it apart that way.

    `bonds` is the target's bonds the step makes or changes, as ascending atom pairs, and `atoms` the
    reaction centres no such bond covers -- where the step makes a C-H or installs a piece of a reagent, as
    deamination and deoxychlorination do.  One answer's numbering: a symmetry-equivalent cut is the same
    disconnection.  `answers` are `retro()`'s, in its order: the
    rows and leaving-group spellings that make those bonds.
    """
    bonds: tuple[tuple[int, int], ...]
    atoms: tuple[int, ...]
    answers: tuple[EnumeratedReaction, ...]


class GroupHit(NamedTuple):
    """One group a molecule carries: the row it came from, the row's name, and how many times.

    The id is here rather than reachable through a second `functional_rules()` lookup because an id is
    what a consumer persists.  A name is the API name and an id is the row: both are stable, and only the
    id is unique across the four corpora.
    """
    id: str
    name: str
    count: int


def functional_group_hits(molecule: MoleculeContainer) -> tuple[GroupHit, ...]:
    """Every group `functional.tsv` names and this molecule carries, in the table's order.

    The count is distinct SITES -- how many sets of atoms the pattern covers -- so a symmetric diester
    reports two acid groups and not four.  Counting the mappings instead over-reports by the pattern's
    OWN symmetry, which is a property of how the row is spelled rather than of the molecule:
    `trifluoromethyl` writes its three fluorines out, so one CF3 admits 3! = 6 mappings of the same four
    atoms.  Two vicinal diols in glycerol and two acids in terephthalic acid are genuinely two sites and
    still report 2.

    `functional_groups()` is this folded to `{name: count}`.
    """
    found = []
    for name, group in _group_table().items():
        sites = {frozenset(mapping.values()) for mapping in group.query.get_mapping(molecule)}
        if sites:
            found.append(GroupHit(group.id, name, len(sites)))
    return tuple(found)


def functional_groups(molecule: MoleculeContainer) -> dict[str, int]:
    """`{name: count}` for the groups `functional.tsv` names and this molecule carries.

    An absent group is absent from the dict rather than present with a zero, which makes
    `name in mol.functional_groups()` the presence test.  `functional_group_hits()` is the same answer
    with each row's id beside its count.
    """
    return {hit.name: hit.count for hit in functional_group_hits(molecule)}


def _forms(molecule: MoleculeContainer) -> list[MoleculeContainer]:
    """`molecule` itself, then its other `isomer_forms()`: what a template is matched against.

    The drawn form alone where `chython.chemistry` is not imported: the enumerator is registered by it,
    as `canonicalize()` is, and this package is usable on the core alone (`test_dependency_direction`).
    """
    try:
        others = molecule.isomer_forms()[1:]
    except ImportError:
        return [molecule]
    return [molecule, *others]


def _moved(drawn: MoleculeContainer, form: MoleculeContainer) -> frozenset[int]:
    """The atoms whose hydrogens, charge or bond orders differ between a form and the drawn molecule."""
    out = set()
    for n in drawn.atom_numbers:
        if drawn.implicit_h_of(n) != form.implicit_h_of(n) or drawn.charge_of(n) != form.charge_of(n):
            out.add(n)
        for m in drawn.neighbors_of(n):
            if drawn.order_of(n, m) != form.order_of(n, m):
                out.add(n)
    return frozenset(out)


def _union_ids(molecules: Sequence[MoleculeContainer]) -> list[dict[int, int]]:
    """`[{own id: id in the template's working union}]` per input, as `smk_enumerate` builds that union: the
    first input keeps its ids, each later one is appended with fresh ascending ids in its own atom order.
    `accept` sees union ids, so a set of a molecule's own atoms is read through this."""
    work = molecules[0].copy()
    out = [{n: n for n in work.atom_numbers}]
    for molecule in molecules[1:]:
        before = set(work.atom_numbers)
        work = work.union(molecule)
        added = sorted(n for n in work.atom_numbers if n not in before)
        out.append(dict(zip(molecule.atom_numbers, added)))
    return out


def _spelling(form: MoleculeContainer, atoms: frozenset[int]) -> tuple:
    """What `form` writes on `atoms`: each one's hydrogens and charge, and the order of every bond at it."""
    return tuple((n, form.implicit_h_of(n), form.charge_of(n),
                  tuple(sorted((m, form.order_of(n, m)) for m in form.neighbors_of(n)))) for n in sorted(atoms))


class _Redrawn:
    """One input's forms as re-drawings of its first: per form, the moved atoms (`_moved`) and their
    connected pieces -- one per mobile system the form re-placed -- and the form moving exactly a given
    set of atoms, spelled a given way."""
    __slots__ = ('forms', 'moved', 'pieces', '_index')

    def __init__(self, forms: Sequence[MoleculeContainer]):
        drawn = forms[0]
        self.forms = forms
        self.moved = [frozenset()] + [_moved(drawn, form) for form in forms[1:]]
        self.pieces = [_pieces(drawn, moved) for moved in self.moved]
        self._index = {}
        for j in range(1, len(forms)):
            self._index.setdefault((self.moved[j], _spelling(forms[j], self.moved[j])), j)

    def least(self, j: int, atoms: frozenset[int]) -> int | None:
        """The form moving only `atoms` and spelling them as form `j` does, `None` when no form is it."""
        if not atoms:
            return 0
        if atoms == self.moved[j]:
            return j
        return self._index.get((atoms, _spelling(self.forms[j], atoms)))


def _pieces(molecule: MoleculeContainer, atoms: frozenset[int]) -> tuple[frozenset[int], ...]:
    """`atoms` split into its connected components over `molecule`'s bonds."""
    out, seen = [], set()
    for start in sorted(atoms):
        if start in seen:
            continue
        seen.add(start)
        stack, piece = [start], {start}
        while stack:
            for m in molecule.neighbors_of(stack.pop()):
                if m in atoms and m not in seen:
                    seen.add(m)
                    piece.add(m)
                    stack.append(m)
        out.append(frozenset(piece))
    return tuple(out)


def _least(choice: Sequence[int], ids: Sequence[Mapping[int, int]], redrawn: Sequence[_Redrawn], accept):
    """`accept` for a re-drawn combination: an embedding is built on the least combination holding it.

    Per input, the systems the embedding touches are the pieces of its form's moved atoms holding a matched
    atom.  The form moving only those, spelled the same, matches the same atoms the same way -- every bond
    a matched atom has differs from the drawn one only inside a touched piece -- and builds the product with
    the untouched systems as drawn, which is the same product once `standardize_isomers()` has placed them.
    So the embedding is refused here, before the reactor copies anything, whenever some input has such a
    lesser form; an input whose lesser form is not among its forms (`_FORMS_MAX`) keeps its own.  An
    embedding touching no moved atom at all is the drawn combination's.
    """
    pieces = [[frozenset(ids[i][n] for n in piece) for piece in redrawn[i].pieces[j]] if j else ()
              for i, j in enumerate(choice)]

    def gate(mapping):
        hit = frozenset(mapping.values())
        for i, j in enumerate(choice):
            if not j:
                continue
            touched = frozenset(n for piece, union in zip(redrawn[i].pieces[j], pieces[i])
                                if not union.isdisjoint(hit) for n in piece)
            least = redrawn[i].least(j, touched)
            if least is not None and least != j:
                return False
        return accept is None or accept(mapping)
    return gate


def _groups_over(forms: Sequence[MoleculeContainer]) -> dict[str, int]:
    """`functional_groups()` over every form, the largest count of each: a group one drawing hides --
    `primary_amidine_amine` on the N-methyl amidine drawn `CN=C(C)N` and not `CNC(C)=N` -- is still there."""
    out: dict[str, int] = {}
    for form in forms:
        for name, count in functional_groups(form).items():
            if count > out.get(name, 0):
                out[name] = count
    return out


def _selected(rules: Mapping[str, tuple[ReactionRule, ...]],
              reaction: str | None) -> Iterator[ReactionRule]:
    """The rows a call may use: the family with the right name, or all of them.

    A LOOKUP AND NOT A SCAN, which is what keying the corpus on the name buys: `reaction=` names a row
    FAMILY, so selection is one `dict` hit and the known-name set the failure message needs is the keys.

    An unknown `reaction=` raises rather than yielding nothing -- the one refusal in this file, since
    "no such reaction" and "that reaction does not apply here" are the same empty generator to a caller
    and only one of them is their bug.  The message lists every name there is.
    """
    if reaction is not None:
        if reaction not in rules:
            raise ValueError('unknown reaction %r; the corpus names %d reactions: %s'
                             % (reaction, len(rules), ', '.join(sorted(rules))))
        return iter(rules[reaction])
    return chain.from_iterable(rules.values())


#: `{rule id: (its groups as a set, its groups as a multiset)}`.  The prefilter's left-hand side is a
#: constant of the row while the right-hand side is the pool's, so an enumerator walking many pools over
#: one corpus would otherwise rebuild every row's `Counter` once per pool.
_NEEDS_CACHE: dict[str, tuple[frozenset, Counter]] = {}


def _needs(rule: ReactionRule) -> tuple[frozenset, Counter]:
    """`rule.groups` as a set and as a multiset, built once per row.

    Two spellings of one requirement because the set settles most pools on its own: only a row whose
    groups are all present at all goes on to the subtraction that also counts them.
    """
    needs = _NEEDS_CACHE.get(rule.id)
    if needs is None:
        needs = _NEEDS_CACHE[rule.id] = (frozenset(rule.groups), Counter(rule.groups))
    return needs


def _fitting(molecules: Sequence[MoleculeContainer], rules: Mapping[str, tuple[ReactionRule, ...]],
             reaction: str | None = None, carried: Sequence[Mapping[str, int]] | None = None
             ) -> Iterator[ReactionRule]:
    """The rows whose groups this pool could satisfy.  `_run`'s prefilter, and nothing after it.

    Separate from `_run` because a caller may hold a test this file cannot: reconstruction knows the
    recorded product, so it can bound what a row could BUILD from a pool before paying to build it.
    Both filters and why each one is sound are documented on `_run`.

    `carried` is the caller's own `[functional_groups(m) for m in molecules]`, positional, where it has
    one already: a molecule's groups do not depend on what it is enumerated beside, so an enumerator
    walking many pools over the same inputs scans each input once instead of once per pool.
    """
    if carried is None:
        carried = [functional_groups(molecule) for molecule in molecules]
    available = Counter()
    for groups in carried:
        available.update(groups)
    have = available.keys()

    for rule in _selected(rules, reaction):
        wanted, counts = _needs(rule)
        if not wanted <= have or counts - available:
            continue
        if any(wanted.isdisjoint(groups) for groups in carried):
            continue
        yield rule


def _outcomes(rule: ReactionRule, molecules: Sequence[MoleculeContainer], accept_for=None,
              forms: Sequence[Sequence[MoleculeContainer]] | None = None) -> Iterator[EnumeratedReaction]:
    """Every reaction `rule` produces on `molecules` that touched all of them.  `accept_for(template)`, when
    given, is the `accept` each template is applied with.

    `forms` is `[_forms(m) for m in molecules]`, the caller's where it holds one.  The drawn combination
    runs first and yields as it always did; every other combination builds only the embeddings no lesser
    combination holds (`_least`) and yields only a product set no earlier combination built, with its
    mobile hydrogens put back where `standardize_isomers()` puts them -- the form was the matcher's business,
    never the product's.  A form keeps its molecule's atom numbers, so the reactor's reactants still read
    back onto the inputs.
    """
    inputs = len(molecules)
    if forms is None:
        forms = [_forms(molecule) for molecule in molecules]
    if all(len(f) == 1 for f in forms):
        # one drawing of everything, which is nearly every pool: nothing can repeat, so nothing is keyed
        for template in rule.templates:
            for rxn in template(*molecules, accept=None if accept_for is None else accept_for(template)):
                if len(rxn.reactants) == inputs:
                    yield EnumeratedReaction(rule.name, rxn, rule.id)
        return
    # the drawn combination is `molecules` itself, which may hold a caller's copy for an excess equivalent
    choices = list(cartesian(*(range(len(f)) for f in forms)))
    redrawn = [_Redrawn(f) for f in forms]
    for template in rule.templates:
        accept = None if accept_for is None else accept_for(template)
        seen = set()
        for k, choice in enumerate(choices):
            combination = [molecules[i] if j == 0 else forms[i][j] for i, j in enumerate(choice)]
            gate = accept
            if k:
                # the reactor wants distinct molecules: a form handed in twice goes in as a copy
                combination = [form.copy() if any(form is other for other in combination[:i]) else form
                               for i, form in enumerate(combination)]
                gate = _least(choice, _union_ids(combination), redrawn, accept)
            for rxn in template(*combination, accept=gate):
                if len(rxn.reactants) != inputs:
                    continue
                if k:
                    for product in rxn.products:
                        product.standardize_isomers()
                key = tuple(sorted(product.canonical_bytes for product in rxn.products))
                if k and key in seen:
                    continue
                seen.add(key)
                yield EnumeratedReaction(rule.name, rxn, rule.id)


def _run(molecules: Sequence[MoleculeContainer], rules: Mapping[str, tuple[ReactionRule, ...]],
         reaction: str | None = None, carried: Sequence[Mapping[str, int]] | None = None
         ) -> Iterator[EnumeratedReaction]:
    """The enumeration itself.  One presence scan per input, then every row that fits.

    Separate from `react()` only so a test can hand it a rule fixture the corpus has no row for.

    Two filters.  The functional-group multiset over the union of the inputs is a PREFILTER and nothing
    more -- the groups are separate subgraph matches, so all of them present is not a promise that one
    match contains them all.  On the way out, every input must be touched
    (`len(rxn.reactants) == inputs`), so a three-molecule question is never answered by a row that
    ignores one; an untouched COMPONENT of a touched input is different and survives, which is the salt
    rule.  Nothing between them knows how many molecules a row "expects".

    THAT OUTGOING RULE IS ALSO A PREFILTER READ PER INPUT: an input carrying none of a row's groups can
    never be one of its reactants, so a row is skipped where any single input is disjoint from it.  The
    union test cannot see this -- it asks only whether the groups are there, not whether they are spread
    across every molecule that has to be touched.

    `carried` is `_fitting`'s, and means the same thing here.  Both are read over every form (`_forms`).
    """
    forms = [_forms(molecule) for molecule in molecules]
    if carried is None:
        carried = [_groups_over(f) for f in forms]
    for rule in _fitting(molecules, rules, reaction, carried):
        yield from _outcomes(rule, molecules, forms=forms)


def react(molecule: MoleculeContainer, others=(), reaction: str | None = None
          ) -> Iterator[EnumeratedReaction]:
    """Enumerate reactions of `molecule` with `others`.  The one enumeration entry point.

    The argument order is not the slot order: a row's slots are chemical roles, so `amine.react(acid)`
    and `acid.react(amine)` are the same question.

    No partner is a complete question -- `mol.react()` is every single-molecule row the corpus has.  A
    call WITH partners never yields a one-slot row, since such a row can touch only one input and every
    input must be touched.

    `reaction` selects rows by chemical name; an unknown one raises.
    """
    return _run((molecule, *others), reaction_rules(), reaction)


# --- retrosynthesis -------------------------------------------------------------------------------

def _normalized(molecule: MoleculeContainer, stereo: bool = True) -> MoleculeContainer:
    """A copy in the one state `retro()` compares in: hydrogens implicit, kekulized, then aromatized, and its
    stereo collections canonicalized, since `==` reads the stored labels and the question is the meaning.

    `stereo=False` leaves the collections as patched: a precursor goes to a template, which reads parities
    and not labels, and canonicalizing a collection is a search over its labellings, twenty times the
    canonical order of the molecule.  `retro()` canonicalizes only the precursors it answers with, and
    runs the row again on those."""
    copy = molecule.copy()
    copy.implicify_hydrogens()
    copy.kekule()
    copy.thiele()
    if stereo:
        copy.canonicalize_stereo_groups()
    return copy


def _flat(molecule: MoleculeContainer) -> MoleculeContainer:
    copy = molecule.copy()
    copy.clean_stereo()
    return copy


def _placed(molecule: MoleculeContainer) -> MoleculeContainer:
    """A `_normalized` copy with its mobile hydrogens where `standardize_isomers()` puts them: the state a
    product and the target are compared in.  A row closing an azole leaves the ring N-H unknown and
    `kekule()` settles it on one nitrogen, so `c1ccc2[nH]ncc2c1` and `c1ccc2c(c1)c[nH]n2` are one target.
    As drawn where `chython.chemistry` is not imported, as `_forms` is."""
    try:
        molecule.standardize_isomers()
    except ImportError:
        pass
    return molecule


class _Target:
    """The target in its compared state, and what `_is_target` asks of it, built once per call.

    `molecule` is the target as drawn, which the reverse templates query; `compared` is its `_placed` form,
    which a product must equal.  `free` is every stereogenic unit the target leaves unconfigured, as the
    atoms owning it -- a CH3 is a candidate and never a centre.  `position` is the flat target's canonical
    order, `{atom: position}`: a product whose flat form equals the target's has the same canonical
    labelling, which pairs the two atom by atom.  `either` is each OR collection's centres: one isomer of
    unknown absolute configuration, which a product configured absolutely with the drawn signs is.  `chiral`
    is whether the target is one isomer of a chiral compound -- a configured unit outside an AND collection,
    and not its own mirror image -- which only a resolution or a chiral precursor gives.
    """
    __slots__ = ('molecule', 'compared', 'flat', 'configured', 'free', 'either', 'chiral', 'position')

    def __init__(self, molecule: MoleculeContainer):
        self.molecule = _normalized(molecule)
        self.compared = _placed(self.molecule.copy())
        self.flat = _flat(self.compared)
        units = self.compared.stereo_units()
        self.configured = any(unit['parity'] for unit in units)
        self.free = [unit['owners'] if isinstance(unit['owners'], tuple) else (unit['owners'],)
                     for unit in units if unit['stereogenic'] and not unit['parity']]
        self.chiral = _pure(self.compared, units) and _mirror(self.compared) != self.compared
        self.either = [members for (kind, _), members in self.compared.stereo_groups().items()
                       if kind == STEREO_OR and all(isinstance(n, int) for n in members)]
        self.position = self.flat.canonical_order() if self.configured else None


def _pure(molecule: MoleculeContainer, units) -> bool:
    """Does `molecule` configure any unit outside an AND collection -- is it, or a part of it, one isomer?"""
    return any(unit['parity'] and molecule.stereo_group_of(unit['owners'])[0] != STEREO_AND for unit in units)


def _mirror(molecule: MoleculeContainer) -> MoleculeContainer:
    """The mirror image: every configured centre, allene, helix and planar unit inverted, cis/trans kept."""
    mirror = molecule.copy()
    for n, unit in molecule.chiral_atoms().items():
        if unit['parity']:
            mirror.set_parity(n, 3 - unit['parity'])
    mirror.canonicalize_stereo_groups()
    return mirror


def _separated(product: MoleculeContainer, target: _Target, atom_at: Mapping[int, int]) -> bool:
    """Is the target one diastereomer of what the row made -- reached by separation or by the reaction's own
    selectivity, which no row states?

    A unit the product leaves open, unconfigured or racemic as an AND collection of its own, takes the
    target's configuration (`enrich_from`); every other unit must agree.  Selecting an enantiomer is a
    resolution and not this: a product holding no configured unit outside an AND collection is a racemate
    or achiral, and never gives a `chiral` target -- it does give cis-1,3-cyclobutane, its own mirror.  An
    AND collection of two or more members states a relative configuration, and is matched as it is.  An OR
    collection of the target joins its opened members to the rest when the rest is one isomer already, ABS
    or one OR collection: separated, `c1ccccc1[C@H](C)[C@H](C)O |o1:6|`'s new centre is fixed against the
    old one.
    """
    work = product.copy()
    opened = {unit['owners'] for unit in work.stereo_units()
              if unit['stereogenic'] and not unit['parity'] and isinstance(unit['owners'], int)}
    for (kind, _), members in work.stereo_groups().items():
        if kind == STEREO_AND and len(members) == 1 and isinstance(members[0], int):
            work.set_stereo_group(members[0], 0)
            work.set_parity(members[0], 0)
            opened.add(members[0])
    if not opened or target.chiral and not _pure(work, work.stereo_units()):
        return False
    work.enrich_from(target.compared)
    # the borrowed parity arrives without the collection stating it, `enrich_from` taking a group only
    # all-or-nothing and this one holding a member the product already configures: an opened centre the
    # target states ABS is stated ABS, which is what separating it beside a configured centre establishes
    paired = {atom_at[position]: atom for atom, position in target.position.items()}
    for n in opened:
        if work.parity_of(n) and target.compared.stereo_group_of(paired[n])[0] == STEREO_ABS:
            work.set_stereo_group(n, STEREO_ABS)
    group = max((g for kind, g in work.stereo_groups() if kind == STEREO_OR), default=0)
    for members in target.either:
        atoms = [atom_at[target.position[atom]] for atom in members]
        if opened.isdisjoint(atoms) or not all(work.parity_of(n) for n in atoms):
            continue
        held = {work.stereo_group_of(n) for n in atoms if n not in opened}
        if len(held) > 1 or held and next(iter(held))[0] == STEREO_AND:
            continue
        group += 1
        for n in atoms:
            work.set_stereo_group(n, STEREO_OR, group)
    work.canonicalize_stereo_groups()
    return work == target.compared


def _is_target(products: Sequence[MoleculeContainer], target: _Target) -> bool:
    """Are a forward outcome's products, unioned, the target?

    Constitution exactly, up to the placement of a mobile hydrogen (`_placed`); a configuration the target
    states, exactly; a unit the target leaves unconfigured accepts whatever the row made, which is what lets
    a flat alcohol come from a ketone.  An OR collection accepts its centres configured absolutely with its
    drawn signs, which name the isomer, and never split into collections of their own: in
    `C[C@H](N)C[C@H](C)O |o1:1,4|` the relative configuration is stated, in `|o1:1,o2:4|` it is not.  A
    target that is one diastereomer of a mixture the row makes is the target (`_separated`); one enantiomer
    of a racemate it makes is not.

    The canonical labelling pairs atoms only up to symmetry, so the one pairing it gives is the answer.
    A target configuring one of two constitutionally equivalent centres and leaving the other free may be
    refused where some other pairing would accept it; walking every pairing instead is every automorphism
    of every tert-butyl.
    """
    product = products[0]
    for part in products[1:]:
        product = product.union(part)
    product = _placed(_normalized(product))
    flat = _flat(product)
    if flat != target.flat:
        return False
    if not target.configured:
        return True
    if product == target.compared:
        return True
    if target.position is None:
        return False
    atom_at = {position: n for n, position in flat.canonical_order().items()}
    masked = product.copy()
    for owners in target.free:
        for atom in owners:
            n = atom_at[target.position[atom]]
            if masked.parity_of(n):
                masked.set_parity(n, 0)
    if target.either:
        group = max((g for kind, g in masked.stereo_groups() if kind == STEREO_OR), default=0)
        for members in target.either:
            atoms = [atom_at[target.position[atom]] for atom in members]
            if any(masked.stereo_group_of(n)[0] not in (0, STEREO_ABS) or not masked.parity_of(n)
                   for n in atoms):
                continue
            group += 1
            for n in atoms:
                masked.set_stereo_group(n, STEREO_OR, group)
    masked.canonicalize_stereo_groups()
    return masked == target.compared or _separated(masked, target, atom_at)


def _precursors(parts: Sequence[MoleculeContainer], where: Mapping[int, int],
                hydrogens: tuple[tuple[int, int], ...], either: Sequence[list[int]] = (),
                cache: dict | None = None) -> list[MoleculeContainer]:
    """A reverse outcome's components as the precursors a forward run is offered.

    An OR collection of the target (`either`) whose centres land in more than one component is stated
    absolute in each: two precursors each of unknown absolute configuration leave the product's relative
    configuration unknown, which the target states.

    The spelled hydrogen counts go onto atoms the patch left unknown.  A component holding no atom the
    template reported is untouched target -- a counter-ion -- and rides with the first precursor, as an
    untouched component of a touched input, which the forward run keeps.

    An answer whose patched atoms break the valence collection is no answer, and gives `[]`: a drawn
    `[2H]` stays an atom, so restoring a carbonyl beside it makes a five-valent carbon the forward row
    still accepts.  Only the reported atoms are asked, so a target that is garbage elsewhere is answered.

    Normalized with the collections as patched (`_normalized(stereo=False)`).  `cache` is `retro()`'s, one
    per call: a component as patched -- its bytes and atom numbers -- to its normalized form and the atoms
    breaking the valence collection.  The amine half of an amide is that one
    component under every acyl spelling, and normalizing it is a canonical labelling of its stereo.
    """
    reported = set(where.values())
    split = set()
    for members in either:
        if sum(1 for part in parts if not set(members).isdisjoint(part.atom_numbers)) > 1:
            split.update(members)
    touched, untouched = [], []
    for part in parts:
        part = part.copy()
        ids = set(part.atom_numbers)
        for n in split & ids:
            part.set_stereo_group(n, STEREO_ABS)
        for number, count in hydrogens:
            n = where.get(number)
            if n in ids and part.atom(n).implicit_h is None:
                part.set_hydrogens(n, count)
        key = (part.to_bytes(), tuple(part.atom_numbers))
        known = None if cache is None else cache.get(key)
        if known is None:
            normalized = _normalized(part, stereo=False)
            kekule = normalized.copy()
            kekule.kekule()
            known = normalized, frozenset(n for n, verdict in valence_report(kekule) if verdict == 'violation')
            if cache is not None:
                cache[key] = known
        part, violations = known
        if ids & reported:
            if not violations.isdisjoint(reported):
                return []
            touched.append(part)
        else:
            untouched.append(part)
    if not touched:
        return []
    for part in untouched:
        touched[0] = touched[0].union(part)
    return touched


_SINGLE = frozenset({'-', '-;!@', '-;@', '-@', '-!@'})
_HYBRIDIZATION = _regex(r'^z[1-6](,z[1-6])*$')
_SCREENS: dict[tuple[str, str], dict[int, frozenset[int]]] = {}


def _smirks_bonds(side: str) -> list[tuple[int, int, str]] | None:
    """`(i, j, bond expression)` between the bracket atoms of one SMIRKS side, atoms indexed in order; `None`
    for a side holding an atom outside brackets.  An unwritten bond is single, as the dialect reads it."""
    bonds, rings, stack = [], {}, []
    count, previous, pending, i = 0, None, '', 0
    while i < len(side):
        c = side[i]
        if c == '[':
            j = side.index(']', i)
            if previous is not None:
                bonds.append((previous, count, pending or '-'))
            previous, pending, count, i = count, '', count + 1, j + 1
        elif c == '(':
            stack.append(previous)
            i += 1
        elif c == ')':
            previous = stack.pop()
            i += 1
        elif c == '.':
            previous, pending, i = None, '', i + 1
        elif c.isdigit() or c == '%':
            digits = side[i + 1:i + 3] if c == '%' else c
            i += 3 if c == '%' else 1
            if digits in rings:
                opened, symbol = rings.pop(digits)
                bonds.append((opened, previous, pending or symbol or '-'))
            else:
                rings[digits] = previous, pending
            pending = ''
        elif c in '-=#:~,;!@&/\\$':
            pending += c
            i += 1
        else:
            return None
    return bonds


def _screen(rule: ReactionRule, smirks: str) -> dict[int, frozenset[int]]:
    """`{map number: hybridizations}` a reverse template's target atom must have for the forward row to
    accept the precursor: the slot group's `a`/`z` on a carbon the patch changes only single bonds at.

    Such a carbon keeps its bond orders, so its hybridization, `a` included (`z4`), is the precursor's --
    and every `isomer_forms()` form's, since a mobile hydrogen moves between heteroatoms.  The patch is
    built only for an embedding the screen passes, and building is what a reverse match costs: the
    `[C:1]-[C:101]` query of every C-C coupling meets every C-C bond, sp3-sp3 included."""
    key = (rule.id, smirks)
    screen = _SCREENS.get(key)
    if screen is not None:
        return screen
    screen = {}
    left, _, right = smirks.partition('>>')
    sides = []
    for text in (left, right):
        bonds = _smirks_bonds(text)
        numbers = [int(m.group(1)) if m else None
                   for m in (_regex(r':(\d+)$').search(body) for body in _regex(r'\[([^\]]*)\]').findall(text))]
        if bonds is None:
            _SCREENS[key] = screen
            return screen
        sides.append((numbers, bonds))
    incident = []
    for side, (numbers, bonds) in enumerate(sides):
        at: dict[int, set] = {}
        for i, j, symbol in bonds:
            for a, b in ((i, j), (j, i)):
                if numbers[a] is not None:
                    partner = numbers[b] if numbers[b] is not None else (side, b)
                    at.setdefault(numbers[a], set()).add((partner, symbol))
        incident.append(at)
    groups = _group_table()
    for n in set(sides[0][0]) - {None}:
        changed = incident[0].get(n, set()) ^ incident[1].get(n, set())
        if any(symbol not in _SINGLE for _, symbol in changed) or n // 100 >= len(rule.groups):
            continue
        found = _regex(r'\[([^\]]*):%d\]' % (n % 100)).search(groups[rule.groups[n // 100]].smarts)
        if found is None:
            continue
        terms = found.group(1).split(';')
        if terms[0] not in ('C', 'c', '#6'):
            continue
        allowed = frozenset(range(1, 7))
        for term in terms[1:]:
            if term == 'a':
                allowed &= {4}
            elif _HYBRIDIZATION.match(term):
                allowed &= {int(z[1]) for z in term.split(',')}
        if len(allowed) < 6:
            screen[n] = allowed
    _SCREENS[key] = screen
    return screen


def _screened(template: ReactionTemplate, screen: Mapping[int, frozenset[int]], hybridization: Mapping[int, int]):
    """The `accept` refusing, before its patch is built, an embedding `screen` rules out; `None` for none."""
    if not screen:
        return None
    checks = [(atom, screen[n]) for atom, n in template.reactant_map_numbers.items() if n in screen]
    if not checks:
        return None

    def accept(embedding):
        return all(hybridization[embedding[atom]] in allowed for atom, allowed in checks)
    return accept


_CUTS: dict[str, tuple[tuple[tuple[int, int], ...], tuple[int, ...]]] = {}


def _cuts(smirks: str) -> tuple[tuple[tuple[int, int], ...], tuple[int, ...]]:
    """A reverse SMIRKS's target-side bonds it breaks or changes between numbered atoms, as map-number pairs,
    and the numbered atoms no such bond covers whose bond to an unnumbered atom changes -- a C-H the forward
    step makes, a C-Cl it installs: the disconnection, in the template's numbers."""
    found = _CUTS.get(smirks)
    if found is not None:
        return found
    sides = []
    for text in smirks.split('>>'):
        bonds = _smirks_bonds(text) or []
        numbers = [int(m.group(1)) if m else None
                   for m in (_regex(r':(\d+)$').search(body) for body in _regex(r'\[([^\]]*)\]').findall(text))]
        sides.append((numbers, bonds))
    (left, left_bonds), (right, right_bonds) = sides
    paired = {}
    for i, j, symbol in right_bonds:
        if right[i] is not None and right[j] is not None:
            paired[frozenset((right[i], right[j]))] = symbol
    pairs, atoms = set(), set()
    for i, j, symbol in left_bonds:
        a, b = left[i], left[j]
        if a is not None and b is not None:
            if paired.get(frozenset((a, b))) != symbol:
                pairs.add((min(a, b), max(a, b)))
        elif a is not None or b is not None:
            atoms.add(a if a is not None else b)
    for i, j, _ in right_bonds:
        a, b = right[i], right[j]
        if (a is None) != (b is None):
            atoms.add(a if a is not None else b)
    for pair, symbol in paired.items():
        if not any(frozenset((left[i], left[j])) == pair for i, j, _ in left_bonds):
            a, b = sorted(pair)
            if a in left and b in left:
                pairs.add((a, b))
    atoms.difference_update(n for pair in pairs for n in pair)
    found = tuple(sorted(pairs)), tuple(sorted(atoms))
    _CUTS[smirks] = found
    return found


def retro(molecule: MoleculeContainer, reaction: str | None = None,
          timeout: float | None = None) -> Iterator[EnumeratedReaction]:
    """Every one-step precursor set the corpus turns into `molecule`, as the forward reaction.

    Each row runs backwards through `retro_templates()` -- its `product` column as the query, its groups'
    `precursor` spellings as the patch, one template per combination -- and an answer is kept only when the
    row's own forward templates rebuild the target from it.  So every `EnumeratedReaction` yielded is one
    `react()` yields on its reactants, and the forward row stays the one authority on what is chemistry.

    The reverse query runs with `automorphism_filter=False`: a symmetric query such as Williamson's
    `C-O-C` otherwise reports one of the two ether cuts.  Answers repeating a row and a precursor multiset
    are dropped, which is what collapses a symmetric target.  `reaction` selects rows by name; an unknown
    one raises.  `molecule` is not mutated.

    `timeout` is seconds from the first `next()`: the clock is read between reverse matches, each a patch
    and at most one forward run, and past it `TimeoutError` is raised.  The answers already yielded stand,
    and the error says the enumeration is partial -- a 150-atom peptide has a thousand amide cuts.

    ONE PATCH AT ONE PLACE IS ONE ANSWER, whichever row asked: rows sharing a `product` column and their
    groups' spellings compose the same reverse SMIRKS, and an automorphism of the query reports the same
    atoms again, so the precursors are built once per `(smirks, atoms)` and a `(row, precursors)` pair is
    run forward once, kept or refused.  A component and its `isomer_forms()` are computed once per call.
    An answer is run forward again from canonicalized precursors, and one repeating a row and a canonical
    precursor multiset is dropped.  An embedding the forward row could never accept is refused before its
    patch is built (`_screen`).
    """
    for outcome, _ in _retro(molecule, reaction, timeout):
        yield outcome


def disconnections(molecule: MoleculeContainer, reaction: str | None = None,
                   timeout: float | None = None) -> list[Disconnection]:
    """`retro()`'s answers grouped by the bonds each makes in the target, in the order each was first met.

    A planner chooses among disconnections and then among their rows and leaving groups: an aryl amide
    is one disconnection however many acyl sources and coupling rows answer it.  Cuts related by the
    target's symmetry are one (`automorphism_orbits()`, each atom its own where the search is over budget).
    Past `timeout` the `TimeoutError` carries the disconnections found so far as `args[1]`.
    """
    groups: dict = {}
    try:
        for outcome, cut in _retro(molecule, reaction, timeout):
            groups.setdefault(cut[0], (cut[1], []))[1].append(outcome)
    except TimeoutError as error:
        raise TimeoutError(error.args[0], _grouped(groups)) from None
    return _grouped(groups)


def _grouped(groups: Mapping) -> list[Disconnection]:
    return [Disconnection(bonds, atoms, tuple(answers)) for (bonds, atoms), answers in groups.values()]


def _retro(molecule: MoleculeContainer, reaction: str | None,
           timeout: float | None) -> Iterator[tuple[EnumeratedReaction, tuple]]:
    """`retro()`, each answer with its disconnection: `(key folded over symmetry, (bonds, atoms))`."""
    deadline = None if timeout is None else monotonic() + timeout
    target = _Target(molecule)
    reverse = retro_templates()
    built: dict[tuple, tuple[list[MoleculeContainer], tuple[bytes, ...]]] = {}
    normalized: dict = {}
    forms: dict[int, tuple[MoleculeContainer, list[MoleculeContainer]]] = {}   # holding it pins its id
    tried, answered = set(), set()
    hybridization = {n: target.molecule.hybridization_of(n) for n in target.molecule.atom_numbers}
    orbit = None
    for rule in _selected(reaction_rules(), reaction):
        for retro_template in reverse[rule.id]:
            accept = _screened(retro_template.template, _screen(rule, retro_template.smirks), hybridization)
            for rxn, where in retro_template.template(target.molecule, automorphism_filter=False, report=True,
                                                      accept=accept):
                # `>=`: a clock as coarse as Windows' 15.6 ms reads the deadline itself, and `timeout=0` does no work
                if deadline is not None and monotonic() >= deadline:
                    raise TimeoutError(f'retro() exceeded its {timeout} s; the answers yielded are partial')
                place = (retro_template.smirks, retro_template.hydrogens, tuple(sorted(where.items())))
                if place not in built:
                    precursors = _precursors(rxn.products, where, retro_template.hydrogens, target.either,
                                             normalized)
                    built[place] = precursors, tuple(sorted(p.canonical_bytes for p in precursors))
                precursors, spelled = built[place]
                if not precursors:
                    continue
                key = (rule.id, spelled)
                if key in tried:
                    continue
                tried.add(key)
                for p in precursors:
                    if id(p) not in forms:
                        forms[id(p)] = p, _forms(p)
                if not any(_is_target(outcome.reaction.products, target)
                           for outcome in _outcomes(rule, precursors, forms=[forms[id(p)][1] for p in precursors])):
                    continue
                # the answer is built again from canonical precursors: a collection the reaction states over a
                # reactant and a product centre is retention or inversion, so neither side is relabelled alone
                canonical = []
                for p in precursors:
                    p = p.copy()
                    p.canonicalize_stereo_groups()
                    canonical.append(p)
                answer = (rule.id, tuple(sorted(p.canonical_bytes for p in canonical)))
                if answer in answered:
                    continue
                for outcome in _outcomes(rule, canonical):
                    if _is_target(outcome.reaction.products, target):
                        answered.add(answer)
                        if orbit is None:
                            try:
                                orbit = target.molecule.automorphism_orbits()
                            except AutomorphismBudgetExceeded:
                                orbit = {n: n for n in target.molecule.atom_numbers}
                        pairs, atoms = _cuts(retro_template.smirks)
                        bonds = tuple(sorted((min(where[a], where[b]), max(where[a], where[b])) for a, b in pairs))
                        lost = tuple(sorted(where[a] for a in atoms))
                        key = (frozenset(frozenset((orbit[n], orbit[m])) for n, m in bonds),
                               frozenset(orbit[n] for n in lost))
                        yield outcome, (key, (bonds, lost))
                        break


# --- deprotection ---------------------------------------------------------------------------------

class EnumeratedDeprotection(NamedTuple):
    """One enumerated deprotection: which groups came off, the reaction, and the rows behind it.

    `names`, `rule_ids` and `labels` are parallel tuples because one outcome applies a whole set of
    rules, in the order they fired (most-specific-first).  `reaction` has the untouched molecule as its
    single reactant and the stripped one as its products, mapped 1-1 from 1 with the cleaved group at 0;
    the caller's molecule is never mutated.

    `labels` is the row's name for the atom it sits on, per strip (`_sited`): `aniline_boc`, `phenol_methyl`,
    and on an ester `carboxyl_methyl`, `carboxyl_tbu` or `hydroxyl_acyl` -- each group names its own
    conditions, so a methyl ester saponified and a tert-butyl ester cut by acid are two labels.  `sites` is
    that prefix per strip, from the `site` column of `functional.tsv`, `''` where no group renames the row.
    """
    names: tuple[str, ...]
    reaction: ReactionContainer
    rule_ids: tuple[str, ...]
    labels: tuple[str, ...]
    sites: tuple[str, ...] = ()


class _Claim(NamedTuple):
    """One rule matched at one site that nothing more specific had already taken.

    THE CLAIM IS OVER THE ATOMS THE RULE DELETES, not over its whole match: the atoms it merely reads --
    above all the one it reveals -- are shared context.  That is what makes an N,N-di-Boc amine two Boc
    groups, since the two matches share that nitrogen and nothing else.
    """
    rule: ProtectiveGroup
    atoms: frozenset[int]
    deleted: frozenset[int]


def _carboxyl(molecule: MoleculeContainer, carbon: int, oxygen: int) -> bool:
    """Is `carbon`, single-bonded to `oxygen`, the acyl carbon of a carboxylic ester: `=O` and no other
    heteroatom?  Carbonates and carbamates are not."""
    if molecule.element_of(carbon) != 6 or molecule.order_of(carbon, oxygen) != 1:
        return False
    oxo = False
    for n in molecule.neighbors_of(carbon):
        if n == oxygen or molecule.element_of(n) in (1, 6):
            continue
        if oxo or molecule.element_of(n) != 8 or molecule.order_of(carbon, n) != 2:
            return False
        oxo = True
    return oxo


def _revealed(molecule: MoleculeContainer, claim: _Claim) -> int | None:
    """The atom a claim unmasks: a kept atom of the match bonded to one it deletes."""
    for atom in claim.atoms - claim.deleted:
        if not claim.deleted.isdisjoint(molecule.neighbors_of(atom)):
            return atom
    return None


_SITES_CACHE: list | None = None


def _sites() -> list:
    """The groups of `functional.tsv` that name a site, largest first: `[(query, site atom, prefix)]`."""
    global _SITES_CACHE
    if _SITES_CACHE is None:
        groups = [group for group in _group_table().values() if group.site is not None]
        groups.sort(key=lambda group: -len(group.query))           # stable: table order breaks ties
        _SITES_CACHE = [(group.query, group.site[1], group.site[0]) for group in groups]
    return _SITES_CACHE


#: The family a revealed atom belongs to when no functional group names its site.
_ELEMENT_FAMILY = {7: 'amine', 8: 'hydroxyl', 16: 'thiol'}


def _site(stripped: MoleculeContainer, atom: int | None, rule: ProtectiveGroup) -> str:
    """The prefix `rule` is reported under where it sits on `atom` of the stripped substrate.

    The `site` of the largest functional group whose site atom is `atom`, else the atom's own family
    (`amine`, `hydroxyl`, `thiol`); `''` for a row that is not `sited`, which keeps its own name.  The sites
    live in `functional.tsv`; this only matches them.
    """
    if not rule.sited or atom is None or atom not in stripped.atom_numbers:
        return ''
    # A strip leaves an unmasked azole N at `H_UNKNOWN`, which an `h1` site cannot match: settle a copy,
    # as the composed rung settles every stripped form.  Stable ids survive, so `atom` is still itself.
    settled = stripped.copy()
    settled.kekule()
    settled.thiele()
    for query, site_atom, prefix in _sites():
        if any(mapping[site_atom] == atom for mapping in query.get_mapping(settled)):
            return prefix
    return _ELEMENT_FAMILY.get(stripped.element_of(atom), '')


def _family(site: str, atom_element: int) -> str:
    """The `protects` family a site belongs to: an ester on the acid's O is `carboxyl`, else the element's."""
    return 'carboxyl' if site == 'carboxyl' else _ELEMENT_FAMILY.get(atom_element, '')


def _sited(name: str, site: str) -> str:
    """The reported name: the row's under its site's prefix, `boc` on an aniline being `aniline_boc`; a row
    with no site keeps its own name."""
    return '%s_%s' % (site, name) if site else name


def _claims(molecule: MoleculeContainer, rules: Iterable[ProtectiveGroup]) -> list[_Claim]:
    """Every protecting group in `molecule`, one claim per site, most specific first.

    `rules` arrives sorted by reactant atom count descending (`protective_rules().values()`), and the
    ORDER IS LOAD-BEARING: a site is claimed by the first rule to reach it, and every later match whose
    DELETED atoms meet a standing claim is refused.  That refusal is also the automorphism filter -- a
    tert-butyl's six mappings all delete the same four atoms, so one claim comes out -- and it is what
    keeps `hydroxyl_tbu` out of a Boc.

    A revealed atom must keep a substituent.  Each row guards its own site with a degree primitive
    (`amine_boc` demands `[N;D2,D3]`), but two rows together can consume every neighbour of the atom
    they reveal, and then the product is a bare heteroatom rather than a deprotection.  Only one reading
    of a doubly substituted O can be true, so the second claim is refused -- except on an ester claimed
    from its acyl side, where a smaller alkyl group displaces the acyl claim (`_acyl_rival`).  A refused
    group still shadows its atoms: no smaller row claims inside it, so the Boc of a Boc-NH-Cbz is not read
    as a tert-butyl ether on its own oxygen; it is seen by the next pass, once the Cbz is gone.  A genuinely
    nested group is seen by the next pass, once the outer one is gone.

    A claim deletes the explicit hydrogens of the atoms it deletes: a pentadeuterioethyl ether is
    `phenol_ethyl` as the ethyl ether is.
    """
    claimed = set()
    shadowed = set()                        # a group refused as baring its atom: no smaller row reads inside it
    out = []
    for rule in rules:
        deleted_query_atoms = rule.template.deleted_atoms
        for mapping in rule.template.reactants.get_mapping(molecule):
            deleted = frozenset(mapping[n] for n in deleted_query_atoms)
            # an explicit hydrogen -- a deuterium, a tritium -- goes with the atom it sits on
            deleted |= {y for x in deleted for y in molecule.neighbors_of(x) if molecule.element_of(y) == 1}
            if not claimed.isdisjoint(deleted) or not shadowed.isdisjoint(deleted):
                continue
            bare = _bare(molecule, mapping.values(), deleted, claimed)
            if bare:
                rival = _acyl_rival(molecule, out, bare, deleted)
                if rival is None or _bare(molecule, mapping.values(), deleted, claimed - rival.deleted):
                    shadowed |= deleted     # nothing of the substrate would be left on a revealed atom
                    continue
                out.remove(rival)
                claimed -= rival.deleted
            claimed = claimed | deleted
            out.append(_Claim(rule, frozenset(mapping.values()), deleted))
    return out


def _acyl_rival(molecule: MoleculeContainer, claims: list[_Claim], bare: list[int],
                deleted: frozenset[int]) -> _Claim | None:
    """The acyl-side claim a smaller alkyl-side one displaces from an ester, or `None`.

    One standing claim must be what leaves `bare` bare, it must have deleted the carboxyl carbon of a bare
    ester oxygen, and the new claim must delete no more atoms.  Then the ester is a protected acid: methyl
    benzoate is a `methyl` claim and not a `benzoate` one, allyl acetate an `allyl` one.  The other direction
    never displaces, so a tert-butyl acetate stays `tbu`.
    """
    touching = {n for atom in bare for n in (atom, *molecule.neighbors_of(atom))}
    rivals = [claim for claim in claims if not claim.deleted.isdisjoint(touching)]
    if len(rivals) != 1 or len(deleted) > len(rivals[0].deleted):
        return None
    rival = rivals[0]
    if any(molecule.element_of(atom) == 8 and atom not in rival.deleted
           and any(n in rival.deleted and _carboxyl(molecule, n, atom) for n in molecule.neighbors_of(atom))
           for atom in bare):
        return rival
    return None


def _bare(molecule: MoleculeContainer, atoms, deleted: frozenset[int], claimed: set[int]) -> list[int]:
    """The atoms of a match it would leave with no neighbour outside the deleted atoms."""
    after = claimed | deleted
    return [atom for atom in atoms if atom not in deleted and all(n in after for n in molecule.neighbors_of(atom))]


def protective_group_hits(molecule: MoleculeContainer) -> tuple[GroupHit, ...]:
    """Every protecting group this molecule carries, MOST SPECIFIC FIRST -- the accessor's own order.

    The count is CLAIMS and not matches, so a Boc-protected alcohol reports one `hydroxyl_boc` and no
    `hydroxyl_tbu`, and both a bis-Boc diamine and an N,N-di-Boc amine report two.  A sited row is
    reported under the site it sits on (`_sited`), the other groups on that atom set aside (`_bare_site`): the
    `boc` row on an aniline is `aniline_boc`, and both Bocs of an N,N-di-Boc aniline are.

    `protective_groups()` is this folded to `{name: count}`.
    """
    counted = Counter()
    rows = {}
    claims = _claims(molecule, protective_rules().values())
    for claim in claims:
        name = claim.rule.name
        if claim.rule.sited:
            site = _bare_site(molecule, claim, claims)
            if site is not None:
                name = _sited(name, site)
        counted[name] += 1
        rows[name] = claim.rule.id
    return tuple(GroupHit(rows[name], name, count) for name, count in counted.items())


def protective_groups(molecule: MoleculeContainer) -> dict[str, int]:
    """`{name: count}` for the protecting groups this molecule carries.

    An absent group is absent from the dict, so `'amine_boc' in mol.protective_groups()` is the presence
    test.  A sited row is named for its site (`aniline_boc`); one whose strip cannot be read back to a site
    keeps its bare row name (`boc`), so a caller enumerating the reportable names takes both.  A method and
    not a cached property, because `deprotect()` reads it and a cache goes stale on the first edit.
    `protective_group_hits()` is the same answer with each row's id beside its count.
    """
    return {hit.name: hit.count for hit in protective_group_hits(molecule)}


def _selected_protective(rules: tuple[ProtectiveGroup, ...], names: Sequence[str],
                         protects: Iterable[str] | None) -> tuple[ProtectiveGroup, ...]:
    """The rows a `deprotect()` call may ACT on, filtered by name and by what they reveal.

    Act on, not claim with: claims are always computed against the whole table, so asking for tert-butyl
    ethers on a molecule whose only tert-butyl is half of a Boc answers nothing rather than cleaving the
    Boc down to a carbonate.

    Both filters refuse an unknown value rather than yielding nothing.  The table's order is preserved,
    because it is the specificity order.
    """
    out = rules
    if names:
        known = {rule.name for rule in out}
        unknown = sorted(set(names) - known)
        if unknown:
            raise ValueError('unknown protecting group%s %s; protective.tsv names %d: %s'
                             % ('s' if len(unknown) > 1 else '', ', '.join(repr(n) for n in unknown),
                                len(known), ', '.join(sorted(known))))
        wanted = set(names)
        out = tuple(rule for rule in out if rule.name in wanted)
    if protects is not None:
        if isinstance(protects, str):
            protects = (protects,)
        wanted = set(protects)
        unknown = sorted(wanted - set(PROTECTS_ELEMENTS))
        if unknown:
            raise ValueError('unknown protects %s; the column takes %s'
                             % (', '.join(repr(p) for p in unknown),
                                ', '.join(sorted(PROTECTS_ELEMENTS))))
        # a sited row's family is its site's: a `hydroxyl` row on an acid's O is `carboxyl` (`_family`)
        reach = {'carboxyl'} if 'carboxyl' in wanted else set()
        out = tuple(rule for rule in out if wanted & set(rule.protects) or rule.sited and reach)
    return out


def _claim_families(molecule: MoleculeContainer, claim: _Claim) -> set[str]:
    """What this claim reveals, as `protects` families: a sited row's by the site it sits on."""
    if not claim.rule.sited:
        return set(claim.rule.protects)
    patched = _patch_within(claim.rule.template, molecule, claim.deleted)
    atom = _revealed(molecule, claim)
    if patched is None or atom is None:
        return set(claim.rule.protects)
    return {_family(_site(patched, atom, claim.rule), molecule.element_of(atom))}


def _patch_within(template: ReactionTemplate, molecule: MoleculeContainer,
                  allowed: frozenset[int]) -> MoleculeContainer | None:
    """Apply `template` once, at a site inside `allowed`, and return the whole patched container.

    How a rule is held to its claim without the core needing a "match here" argument: stable ids survive
    a patch, so the atoms an outcome removed are a set difference, and an outcome reaching outside the
    claim was applied at a site this rule does not own.  `allowed` is the claim's DELETED set.

    The products are re-`union`ed rather than left split, because the working molecule has to stay one
    container for the next pass -- otherwise a counter-ion falls out between two deprotections.  The
    products are disjoint components of one container, so the union cannot overlap and `remap=False`
    keeps every atom number -- which is what the reaction's mapping is paired on.
    """
    before = set(molecule.atom_numbers)
    # every embedding: two symmetry-equivalent sites build one structure, and the claim names which site
    deleted = tuple(template.deleted_atoms)
    for rxn in template(molecule, dedupe=False,
                        accept=lambda mapping: all(mapping[n] in allowed for n in deleted)):
        after = set()
        for product in rxn.products:
            after |= set(product.atom_numbers)
        if before - after <= allowed:
            working = rxn.products[0]
            for product in rxn.products[1:]:
                working = working.union(product, remap=False)
            return working
    return None


def _products_key(outcome: EnumeratedDeprotection) -> frozenset:
    """What makes two outcomes the same outcome: the products, as a multiset.

    Not the names -- two site subsets of one rule are the same answer whenever a symmetry relates them.
    `__hash__` is the canonical form, so this compares structures and never SMILES strings.
    """
    return frozenset(Counter(outcome.reaction.products).items())


def _numbered(reactant: MoleculeContainer,
              products: Sequence[MoleculeContainer]) -> ReactionContainer:
    """One deprotection with the imposed 1-1 mapping: contiguous from 1 over the atoms on both sides.

    Paired by ATOM number, which survives a patch and a non-remapping `union`, so no structural search
    is needed.  An atom the strip removed is absent from the products and stays 0; deprotection creates
    none.  Ascending atom number, so the numbering is a function of the reactant and not of the order
    the claims fired.
    """
    kept = set()
    for product in products:
        kept |= set(product.atom_numbers)
    numbers = {}
    for n in reactant.atom_numbers:
        if n in kept:
            numbers[n] = len(numbers) + 1
    return ReactionContainer((_write_numbers(reactant, numbers),),
                             tuple(_write_numbers(p, numbers) for p in products))


def _write_numbers(molecule: MoleculeContainer, numbers: dict[int, int]) -> MoleculeContainer:
    """A copy of `molecule` whose map numbers are `numbers`, and 0 wherever `numbers` says nothing.

    Read before the scope opens: a container with a pending journal refuses a read.
    """
    molecule = molecule.copy()
    writes = [(n, numbers.get(n, 0)) for n in molecule.atom_numbers]
    with molecule.edit():
        for n, number in writes:
            molecule.set_map_number(n, number)
    return molecule


def _bare_site(molecule: MoleculeContainer, claim: _Claim, claims) -> str | None:
    """The site `claim` sits on read on `molecule` with every claim of `claims` revealing the same atom
    stripped, the other groups still on: both acetyls of an N,N-diacetyl aniline sit on an aniline, not one on
    an amide the other makes.  None when no strip stays inside its claim."""
    atom = _revealed(molecule, claim)
    if atom is None:
        return None
    patched = molecule
    for other in claims:
        if other == claim or _revealed(molecule, other) != atom:
            continue
        stripped = _patch_within(other.rule.template, patched, other.deleted)
        if stripped is None or atom not in set(stripped.atom_numbers):
            return None
        patched = stripped
    patched = _patch_within(claim.rule.template, patched, claim.deleted)
    if patched is None:
        return None
    return _site(patched, atom, claim.rule)


_INPUT_SITES: dict = {}                 # id(input) -> (input, its claims, {claim: site}); the input held so
_INPUT_SITES_MAX = 4                    # its id cannot be reused while the entry stands


def _input_site(molecule: MoleculeContainer, claim: _Claim) -> str | None:
    """The site `claim` sits on read on the INPUT `molecule`, as `protective_group_hits` reads it: by
    `_bare_site`, whichever group comes off first.  None when the claim's atoms are not all the input's, a
    strip having renumbered them; the caller reads the site after the strips then.

    Memoized per input: every subset `_strip_sites` takes off one molecule asks again for the same sites,
    and each answer is a strip of the whole molecule."""
    ids = set(molecule.atom_numbers)
    if not set(claim.deleted) <= ids or _revealed(molecule, claim) not in ids:
        return None
    entry = _INPUT_SITES.get(id(molecule))
    if entry is None or entry[0] is not molecule:
        if len(_INPUT_SITES) >= _INPUT_SITES_MAX:
            _INPUT_SITES.pop(next(iter(_INPUT_SITES)))
        entry = _INPUT_SITES[id(molecule)] = (molecule, _claims(molecule, protective_rules().values()), {})
    sites = entry[2]
    if claim not in sites:
        sites[claim] = _bare_site(molecule, claim, entry[1])
    return sites[claim]


def _strip_sites(molecule: MoleculeContainer, chosen: Sequence[int],
                 rules: tuple[ProtectiveGroup, ...]) -> EnumeratedDeprotection | None:
    """Remove exactly the claims at the indices in `chosen`, and nothing else.

    A site is addressed by its index in the claim walk, which needs no id bookkeeping: the walk is
    deterministic and removing one site cannot renumber a lower one, so the indices are walked HIGH TO
    LOW and each is still itself when its turn comes.  The claims are recomputed from the working
    molecule each time rather than carried, because `_patch_within` may `union` and renumber.
    """
    claims = _claims(molecule, rules)
    if not all(0 <= index < len(claims) for index in chosen):
        return None
    working = molecule.copy()
    acted: list[tuple[_Claim, str, str]] = []
    for index in sorted(chosen, reverse=True):
        claim = _claims(working, rules)[index]
        patched = _patch_within(claim.rule.template, working, claim.deleted)
        if patched is None:                 # the claim stood but no outcome stayed inside it
            continue
        site = _input_site(molecule, claim) or _site(patched, _revealed(working, claim), claim.rule)
        acted.append((claim, _sited(claim.rule.name, site), site))
        working = patched
    if not acted:
        return None
    acted.reverse()                         # report in claim order, which is most-specific-first
    return EnumeratedDeprotection(tuple(claim.rule.name for claim, _, _ in acted),
                                  _numbered(molecule, tuple(working.split())),
                                  tuple(claim.rule.id for claim, _, _ in acted),
                                  tuple(label for _, label, _ in acted), tuple(site for _, _, site in acted))


def _strip(molecule: MoleculeContainer, chosen: frozenset[str],
           rules: tuple[ProtectiveGroup, ...], families: set[str] | None = None
           ) -> EnumeratedDeprotection | None:
    """Apply the rules named in `chosen` at every site they claim, until none claims anything.

    `rules` is the WHOLE TABLE and `chosen` the subset, and keeping them separate is the correctness
    argument for partial deprotection: claiming with the subset re-opens every shadow the subset
    excludes, and `hydroxyl_tbu` alone would claim a Boc's tert-butyl half and hand back a carbonate.

    One pass per claim, with the claims recomputed each time -- which makes sequential application its
    own overlap filter, since a site the previous pass deleted cannot be claimed again and one the
    previous cleavage exposed can be.  The atom-count bound is unreachable (every row deletes at least
    one atom, so the molecule strictly shrinks); it guards a future row that regenerates its own site.

    `families` restricts it further to the claims revealing one of those `protects` families, read per
    site: a merged `benzyl` row asked for `amine` acts on an N-benzyl and leaves an O-benzyl.

    Returns `None` when nothing was claimed at all.
    """
    working = molecule.copy()
    names: list[str] = []
    ids: list[str] = []
    labels: list[str] = []
    sites: list[str] = []
    for _ in range(len(molecule)):
        claim = next((c for c in _claims(working, rules) if c.rule.name in chosen
                      and (families is None or families & _claim_families(working, c))), None)
        if claim is None:
            break
        patched = _patch_within(claim.rule.template, working, claim.deleted)
        if patched is None:                 # the claim stood but no outcome stayed inside it
            break
        site = _input_site(molecule, claim) or _site(patched, _revealed(working, claim), claim.rule)
        labels.append(_sited(claim.rule.name, site))
        sites.append(site)
        working = patched
        names.append(claim.rule.name)
        ids.append(claim.rule.id)
    if not names:
        return None
    return EnumeratedDeprotection(tuple(names), _numbered(molecule, tuple(working.split())),
                                  tuple(ids), tuple(labels), tuple(sites))


def _heavy_formula(molecule: MoleculeContainer) -> Counter:
    return Counter({element: n for element, n in molecule.element_counts.items() if element != 1})


def _fitting_counts(classes: list[tuple[Counter, list[int]]], need: Counter) -> Iterator[list[int]]:
    """Every `[how many sites of each class]` whose deltas sum to `need` exactly.

    Pruned on overshoot when no delta is negative, which is every row that builds nothing heavier than it
    deletes; otherwise the walk is the full product of the class sizes.
    """
    prune = all(n >= 0 for delta, _ in classes for n in delta.values())

    def walk(i, left, chosen):
        if i == len(classes):
            if not +left and not -left:
                yield chosen
            return
        delta, sites = classes[i]
        for x in range(len(sites) + 1):
            here = left.copy()
            for element, n in delta.items():
                here[element] -= x * n
            if prune and -here:
                break
            yield from walk(i + 1, here, chosen + [x])
    yield from walk(0, need, [])


def _deprotect_toward(molecule: MoleculeContainer, targets: Sequence[MoleculeContainer],
                     bound: int = 4096) -> Iterator[EnumeratedDeprotection]:
    """`deprotect(molecule, partial=True)` restricted to the site subsets that can give a `targets` component.

    The full strip first, as there; then only the subsets whose heavy-atom formula equals a target's.  A
    site's formula delta is measured once, by stripping it alone, and summed: claims are disjoint, so
    the deltas add.  A group a strip EXPOSES is not a site of `molecule` and is reached by the full strip
    alone.  So a record naming one Boc among twelve acetates costs thirteen single strips and the one
    subset that fits, not `2^13`.  At most `bound` subsets are stripped, largest first, and a subset of
    rows that only delete is stripped only where a component of what is left hashes as a target's
    (`_wl_hash`): which sites come off is a regiochemistry the formula cannot see.
    """
    rules = tuple(protective_rules().values())
    claims = _claims(molecule, rules)
    if not claims:
        return
    full = _strip(molecule, frozenset(rule.name for rule in rules), rules)
    if full is None:
        return
    yield full
    before = _heavy_formula(molecule)
    components = [(frozenset(part.atom_numbers), _heavy_formula(part)) for part in molecule.split()]
    classes: dict[int, dict[tuple, list[int]]] = {}
    for index, claim in enumerate(claims):
        single = _strip_sites(molecule, (index,), rules)
        if single is None:
            continue
        delta = before.copy()
        for part in single.reaction.products:
            delta.subtract(_heavy_formula(part))
        home = next(i for i, (atoms, _) in enumerate(components) if not atoms.isdisjoint(claim.atoms))
        key = tuple(sorted((element, n) for element, n in delta.items() if n))
        classes.setdefault(home, {}).setdefault(key, []).append(index)
    subsets = set()
    for home, grouped in classes.items():
        formula = components[home][1]
        spelled = [(Counter(dict(key)), sites) for key, sites in grouped.items()]
        for target in {tuple(sorted(_heavy_formula(t).items())) for t in targets}:
            need = formula.copy()
            need.subtract(dict(target))
            for counts in _fitting_counts(spelled, need):
                if not any(counts):
                    continue
                for picked in cartesian(*(combinations(sites, x) for x, (_, sites) in zip(counts, spelled))):
                    subsets.add(tuple(sorted(chain.from_iterable(picked))))
                    if len(subsets) >= bound:
                        break
    seen = {_products_key(full)}
    wanted = {_wl_hash(part, set(part.atom_numbers)) for part in targets}
    adjacency = {n: set(molecule.neighbors_of(n)) for n in molecule.atom_numbers}
    for subset in sorted(subsets, key=lambda s: (-len(s), s))[:bound]:
        if all(_deletes_only(claims[index].rule) for index in subset):
            gone = set().union(*(claims[index].deleted for index in subset))
            if not _components_hashed(molecule, adjacency, gone) & wanted:
                continue                # no component of this strip can be a target: not built
        outcome = _strip_sites(molecule, subset, rules)
        if outcome is None:
            continue
        key = _products_key(outcome)
        if key in seen:
            continue
        seen.add(key)
        yield outcome


def _deletes_only(rule: ProtectiveGroup) -> bool:
    """Does `rule` only delete atoms -- no atom created, no bond made -- so its strip's heavy-atom graph is the
    input's less the claim?"""
    template = rule.template
    if template.created_atoms:
        return False
    product_of = {reactant: product for reactant, product in template.mapped_pairs.values()}
    kept = {tuple(sorted((product_of[a], product_of[b]))) for a, b in template.reactant_bonds
            if a in product_of and b in product_of}
    return set(template.product_bonds) <= kept


def _wl_hash(molecule: MoleculeContainer, atoms: set, adjacency=None, rounds: int = 3) -> int:
    """A Weisfeiler-Lehman hash of the heavy atoms of `atoms` by element and bonds alone: equal molecules
    hash equal whatever their bond orders, hydrogens or stereo, so unequal hashes rule a pair out."""
    heavy = [n for n in atoms if molecule.element_of(n) != 1]
    keep = set(heavy)
    neighbours = {n: [m for m in (adjacency[n] if adjacency is not None else molecule.neighbors_of(n))
                      if m in keep] for n in heavy}
    label = {n: molecule.element_of(n) for n in heavy}
    for _ in range(rounds):
        label = {n: hash((label[n], tuple(sorted(label[m] for m in neighbours[n])))) for n in heavy}
    return hash(tuple(sorted(label.values())))


def _components_hashed(molecule: MoleculeContainer, adjacency: dict, gone: set) -> set:
    """`_wl_hash` of each heavy component `molecule` breaks into with the atoms of `gone` deleted."""
    left = {n for n in molecule.atom_numbers if n not in gone and molecule.element_of(n) != 1}
    out = set()
    while left:
        part, stack = set(), [left.pop()]
        while stack:
            x = stack.pop()
            part.add(x)
            for y in adjacency[x]:
                if y in left:
                    left.discard(y)
                    stack.append(y)
        out.add(_wl_hash(molecule, part, adjacency))
    return out


def deprotect(molecule: MoleculeContainer, names: Sequence[str] = (), *,
              protects: Iterable[str] | None = None, partial: bool = False
              ) -> Iterator[EnumeratedDeprotection]:
    """Enumerate deprotections of `molecule`.  Always an iterator; `partial` only widens it.

    `partial=False` (the default) yields at most one outcome, the full strip: every protecting group the
    molecule carries, removed.  `partial=True` yields that first and then every non-empty subset of the
    SITES, largest first, deduped by product multiset -- so a bis-Boc diamine's two symmetry-equivalent
    sites answer once.  The unit is the site and not the rule because chemistry does not go to
    completion on request: `R-N(Boc)2 -> R-NHBoc` is a real outcome.  `2^sites - 1` needs no cap, the
    subsets being generated lazily.

    `names` selects rows by name and `protects` by what they reveal (`'amine'`, `('hydroxyl', 'thiol')`).
    Neither narrows what CLAIMS a site -- claims come from the whole table on every pass -- so
    `deprotect(names=['tbu'])` on a Boc-protected alcohol yields nothing rather than a
    carbonate.  An unknown name or `protects` value raises.
    """
    rules = tuple(protective_rules().values())
    actionable = {rule.name for rule in _selected_protective(rules, names, protects)}
    families = None if protects is None else {protects} if isinstance(protects, str) else set(protects)
    sites = [index for index, claim in enumerate(_claims(molecule, rules))
             if claim.rule.name in actionable
             and (families is None or families & _claim_families(molecule, claim))]
    if not sites:
        return
    # `actionable` and not the names claimed on this pass: a group masked by the one above it is still
    # one the caller asked for, and the alternative would read as a policy about nesting.
    full = _strip(molecule, frozenset(actionable), rules, families)
    if full is None:
        return
    yield full
    if not partial:
        return
    seen = {_products_key(full)}
    for size in range(len(sites) - 1, 0, -1):
        for subset in combinations(sites, size):
            outcome = _strip_sites(molecule, subset, rules)
            if outcome is None:
                continue
            key = _products_key(outcome)
            if key in seen:                 # a symmetry-equivalent site, or a shadow that fell anyway
                continue
            seen.add(key)
            yield outcome
