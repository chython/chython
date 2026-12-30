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
"""Ionic bond splitting, counter-ion assignment and component selection using `tables/salts.tsv`.

`split_salts` cuts ionic bonds. `fix_salt_charges` runs the salt repair stage of `standardize`.
`decompose_salts` reports the assignment without changing the drawing or its log.
"""
from collections.abc import Iterable, MutableSequence
from functools import lru_cache
from typing import NamedTuple
from ._hydrogens import implicify_hydrogens
from ._organometallics import _candidates as _organometallic_candidates
from ._protomers import _candidates as _proton_sites, _positions, _proton_count, neutralize as _neutralize
from ._tables import (ACID_CLASSES, BASE_CLASSES, SALT_CLASSES, SOLVATE_CLASSES, SOLVENT_CLASSES,
                      AcidRow, SaltRow, _species_key, acids_rules_by_role, salts_rows, salts_rows_by_klass,
                      salts_species_keys)
from ..core import (REFUSED, REPAIRED, AutomorphismBudgetExceeded, LogRecord, MoleculeContainer,
                    read_smiles, recording)


__all__ = ['ComponentRow', 'DEFAULT_STABILIZER_CLASSES', 'SaltComposition', 'component_key',
           'decompose_salts', 'fix_salt_charges', 'split_salts']


#: The arena's charge domain, declared in `core/_atom_arena.pxi` and mirrored here as a refusal bound
#: rather than left to raise: an acceptor that would go to -5 refuses its cation and says so.
_CHARGE_MIN = -4

#: A `keep` item is a row id if it contains this, an element symbol otherwise.  Row ids are
#: table-qualified everywhere in this package, so the test is not a heuristic.
_ID_MARK = ':'

_SYMBOLS: dict[str, int] = {}


def _atomic_number(symbol: str, label: str) -> int:
    """`'Na'` -> 11, cached.

    Through a throwaway container because `chython.core` exposes no symbol table.  If core ever grows
    a public `atomic_number()`, this goes.
    """
    if symbol not in _SYMBOLS:
        probe = MoleculeContainer()
        try:
            _SYMBOLS[symbol] = probe.element_of(probe.add_atom(symbol))
        except ValueError:
            raise ValueError(f'{label} item {symbol!r} is none of: a row id (those carry a '
                             f'{_ID_MARK!r}, as in \'salts:water\'), a class '
                             f'({", ".join(SALT_CLASSES)}), or an element symbol') from None
    return _SYMBOLS[symbol]


class _Keep:
    """`keep=` resolved into three sets, once per call.

    Row ids, classes and element symbols.  A `MoleculeContainer` is refused: this argument protects a
    CATION ATOM from being split, and a whole component is not a thing either pass here compares
    against.
    """
    __slots__ = ('ids', 'classes', 'elements')

    def __init__(self, items: Iterable):
        self.ids: set[str] = set()
        self.classes: set[str] = set()
        self.elements: set[int] = set()
        for item in items:
            if isinstance(item, MoleculeContainer):
                raise ValueError(
                    'a MoleculeContainer in `keep` names a whole COMPONENT, and this pass cuts bonds '
                    'inside one component rather than deleting components -- there is nothing for it to '
                    'compare against.  Name the element (keep=[\'Na\']), the row (keep=[\'salts:metal\']) '
                    'or the class (keep=[\'metal_cation\']) instead')
            elif isinstance(item, str):
                if _ID_MARK in item:
                    self.ids.add(item)
                elif item in SALT_CLASSES:
                    self.classes.add(item)
                else:
                    self.elements.add(_atomic_number(item, 'keep'))
            else:
                raise TypeError(f'keep items are row ids, classes or element symbols, not '
                                f'{type(item).__name__}')
        # ids are checked against the table, since a typo would otherwise be a silent no-op.
        unknown = self.ids - {row.id for rows in salts_rows_by_klass().values() for row in rows}
        if unknown:
            raise ValueError(f'keep names no such row: {", ".join(sorted(unknown))}')

    def rows(self, rows: tuple[SaltRow, ...]):
        """The `embed` rows still in play: the ones this keep set does not name."""
        return tuple(r for r in rows if r.id not in self.ids and r.klass not in self.classes)


def _acceptor_atoms(molecule: MoleculeContainer, keep: _Keep) -> set[int]:
    """Every atom that some surviving `charge_acceptor` row names as its `:1`.

    Built once per molecule, not per cation: the answer does not depend on which metal is asking.
    """
    out: set[int] = set()
    for row in keep.rows(salts_rows_by_klass()['charge_acceptor']):
        for mapping in row.query.get_mapping(molecule):
            out.add(mapping[row.anchor])
    return out


def _cation_atoms(molecule: MoleculeContainer, keep: _Keep) -> dict[int, SaltRow]:
    """Cation atom -> the first row that claimed it, in file order and ascending atom order."""
    out: dict[int, SaltRow] = {}
    for row in keep.rows(salts_rows_by_klass()['metal_cation']):
        for mapping in row.query.get_mapping(molecule):
            n = mapping[row.anchor]
            if molecule.element_of(n) not in keep.elements:
                out.setdefault(n, row)
    return dict(sorted(out.items()))


def split_salts(molecule: MoleculeContainer, *, keep: Iterable = ()) -> bool:
    """Cut every ionic cation-acceptor bond and move the charge onto the two ends.  Did anything cut?

    `CC(=O)O[Na]` becomes `CC(=O)[O-].[Na+]`. The atom count stays the same.

    All-or-nothing per cation atom: a dative bond, a neighbour that is not an acceptor, an untabulated
    resulting charge or an implicit hydrogen on the cation refuses the whole atom and logs the reasons.
    `N[Pt](N)(Cl)Cl` therefore comes back intact rather than half-split, and so do ferrocene and the
    metal carbonyls.

    `keep=` takes row ids, classes (`'metal_cation'`, `'charge_acceptor'`) and element symbols; a
    `MoleculeContainer` is refused, this pass having no component to compare one against.
    """
    resolved = _Keep(keep)
    cations = _cation_atoms(molecule, resolved)
    if not cations:
        return False
    acceptors = _acceptor_atoms(molecule, resolved)

    # plan first, entirely in reads: the container refuses a read while a journal is pending, and the
    # all-or-nothing rule needs every condition on an atom known before any bond of it is touched.
    cuts: list[tuple[int, int]] = []
    charges: dict[int, int] = {}
    lines: list[LogRecord] = []
    for n, row in cations.items():
        neighbors = tuple(molecule.neighbors_of(n))
        if not neighbors:
            continue        # a lone ion: nothing to cut.  `decompose_salts` is the pass that counts it.
        reasons: list[str] = []
        hydrogens = molecule.implicit_h_of(n)
        if hydrogens is None:
            reasons.append('its implicit hydrogen count is unknown')
        elif hydrogens:
            reasons.append(f'it carries {hydrogens} implicit hydrogen(s)')
        for m in sorted(neighbors):
            order = molecule.order_of(n, m)
            if order == 8:
                reasons.append(f'the bond to {m} is dative (order 8), which standardize() installs to '
                               f'record coordination that must be preserved')
            elif m not in acceptors:
                reasons.append(f'atom {m} matches no acceptor row, so it cannot take the charge')
            elif molecule.charge_of(m) - 1 < _CHARGE_MIN:
                reasons.append(f'atom {m} is already at charge {molecule.charge_of(m)} and cannot go '
                               f'below {_CHARGE_MIN}')
        new_charge = molecule.charge_of(n) + len(neighbors)
        if new_charge not in row.charges:
            reasons.append(f'cutting {len(neighbors)} bond(s) would leave it at charge {new_charge}, '
                           f'which {row.id} does not tabulate '
                           f'({", ".join(str(c) for c in sorted(row.charges))})')
        if reasons:
            lines.append(LogRecord(row.id, (n,),
                                   f'atom {n} was not split: ' + '; '.join(reasons), REFUSED))
            continue
        for m in sorted(neighbors):
            cuts.append((n, m))
            charges[m] = molecule.charge_of(m) - 1
        charges[n] = new_charge

    if not cuts:
        with recording(molecule, stage='split-salts') as log:
            log.extend(lines)
        return False

    with molecule.edit():
        for n, m in cuts:
            molecule.delete_bond(n, m)
        for n, charge in charges.items():
            molecule.set_charge(n, charge)

    with recording(molecule, stage='split-salts') as log:
        log.extend(lines)
        for n, m in cuts:
            log.append(LogRecord(cations[n].id, (n, m),
                                 f'the bond between {n} and {m} was ionic, not covalent; cut, leaving '
                                 f'{n} at charge {charges[n]} and {m} at {charges[m]}', REPAIRED))
    return True


#: Narrow by design.  Widening is a deliberate act by a caller who has looked; a wide default silently
#: renames records.  Water, the mineral acids, the sulfonic acids and the C1-C2 carboxylic acids are the
#: species a hydrate or an `-HCl` is made of, and nothing else.  The organic solvents, the long and
#: polyfunctional carboxylic acids, the amine bases and the amino acids are all tabulated, all classified,
#: and all parents.
DEFAULT_STABILIZER_CLASSES = ('water', 'mineral_acid', 'sulfonic_acid', 'short_carboxylic_acid')

#: Which classes are a FORMER -- a species added to stabilize a compound.  `quaternary_ammonium` and
#: `metal_cation` are not: they are the cation half of a pair, not something added.
_FORMER_CLASSES = frozenset(ACID_CLASSES + BASE_CLASSES + SOLVATE_CLASSES)

# The priority of an ordinary acid in salts.tsv also applies to unlisted acidic components.
_OTHER_ACID = 2


def _class_set(classes: Iterable[str]) -> frozenset[str]:
    return frozenset((classes,)) if isinstance(classes, str) else frozenset(classes)


class ComponentRow(NamedTuple):
    """One component of the normalized probe, featurized.

    `molecule` and `key` describe the normalized component. `atoms` gives its original atom numbers,
    excluding explicit hydrogens folded into their neighbours. `SaltComposition.without_stabilizers()`
    keeps the drawing, including those hydrogens.

    ONE DRAWN COMPONENT CAN YIELD TWO ROWS.  `CC(=O)O[Na]` is one component as drawn and two after the
    probe's `split_salts()`; the two rows' `atoms` partition the one drawn component.

    `is_lone_metal` is CHARGE-BLIND, and that is load-bearing: a neutral `[Na]` has residual charge 0, so
    keyed on charge it would read as droppable and sodium metal would be stripped off an acid.

    `equivalents` counts the rows that share this component's CANONICAL KEY **and** its ROLE.  A chloride
    on counter-ion duty and a free HCl copy share the canonical key but play different roles, so each
    counts only its own copies; `C[N+](C)(C)C.[Cl-].Cl` gives the on-duty chloride equivalents=1 and the
    stabilizer HCl equivalents=1.
    """
    atoms: tuple[int, ...]
    molecule: MoleculeContainer
    species: str | None
    klass: str | None
    equivalents: int
    heavy_atoms: int
    carbon_count: int
    ring_count: int
    charge: int
    residual_charge: int
    is_lone_metal: bool
    is_organometallic: bool
    role: str
    key: str
    is_ammonia: bool
    is_metal_complex: bool


class SaltComposition(NamedTuple):
    """The inventory `decompose_salts()` returns.

    | member            | is                                                                      |
    | ---               | ---                                                                     |
    | `components`      | every row, in canonical order                                           |
    | `parents`         | the rows whose `role` is `'parent'`                                     |
    | `stabilizers`     | the rows whose `role` is `'stabilizer'`                                 |
    | `tags`            | descriptions of the record and any ambiguity in the selection           |
    | `charge`          | the record's drawn charge                                               |
    | `residual_charge` | the record's intrinsic charge, after `neutralize(keep_charge=False)`     |
    | `drawing`         | a snapshot of the input before normalization                            |
    """
    components: tuple[ComponentRow, ...]
    parents: tuple[ComponentRow, ...]
    stabilizers: tuple[ComponentRow, ...]
    tags: frozenset[str]
    charge: int
    residual_charge: int
    drawing: MoleculeContainer

    def _selected(self, classes: Iterable[str] | None) -> tuple[ComponentRow, ...]:
        if classes is None:
            return self.stabilizers
        wanted = _class_set(classes)
        return tuple(row for row in self.stabilizers if row.klass in wanted)

    def equivalents_by_species(self, *, classes: Iterable[str] | None = None,
                               include_untabulated: bool = False) -> dict[str, int]:
        """Count stabilizers by species, optionally restricted to the given classes.

        Set `include_untabulated=True` to count unlisted components under their normalized keys.
        """
        return {row.species or row.key: row.equivalents for row in self._selected(classes)
                if row.species is not None or include_untabulated}

    def without_stabilizers(self, *, classes: Iterable[str] | None = None) -> MoleculeContainer:
        """Copy the original drawing, omitting whole stabilizer components of the selected classes.

        By default all stabilizers are removed. Retained atoms keep their numbers, coordinates,
        charges, explicit hydrogens and stereochemistry. Use `compose(self.parents)` for the
        normalized components instead.
        """
        out = self.drawing.copy()
        remove = {n for row in self._selected(classes) for n in row.atoms}
        if not remove:
            return out
        keep = {n for row in self.components for n in row.atoms} - remove
        # Original components include the hydrogens folded on the probe. A metal bond cut only
        # on the probe can place retained and selected atoms in the same drawn component.
        doomed = []
        for atoms in out.connected_components:
            if remove.isdisjoint(atoms):
                continue
            if not keep.isdisjoint(atoms):
                raise ValueError('removing a stabilizer would cut a drawn bond. Run split_salts() '
                                 'before decompose_salts() to separate the ions explicitly')
            doomed.extend(atoms)
        with out.edit() as edit:
            for n in doomed:
                edit.delete_atom(n)
        return out

    def compose(self, rows: Iterable[ComponentRow]) -> MoleculeContainer:
        """`rows` as one molecule -- the sugar for putting a chosen selection back together.

        Over `union()` and never `substructure()`: cutting bonds destroys the frame a parity is stated in,
        so `substructure()` drops parities, wedges, stereo groups and CIP descriptors, while `split()` and
        `union()` preserve them.  The rows came from `split()`, so `remap=False` reassembles them at their
        own atom numbers and the result is the selection drawn directly.
        """
        rows = tuple(rows)
        if not rows:
            raise ValueError('compose() of no rows has no molecule; a selection of one component is the '
                             'smallest thing there is to compose')
        mine = {id(row.molecule) for row in self.components}
        if any(id(row.molecule) not in mine for row in rows):
            raise ValueError('compose() takes rows of this composition; a row from another record carries '
                             'atom numbers this one never issued, and `remap=False` would collide')
        out = rows[0].molecule.copy()
        for row in rows[1:]:
            out = out.union(row.molecule, remap=False)
        return out


def _salt_probe(molecule: MoleculeContainer) -> tuple[MoleculeContainer, dict[int, int]]:
    """Normalize a copy and retain the charges immediately after splitting ionic bonds."""
    probe = molecule.copy()
    implicify_hydrogens(probe)
    split_salts(probe)
    probe.thiele()
    drawn = {n: probe.charge_of(n) for n in probe}
    _neutralize(probe, keep_charge=False)
    probe.thiele()
    return probe, drawn


def component_key(component: MoleculeContainer | str) -> str:
    """Return the normalized salt-table key for one molecule or SMILES component.

    Uses the same probe as `decompose_salts()`. Isotopes remain significant. Stereo, atom maps
    and the CXSMILES tail are omitted.
    """
    if isinstance(component, str):
        component = read_smiles(component)
        if not isinstance(component, MoleculeContainer) or component.log.lost():
            raise ValueError('expected one complete molecule SMILES')
    elif not isinstance(component, MoleculeContainer):
        raise TypeError('component_key() takes a MoleculeContainer or a SMILES string')
    probe, _ = _salt_probe(component)
    if probe.connected_components_count != 1:
        raise ValueError('component_key() requires exactly one component after split_salts()')
    return _species_key(probe)


@lru_cache(maxsize=256)
def _discardable_key(item: str) -> str:
    """Resolve a repeated selector once, preserving colons in mapped or aromatic SMILES."""
    if not isinstance(item, str):
        raise TypeError('discardable items must be salt row IDs, class names or SMILES strings')
    if item in SALT_CLASSES:
        return item
    if item.startswith('salts:'):
        if not any(row.id == item for row in salts_rows()):
            raise ValueError(f'discardable names no such row: {item!r}')
        return item
    try:
        return component_key(item)
    except ValueError as error:
        raise ValueError(f'invalid discardable component {item!r}: {error}') from error


def _is_ammonia(component: MoleculeContainer, heavy_atoms: int) -> bool:
    """NH3 or NH4+, including isotopic nitrogen and explicit deuterium."""
    if heavy_atoms != 1 or not (nitrogen := component.atoms_of_element(7)):
        return False
    atom = component.atom(nitrogen[0])
    return not atom.radical and atom.charge in (0, 1) and atom.total_h == 3 + atom.charge


def _metal_features(component: MoleculeContainer) -> tuple[bool, bool]:
    """Does the component contain a metal, and does it have a C–metal or C–B bond?"""
    has_metal = organometallic = False
    for atom in component.atoms():
        if atom.is_metal:
            has_metal = True
        elif atom.element != 5:
            continue
        if any(component.element_of(n) == 6 for n in component.neighbors_of(atom.n)):
            organometallic = True
    return has_metal, organometallic


def _component_rows(molecule: MoleculeContainer) -> list[dict]:
    """Build the same normalized inventory for selection and charge repair."""
    probe, drawn = _salt_probe(molecule)
    keys = salts_species_keys()
    metals = _cation_atoms(probe, _Keep(()))
    acid_sites = salts_rows_by_klass()['protic_acid']
    build: list[dict] = []
    for component in probe.split():
        atoms = tuple(sorted(component.atom_numbers))
        key = _species_key(component)
        has_metal, organometallic = _metal_features(component)
        is_lone_metal = len(atoms) == 1 and has_metal
        row = metals.get(atoms[0]) if is_lone_metal else keys.get(key)
        species, klass = (row.id, row.klass) if row is not None else (None, None)
        charge = sum(drawn[n] for n in atoms)
        residual = int(component)
        is_acid = klass in ACID_CLASSES or any(site.query.is_substructure(component) for site in acid_sites)
        # The table gives each acid and water a priority. Other molecules with a protic
        # site can supply an ordinary acid, even when they are ineligible for removal.
        priority = row.order if row and row.order else (_OTHER_ACID if is_acid else 0)
        heavy_atoms = len(atoms) - len(component.atoms_of_element(1))
        ammonia = _is_ammonia(component, heavy_atoms)
        build.append({'atoms': atoms, 'molecule': component, 'key': key, 'species': species,
                      'klass': klass, 'heavy_atoms': heavy_atoms, 'charge': charge, 'residual_charge': residual,
                      'is_lone_metal': is_lone_metal, 'is_organometallic': organometallic,
                      'is_metal_complex': len(atoms) > 1 and has_metal,
                      'is_ammonia': ammonia, 'is_acid': is_acid, 'priority': priority})
    build.sort(key=lambda row: (row['molecule'].canonical_bytes, row['atoms']))
    return build


_RULE_COUNTER_ION = 'salts:counter-ion'
_RULE_METAL = 'salts:metal-charge'
_RULE_PROTON = 'salts:charge-transfer'


class _ChargePlan(NamedTuple):
    """Metal charge targets and proton donors, or a reason to leave the whole salt intact."""
    metals: tuple[tuple[int, int], ...] = ()
    donors: tuple[tuple[int, SaltRow | AcidRow | None], ...] = ()
    refusal: tuple[str, tuple[int, ...], str] | None = None
    ambiguous: bool = False
    reserved: frozenset[tuple[int, ...]] = frozenset()


def _refused(rule: str, atoms: tuple[int, ...], reason: str, *, ambiguous: bool = False,
             reserve: Iterable[dict] = ()) -> _ChargePlan:
    """Retain possible counter-ions even when no unique repair is available."""
    return _ChargePlan(refusal=(rule, atoms, reason), ambiguous=ambiguous,
                       reserved=frozenset(row['atoms'] for row in reserve))


def _acidic_sites(molecule: MoleculeContainer, rules: tuple[SaltRow, ...]) -> dict[int, SaltRow]:
    """The strongest matching proton donor rule at each neutral atom."""
    best: dict[int, SaltRow] = {}
    for rule in rules:
        for mapping in rule.query.get_mapping(molecule):
            n = mapping[rule.anchor]
            if not molecule.charge_of(n) and (n not in best or rule.order < best[n].order):
                best[n] = rule
    return best


# Only the first three valence electron counts predict an ionic charge here. Water
# and alcohols are available to group 1 and 2 metals except beryllium.
_DETERMINATE_VALENCE = 3
_BERYLLIUM = 4


def _metal_charges(molecule: MoleculeContainer, metals: dict[int, int]) -> _ChargePlan:
    """Infer missing charges on free metals before choosing any proton donors."""
    # A free halide may still belong to a one-coordinate Zn or Mg. Complete its
    # bonds before counting anion equivalents.
    pending, halides = _organometallic_candidates(molecule)
    if pending and (halides or any(not molecule.charge_of(n) for n in pending)):
        return _refused(_RULE_METAL, tuple(pending), 'complete the organometallic with standardize() first')

    total = sum(metals.values())
    anions = total - int(molecule)  # net negative charge outside the free metals
    if total < 0 and anions <= 0:
        return _refused(_RULE_METAL, tuple(metals), 'no drawn anion justifies raising the metal charge')

    # Infer group numbers only for an entirely uncharged set of metals, or to match
    # excess drawn anions. In the latter case the increase must balance the record exactly.
    neutral = not any(metals.values())
    changes: dict[int, int] = {}
    if neutral or total < anions:
        for n, charge in metals.items():
            electrons = molecule.atom(n).valence_electrons
            if not 0 < electrons <= _DETERMINATE_VALENCE:
                reason = ('the valence electron count is not known' if not electrons else
                          f'{electrons} valence electrons give a count and not a charge')
                return _refused(_RULE_METAL, (n,), f'cannot infer an ionic charge for atom {n} because {reason}')
            if charge < electrons:
                if molecule.implicit_h_of(n) != 0:
                    return _refused(_RULE_METAL, (n,), f'charging metal {n} could drop an implicit hydrogen')
                changes[n] = electrons
                total += electrons - charge
        if total < anions or (not neutral and total != anions):
            return _refused(_RULE_METAL, tuple(metals),
                            f'the free metals at their group numbers carry {total:+d} against '
                            f'{anions} drawn anion equivalent(s), so the charges cannot balance')

    return _ChargePlan(tuple(changes.items()))


def _ordered_sites(drawing: MoleculeContainer, sites: dict[int, SaltRow]) -> list[int]:
    """Rank acidic sites by strength, available implicit H and constitutional position."""
    # Start with constitutional classes. Stereo then breaks ties only between
    # equivalent placements, e.g. the two ends of meso-tartaric acid.
    ranks = _positions(drawing, seed=drawing.atoms_order)
    return sorted(sites, key=lambda n: (sites[n].order, not drawing.implicit_h_of(n), ranks[n]))


def _metal_donors(drawing: MoleculeContainer, metals: dict[int, int], deficit: int,
                  taken: tuple[int, ...] = ()) -> _ChargePlan:
    """Fill the metal's remaining equivalents from the strongest unused acidic sites."""
    by_klass = salts_rows_by_klass()
    rules = by_klass['protic_acid']
    if all(drawing.atom(n).valence_electrons in (1, 2) and drawing.element_of(n) != _BERYLLIUM
           for n in metals):
        rules += by_klass['metal_protic']
    sites = _acidic_sites(drawing, rules)
    for n in taken:
        sites.pop(n, None)
    if len(sites) < deficit:
        return _refused(_RULE_PROTON, tuple(metals),
                        f'the free metals need {deficit} more anion equivalent(s) '
                        f'but only {len(sites)} acidic site(s) are available')

    ordered = _ordered_sites(drawing, sites)
    return _ChargePlan(donors=tuple((n, sites[n]) for n in ordered[:deficit]))


def _donor_sites(drawing: MoleculeContainer, row: dict) -> tuple[int | None, ...]:
    """Return equivalent remaining sites, () for an exhausted donor or (None,) for uncertainty."""
    if row['klass'] == 'water':
        return () if row['charge'] else row['atoms']
    component = row['molecule']
    sites = _acidic_sites(component, salts_rows_by_klass()['protic_acid'])
    if sites:
        order = min(rule.order for rule in sites.values())
        options = [n for n, rule in sites.items() if rule.order == order]
    else:
        # Some tabulated acids (HCN, HSCN) have just one hydrogen and no generic site rule.
        options = [atom.n for atom in component.atoms() if atom.total_h]
        if len(options) != 1 or component.total_h_of(options[0]) != 1:
            return (None,)
    if row['charge'] < 0:
        # The probe restored protons at already charged sites. Only the other OH of
        # hydrogen sulfate can still supply a proton, and chloride has none left.
        options = [n for n in options if not drawing.charge_of(n)]
    if len(options) <= 1:
        return tuple(options)
    try:
        orbits = component.automorphism_orbits()
        if len({orbits[n] for n in options}) == 1:
            return tuple(sorted(options, key=component.canonical_order().__getitem__))
    except AutomorphismBudgetExceeded:
        pass
    return (None,)


def _counter_ion_plan(drawing: MoleculeContainer, rows: list[dict], deficit: int, nonmetal: int) -> _ChargePlan:
    """Choose acids for the whole salt and water for any remaining permanent cations."""
    permanent = ammonium = 0
    for row in rows:
        if row['is_ammonia']:
            ammonium += row['charge']
        elif row['is_lone_metal']:
            # The probe may have split a bond that still exists in the drawing.
            if drawing.degree_of(row['atoms'][0]):
                return _ChargePlan()
        elif row['is_metal_complex']:
            return _ChargePlan()
        else:
            # A free proton or a site retaining a labelled hydrogen can survive neutralization.
            # The ring query alone cannot prove that the required double bond is possible.
            if row['residual_charge'] > 0 and (not row['heavy_atoms'] or any(
                    site.query.is_substructure(row['molecule']) for site in acids_rules_by_role()['acid']
                    if site.id != 'acids:ring-amidinium')):
                return _ChargePlan()
            permanent += row['residual_charge'] or min(0, row['charge'])
            # A substituted ring nitrogen can lose its charge on the probe via another N-H.
            # Keep its counter-ion assignment until the drawing itself can make the transfer.
            if row['charge'] > 0 and not row['residual_charge']:
                ring_charges = sum(drawing.element_of(n) == 7 and drawing.charge_of(n) == 1
                                   and drawing.in_ring_of(n) and drawing.total_h_of(n) == 0
                                   and not row['molecule'].charge_of(n) for n in row['atoms'])
                permanent += min(row['charge'], ring_charges)

    # Drawn anions count first. Protonated amines alone do not justify adding an anion.
    permanent = max(0, min(nonmetal, permanent))
    if permanent + ammonium < nonmetal:
        if not permanent and nonmetal == deficit:
            return _ChargePlan()
        return _refused(_RULE_COUNTER_ION, (), 'another cation also lacks a counter-ion', ambiguous=True,
                        reserve=(row for row in rows if row['priority'] or row['klass'] in SOLVENT_CLASSES))

    def implicit_protons(n: int | None) -> int:
        # Only break ties between equivalent sites or copies. The probe folds explicit
        # hydrogens, but repair must leave the atoms in the drawing intact.
        return 0 if n is None or drawing.charge_of(n) else drawing.implicit_h_of(n) or 0

    candidates: dict[tuple[int, int], list[tuple[dict, int | None]]] = {}
    for row in rows:
        if not row['priority']:
            continue
        if deficit > nonmetal and row['residual_charge'] > 0 and row['is_acid']:
            # A dye or nucleotide can supply both its own anion and the metal's.
            # Rank its sites as for a metal salt, ahead of any water of hydration.
            component = row['molecule']
            acids = _acidic_sites(component, salts_rows_by_klass()['protic_acid'])
            sites = [n for n in _ordered_sites(component, acids) if not drawing.charge_of(n)]
        elif row['charge'] > 0 or row['residual_charge']:
            continue
        else:
            # An acid whose site is uncertain still takes priority over water.
            sites = sorted(_donor_sites(drawing, row), key=implicit_protons, reverse=True)
        for index, n in enumerate(sites, start=max(0, -row['charge'])):
            candidates.setdefault((row['priority'], index), []).append((row, n))

    donors: list[int] = []
    selected: list[dict] = []
    for rank in sorted(candidates):
        group = candidates[rank]
        budget = deficit - len(donors)
        if group[0][0]['klass'] == 'water':
            budget = min(budget, permanent)
        if not budget:
            break
        if len(group) > budget:
            # A tie matters only if we have to choose between distinct molecules.
            if len({row['molecule'] for row, _ in group}) > 1:
                selected.extend(row for row, _ in group)
                return _refused(_RULE_COUNTER_ION, (), 'distinct counter-ions have the same priority',
                                ambiguous=True, reserve=selected)
            group = sorted(group, key=lambda item: implicit_protons(item[1]), reverse=True)[:budget]
        selected.extend(row for row, _ in group)
        for row, n in group:
            if n is None:
                return _refused(_RULE_COUNTER_ION, row['atoms'], 'the acidic site is ambiguous',
                                ambiguous=True, reserve=selected)
            donors.append(n)
    if len(donors) < nonmetal:
        return _refused(_RULE_COUNTER_ION, (), 'too few counter-ions to balance the drawing', reserve=selected)

    # A separate base could carry the same acid as an amine salt.
    if any(row['is_acid'] and not row['charge'] for row in selected):
        for row in rows:
            if row['charge'] or row['residual_charge']:
                continue
            if row['klass'] in BASE_CLASSES or (row['klass'] is None and not row['is_acid']
                                                and row['molecule'].atoms_of_element(7)):
                return _refused(_RULE_COUNTER_ION, row['atoms'], 'a separate base can also take the acid',
                                ambiguous=True, reserve=selected)
    return _ChargePlan(donors=tuple((n, None) for n in donors))


def _metal_acid(drawing: MoleculeContainer, rows: list[dict], metal_charge: int, deficit: int) -> _ChargePlan | None:
    """A single acid can carry additional positive charge on amines or a metal complex."""
    partners = [row for row in rows if not row['is_lone_metal'] and row['klass'] != 'water']
    if len(partners) != 1:
        return None
    row = partners[0]
    if not row['is_acid']:
        return None
    acids = _acidic_sites(drawing, salts_rows_by_klass()['protic_acid'])
    if row['is_metal_complex']:
        # The coordinated metal's oxidation state is outside this pass. Only pair
        # free metals with a complete set of unbound acid sites on the ligand.
        if row['charge'] <= 0 or row['residual_charge'] != row['charge'] or any(
                drawing.atom(m).is_metal for n in acids for m in drawing.neighbors_of(n)):
            return None
        if len(acids) == deficit or (len(acids) == metal_charge and not any(r['klass'] == 'water' for r in rows)):
            return _ChargePlan(donors=tuple(acids.items()))
        return None
    if row['residual_charge']:
        return None
    # Require the neutralization probe to confirm every ammonium and the metal to
    # have exactly enough acid sites. Never spend an alcohol to neutralize an amine.
    protons = _proton_sites(drawing, 'acid', _positions(drawing))
    amines = [(n, rule) for n, rule in protons.items() if rule.id == 'acids:ammonium'
              and n in row['atoms'] and not row['molecule'].charge_of(n)]
    if amines and len(amines) + len(acids) == deficit:
        return _ChargePlan(donors=tuple(amines) + tuple(acids.items()))
    return None


def _metal_halides(drawing: MoleculeContainer, rows: list[dict], metals: dict[int, int],
                   deficit: int) -> _ChargePlan | None:
    """Recognize a complete metal halide even when the other cations lack their own anions."""
    if not all(q > 0 for q in metals.values()) or not any(
            atom.is_metal and atom.charge > 0 and atom.valence_electrons > _DETERMINATE_VALENCE
            for atom in drawing.atoms()):
        return None
    if any(row['charge'] > row['residual_charge'] for row in rows if not row['is_lone_metal']):
        return None
    pending, halides = _organometallic_candidates(drawing)
    neutral = [n for n in halides if not drawing.charge_of(n)]
    # No inferred oxidation state and no choice of a subset of the halides.
    if pending or not 0 < len(neutral) <= deficit:
        return None
    if len(neutral) < deficit and (not metals or len(halides) < sum(metals.values())
                                   or any(row['klass'] in SOLVATE_CLASSES for row in rows)):
        return None
    rule = next(r for r in salts_rows_by_klass()['protic_acid'] if r.id == 'salts:hydrogen-halide')
    return _ChargePlan(donors=tuple((n, rule) for n in neutral))


def _charge_plan(drawing: MoleculeContainer, *, rows: list[dict] | None = None) -> _ChargePlan:
    """Plan a repair without changing either the drawing or its normalized rows."""
    metals = {atom.n: atom.charge for atom in drawing.atoms() if atom.is_metal and not atom.degree}
    charge = int(drawing)
    if not metals and (charge <= 0 or drawing.connected_components_count < 2):
        return _ChargePlan()

    nonmetal = charge - sum(metals.values())
    plan = _metal_charges(drawing, metals) if metals else _ChargePlan()
    if plan.refusal:
        return plan
    metals.update(plan.metals)
    deficit = nonmetal + sum(metals.values())
    if not deficit:
        return plan

    # An amino acid can already be a zwitterion. Its ammonium then supplies the
    # proton to remove even when the component is neutral and water is available.
    if nonmetal > 0 or (metals and any(drawing.charge_of(n) == 1 for n in drawing.atoms_of_element(7))):
        if rows is None:
            rows = _component_rows(drawing)
        if metals:
            acid = _metal_acid(drawing, rows, sum(metals.values()), deficit)
            if acid:
                return _ChargePlan(plan.metals, acid.donors)

    # Reserve acids for the mixed salt before allowing free metals to use alcohols.
    donors = ()
    if nonmetal > 0:
        ions = _counter_ion_plan(drawing, rows, deficit, nonmetal)
        if not ions.donors:
            if not plan.metals and not ions.ambiguous:
                return _metal_halides(drawing, rows, metals, deficit) or ions
            return ions
        donors = ions.donors
    if len(donors) < deficit:
        more = _metal_donors(drawing, metals, deficit - len(donors), tuple(n for n, _ in donors))
        if more.refusal:
            if nonmetal > 0 and not plan.metals:
                return _metal_halides(drawing, rows, metals, deficit) or more
            return more
        donors += more.donors
    return _ChargePlan(plan.metals, donors)


def _repair_salt_charges(molecule: MoleculeContainer, log: MutableSequence, *, fix_hydrogens: bool = True) -> set[int]:
    """Validate the whole assignment against the original drawing and apply it in one edit."""
    plan = _charge_plan(molecule)
    if plan.refusal:
        log.append(LogRecord(*plan.refusal, severity=REFUSED))
        return set()
    if not plan.metals and not plan.donors:
        return set()

    charges = dict(plan.metals)
    hydrogens = {}
    repairs = []
    for n, charge in plan.metals:
        action = 'raised' if molecule.charge_of(n) else 'charged'
        repairs.append(LogRecord(_RULE_METAL, (n,), f'free metal {n} {action} to {charge:+d}, its group number',
                                 REPAIRED))
    for n, site in plan.donors:
        rule = _RULE_PROTON if site else _RULE_COUNTER_ION
        ammonium = isinstance(site, AcidRow)
        if molecule.charge_of(n) != int(ammonium):
            log.append(LogRecord(rule, (n,), f'deprotonation requires charge {int(ammonium):+d} at atom {n}', REFUSED))
            return set()
        count = _proton_count(molecule, n, -1, rule, log)
        if count is None:
            return set()
        charges[n] = molecule.charge_of(n) - 1
        hydrogens[n] = count
        if ammonium:
            reason = f'atom {n} matches {site.id} and lost an excess proton in a metal salt'
        elif site:
            reason = f'atom {n} matches {site.id} at acidity rung {site.order} and lost a proton to balance the metal'
        else:
            reason = f'atom {n} lost an implicit proton to balance the salt'
        repairs.append(LogRecord(rule, (n,), reason, REPAIRED))

    with molecule.edit() as edit:
        for n, charge in charges.items():
            edit.set_charge(n, charge)
        if fix_hydrogens:
            for n, count in hydrogens.items():
                edit.set_hydrogens(n, count)
    log.extend(repairs)
    return set(charges)


def fix_salt_charges(molecule: MoleculeContainer) -> bool:
    """Run the salt charge repair stage of `standardize()` in place.

    For permanent cations, count drawn anions first, then strong acids, other acids and finally
    water as hydroxide. Ammonium can take a counter-ion from an acid. Group 1 and 2 metals
    except beryllium can also form alkoxides. A complete metal salt can coexist with a
    residual positive charge on a complex or another cation. Ambiguous assignments stay intact.

    Return whether any charges changed. Only formal charges and implicit hydrogen counts are edited.
    """
    with recording(molecule, stage='fix-salt-charges') as log:
        return bool(_repair_salt_charges(molecule, log))


def _reserve_counter_ions(rows: list[dict], plan: _ChargePlan) -> tuple[bool, list[dict], bool]:
    """Pair ions at their planned charges. Keep the drawn charges for reporting and selection."""
    targets = dict(plan.metals)
    donors = {n for n, _ in plan.donors}
    intrinsic = 0
    metals = []
    ions = []
    for row in rows:
        atoms = row['atoms']
        residual = row['residual_charge']
        if row['is_lone_metal']:
            charge = targets.get(atoms[0], row['charge'])
            metals.append(charge)
            intrinsic += charge
        else:
            charge = row['charge'] - len(donors.intersection(atoms))
            if residual > 0 and charge < row['charge']:
                # A deprotonated group on a permanent cation first balances that
                # component. Only its net anion can be paired with a free metal.
                residual = max(0, min(residual, charge))
            # ND4+ and NH4+ have the same partners even though only NH4+ neutralizes.
            if not row['is_ammonia']:
                intrinsic += residual
        row['is_partner'] = (charge < 0 and not residual) or (row['is_acid'] and not charge)
        row['on_duty'] = False
        if charge and (not residual or row['is_ammonia']):
            ions.append((row, charge))

    # Leave an acid for ammonium when the other cation can take hydroxide or alkoxide.
    if any(row['is_ammonia'] for row in rows):
        ions.sort(key=lambda pair: pair[0]['klass'] not in SOLVATE_CLASSES)
    budget = abs(intrinsic)
    for row, charge in ions:
        if budget <= 0:
            break
        if charge * intrinsic < 0:
            row['on_duty'] = True
            budget -= abs(charge)

    net = sum(row['charge'] for row in rows)
    if metals and not (plan.metals or plan.donors) and (0 in metals or net):
        # A metal whose charge could not be assigned may need any of the acids or anions.
        for row in rows:
            if row['is_partner']:
                row['on_duty'] = True
    metal_pair = bool(metals) and any(row['is_partner'] and row['on_duty'] for row in rows)
    ammonium = _ammonium_duty(rows)

    # A refused assignment can still identify possible counter-ions. Only a shortage
    # of donors warrants keeping solvent as well. Tied acids can still lose their water.
    ambiguous = plan.ambiguous
    if plan.refusal:
        shortage = net > 0 and not plan.ambiguous
        for row in rows:
            if row['atoms'] in plan.reserved:
                row['on_duty'] = True
            if shortage and row['klass'] in SOLVATE_CLASSES and not row['charge']:
                row['on_duty'] = True
                ambiguous = True
        if shortage and metals and net > sum(metals):
            ambiguous = True
    return metal_pair, ammonium, ambiguous


def _ammonium_duty(rows: list[dict]) -> list[dict]:
    """Keep the possible counter-ions of ammonia, even after proton transfer.

    A chloride already balancing sodium belongs to that salt. Water and alcohols describe a
    solution of ammonia. When several acids could belong to ammonium, preserve all candidates.
    """
    ammonia = [row for row in rows if row['is_ammonia']]
    if not ammonia:
        return []
    ammonium = [row for row in ammonia if row['charge'] > 0]
    # A permanent anion such as tetrafluoroborate requires an actual ammonium counter-ion.
    balances_anion = any(row['on_duty'] for row in ammonium)
    partners = []
    for row in rows:
        if row['on_duty']:
            continue
        if row['klass'] in SOLVATE_CLASSES:
            # Keep drawn OH- or alkoxide with NH4+ even beside another parent. Aqueous
            # ammonia still describes a solution and does not get the ammonium_salt tag.
            if ammonium and row['charge'] < 0:
                row['on_duty'] = True
        elif row['is_partner'] or (balances_anion and row['charge'] < 0):
            row['on_duty'] = True
            partners.append(row)
    return partners


def _tags(build: list[dict], roles: list[str], guarded: bool, ammonium: list[dict],
          competing_ions: bool) -> frozenset[str]:
    """Describe both the drawing and the selected partition."""
    tags = set()
    if len(build) == 1:
        tags.add('single')
    if guarded:
        tags.add('stabilizer_only')
    if competing_ions:
        tags.add('ambiguous_salt')
    if sum(row['charge'] for row in build) != 0:
        tags.add('charge_unbalanced')
    if any(row['is_metal_complex'] for row in build):
        tags.add('metal_complex')
    if ammonium:
        tags.add('ammonium_salt')
        # A removable acid beside a retained amino acid may belong to that amine instead.
        competing = any(row['eligible'] for row in ammonium) and any(
            not row['eligible'] and any(atom.element == 7 for atom in row['molecule'].atoms())
            for row in ammonium)
        if len(ammonium) > sum(row['is_ammonia'] for row in build) or competing:
            tags.add('ambiguous_salt')

    formers = {row['species'] for row in build if row['klass'] in _FORMER_CLASSES}
    if len(formers) > 1:
        tags.add('competing_formers')
    if len(build) > 1:
        # A SOLVENT TAG NEEDS THE COMPONENT DRAWN NEUTRAL.  `klass` is read off the neutralized probe,
        # which is right for identity -- a conjugate is not a row -- and wrong for this question: the
        # hydroxide of `[OH-].[Na+]` keys as water and is the counterion, not solvent of crystallization.
        if any(row['klass'] == 'water' and not row['charge'] and not row['on_duty'] for row in build):
            tags.add('hydrate')
        if any(row['klass'] in SOLVENT_CLASSES and not row['charge'] and not row['is_partner'] for row in build):
            tags.add('solvate')

    parents = [row for row, role in zip(build, roles) if role == 'parent']
    stabilizers = [row for row, role in zip(build, roles) if role == 'stabilizer']
    if any(row['residual_charge'] for row in parents):
        tags.add('ion_pair')

    acids = [row for row in build if row['is_acid']]
    if acids and sum(not row['is_lone_metal'] for row in build) > 1:
        tags.add('acid_salt')
    if any(row['klass'] in BASE_CLASSES and any(acid is not row for acid in acids) for row in build):
        tags.add('base_salt')

    metals = [row for row in parents if row['is_lone_metal']]
    if metals:
        partnered = any(row['is_partner'] for row in build)
        if partnered:
            tags.add('metal_salt')
        if any(not row['charge'] for row in metals):
            tags.add('charges_undrawn' if partnered else 'elemental_metal')

    if stabilizers:
        # Count potential parents outside the salt. A counter-ion or a solvent kept by the
        # choice of classes does not compete for the same acid or solvent.
        unpaired = sum(1 for row in parents if not (row['on_duty'] or row['is_lone_metal'] or row['is_ammonia']
                                                   or row['residual_charge'] or row['klass'] in SOLVATE_CLASSES))
        if ('metal_salt' in tags or unpaired > 1) and any(row['is_acid'] for row in stabilizers):
            tags.add('ambiguous_salt')
        if unpaired and ('metal_salt' in tags or ammonium) and any(
                row['klass'] in SOLVATE_CLASSES and not row['charge'] for row in stabilizers):
            tags.add('ambiguous_salt')

    if len(parents) > 1 and not any(row['klass'] in _FORMER_CLASSES or row['is_lone_metal']
                                    or row['on_duty'] for row in parents):
        tags.add('mixture')
    return frozenset(tags)


def decompose_salts(molecule: MoleculeContainer, *, classes=DEFAULT_STABILIZER_CLASSES,
                    max_atoms: int | None = None, discardable=()) -> SaltComposition:
    """Read `molecule` as its components, each featurized.  Changes nothing, logs nothing.

        smiles('NCC(=O)O.OC(=O)C(F)(F)F.O').decompose_salts().equivalents_by_species()
        # {'salts:tfa': 1, 'salts:water': 1}

    ONE DRAWING PER COMPONENT, which is what makes the answer comparable across a corpus: the work runs
    on a copy that is hydrogen-implicified, salt-split, neutralized and aromatized, so the charge-balanced
    spellings of sodium acetate (`CC(=O)[O-].[Na+]`, `CC(=O)O[Na]`) report the same rows.

    A stabilizer must meet the selection and size limits below. Intrinsically charged components,
    metals, organometallics, ammonia and counter-ions stay. If the remaining parents consist only of
    unpaired metals, ammonia and recognized solvents, every component becomes a parent.
    An ammine drawn as a neutral metal, ammonia and water can lose its water.

    | argument      | is                                                                          |
    | ---           | ---                                                                         |
    | `classes`     | which `klass` values may be a stabilizer                                    |
    | `max_atoms`   | heavy-atom ceiling on a stabilizer; `None` is no ceiling                     |
    | `discardable` | single-component SMILES, species row IDs or additional class names           |
    """
    wanted = _class_set(classes)
    if isinstance(discardable, str):
        discardable = (discardable,)
    named = frozenset(_discardable_key(item) for item in discardable)
    drawing = molecule.copy()
    build = _component_rows(drawing)
    for row in build:
        row['eligible'] = (not (row['residual_charge'] or row['is_lone_metal'] or row['is_metal_complex']
                                or row['is_organometallic'] or row['is_ammonia'])
                           and (row['klass'] in wanted or row['klass'] in named
                                or row['species'] in named or row['key'] in named)
                           and (max_atoms is None or row['heavy_atoms'] <= max_atoms))
    plan = _charge_plan(drawing, rows=build)
    metal_pair, ammonium, ambiguous = _reserve_counter_ions(build, plan)
    roles = ['stabilizer' if row['eligible'] and not row['on_duty'] else 'parent' for row in build]
    # A counter-ion can supply the parent in a salt hydrate. A lone metal or ammonia alone cannot.
    guarded = not metal_pair and not any(role == 'parent' and not row['is_lone_metal'] and not row['is_ammonia']
                                         and row['klass'] not in SOLVATE_CLASSES for row, role in zip(build, roles))
    # Some ammines are drawn as a neutral metal and separate NH3 ligands.
    # Remove only water from this drawing. NH3 or a free metal alone stays in solution.
    if (guarded and any(row['is_ammonia'] for row in build) and any(row['is_lone_metal'] for row in build)
            and 'stabilizer' in roles
            and all(not row['charge'] and (row['is_ammonia'] or row['is_lone_metal'] or row['klass'] == 'water')
                    for row in build)):
        guarded = False
    if guarded:
        roles = ['parent'] * len(build)

    # counts keyed by (canonical key, role): a component on duty and a free copy of the same structure
    # play different parts, so the on-duty row reports 1 and the stabilizer row reports its own count.
    counts: dict[tuple[str, str], int] = {}
    for row, role in zip(build, roles):
        k = (row['key'], role)
        counts[k] = counts.get(k, 0) + 1

    components = tuple(ComponentRow(row['atoms'], row['molecule'], row['species'], row['klass'],
                                    counts[(row['key'], role)], row['heavy_atoms'],
                                    row['molecule'].carbon_count, row['molecule'].rings_count,
                                    row['charge'], row['residual_charge'], row['is_lone_metal'],
                                    row['is_organometallic'], role, row['key'],
                                    row['is_ammonia'], row['is_metal_complex'])
                       for row, role in zip(build, roles))
    return SaltComposition(components,
                           tuple(row for row in components if row.role == 'parent'),
                           tuple(row for row in components if row.role == 'stabilizer'),
                           _tags(build, roles, guarded, ammonium, ambiguous),
                           sum(row.charge for row in components),
                           sum(row.residual_charge for row in components), drawing)
