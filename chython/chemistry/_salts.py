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

`split_salts` works per metal atom. `fix_salt_charges` repairs missing counter-ion charges for
permanent cations. `decompose_salts` reports the assignment without changing the drawing or its log.
"""
from collections.abc import Iterable, MutableSequence
from functools import lru_cache
from typing import NamedTuple
from ._hydrogens import implicify_hydrogens
from ._implicit import environment_of
from ._protomers import _positions, neutralize as _neutralize
from ._tables import (ACID_CLASSES, BASE_CLASSES, SALT_CLASSES, SOLVATE_CLASSES, SOLVENT_CLASSES,
                      SaltRow, _species_key, acids_rules_by_role, salts_rows, salts_rows_by_klass,
                      salts_species_keys)
from ..core import (REFUSED, REPAIRED, AutomorphismBudgetExceeded, LogRecord, MoleculeContainer,
                    read_smiles, recording)
from ..core._core import valence_check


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
_RULE_COUNTER_ION = 'salts:counter-ion'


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
                      'is_ammonia': ammonia, 'is_acid': is_acid, 'priority': priority, 'on_duty': False,
                      'is_partner': (charge < 0 and not residual) or (is_acid and not charge)})
    build.sort(key=lambda row: (row['molecule'].canonical_bytes, row['atoms']))
    return build


def _counter_ion_duty(drawing: MoleculeContainer, rows: list[dict]) -> list[int] | None:
    """Protect counter-ions and return the sites to deprotonate, or None for an ambiguous assignment.

    A component whose residual charge is 0 but whose DRAWN charge is nonzero and opposite in sign to the
    record's intrinsic charge stays, up to `|intrinsic|` equivalents of it.  Residual charge alone would
    let a chloride leave a quaternary ammonium; the record's charge balance alone would take the water
    off a sodium sulfonate monohydrate together with the sulfonate.  This clause does both.
    """
    # ND4+ retains its charge because neutralize() only moves implicit hydrogens. Let
    # _ammonium_duty assign its anion by the same rule as NH4+ without changing the isotope.
    intrinsic = sum(row['residual_charge'] for row in rows if not row['is_ammonia'])
    if not intrinsic:
        return []
    budget = abs(intrinsic)
    for row in rows:                                      # canonical order, so the choice is the same
        if budget <= 0:
            break
        charge = row['charge']
        if charge * intrinsic < 0 and (not row['residual_charge'] or row['is_ammonia']):
            row['on_duty'] = True
            budget -= abs(charge)

    # A net positive drawing may just be a protonated amine. Require an uncovered permanent
    # charge as well. Free metals and ammonia have separate assignment rules below.
    budget = min(budget, sum(row['charge'] for row in rows))
    if intrinsic < 0 or budget <= 0:
        return []
    for row in rows:
        if row['is_lone_metal'] or row['is_metal_complex'] or row['is_ammonia']:
            return []
        # A free proton or a site retaining a labelled hydrogen can survive neutralization.
        if row['residual_charge'] > 0:
            if not row['heavy_atoms'] or any(site.query.is_substructure(row['molecule'])
                                              for site in acids_rules_by_role()['acid']):
                return []
    return _infer_counter_ions(drawing, rows, budget)


def _acidic_sites(molecule: MoleculeContainer, rules: tuple[SaltRow, ...]) -> dict[int, SaltRow]:
    """The strongest matching proton donor rule at each neutral atom."""
    best: dict[int, SaltRow] = {}
    for rule in rules:
        for mapping in rule.query.get_mapping(molecule):
            n = mapping[rule.anchor]
            if not molecule.charge_of(n) and (n not in best or rule.order < best[n].order):
                best[n] = rule
    return best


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


def _infer_counter_ions(drawing: MoleculeContainer, rows: list[dict], budget: int) -> list[int] | None:
    """Reserve counter-ions by acid strength, taking one proton per copy before a second."""
    def implicit_protons(n: int | None) -> int:
        # Only break ties between equivalent sites or copies. The probe folds explicit
        # hydrogens, but repair must leave the atoms in the drawing intact.
        return 0 if n is None or drawing.charge_of(n) else drawing.implicit_h_of(n) or 0

    candidates: dict[tuple[int, int], list[tuple[dict, int | None]]] = {}
    for row in rows:
        if not row['priority'] or row['charge'] > 0 or row['residual_charge']:
            continue
        # Reserve an acid even if no unique site is known. Skipping it could turn water
        # into hydroxide in the presence of a stronger acid.
        sites = sorted(_donor_sites(drawing, row), key=implicit_protons, reverse=True)
        for index, n in enumerate(sites, start=-row['charge']):
            candidates.setdefault((row['priority'], index), []).append((row, n))

    donors: list[int] = []
    for rank in sorted(candidates):
        group = candidates[rank]
        # A tie matters only if we have to choose between distinct molecules.
        if len(group) > budget:
            if len({row['molecule'] for row, _ in group}) > 1:
                for row, _ in group:
                    row['on_duty'] = True
                return None
            group = sorted(group, key=lambda item: implicit_protons(item[1]), reverse=True)[:budget]
        for row, _ in group:
            row['on_duty'] = True
        for _, n in group:
            if n is None:
                return None
            donors.append(n)
        budget -= len(group)
        if not budget:
            break
    # A separate base could carry the same acid as an amine salt. Keep the acid but
    # decline to assign it to either parent.
    if any(row['on_duty'] and row['is_acid'] and not row['charge'] for row in rows):
        for row in rows:
            if row['charge'] or row['residual_charge']:
                continue
            if row['klass'] in BASE_CLASSES or (row['klass'] is None and not row['is_acid']
                                                and row['molecule'].atoms_of_element(7)):
                return None
    return donors


def fix_salt_charges(molecule: MoleculeContainer) -> bool:
    """Deprotonate missing counter-ions of permanent cations in place. Return whether any changed.

    Drawn anions count first, then strong acids, other acids and finally water as hydroxide.
    A tie between distinct candidates, an uncertain proton site or an insufficient number of
    donors leaves the whole drawing intact.

    This explicit pass changes formal charges and implicit hydrogen counts only. Free metals
    are handled by `standardize()`.
    """
    charge = int(molecule)
    if charge <= 0 or molecule.connected_components_count < 2:
        return False
    donors = _counter_ion_duty(molecule, _component_rows(molecule))
    with recording(molecule, stage='fix-salt-charges') as log:
        if donors is None:
            log.append(LogRecord(_RULE_COUNTER_ION, (), 'the counter-ion or its acidic site is ambiguous', REFUSED))
            return False
        if not donors:
            return False
        if len(donors) != charge:
            log.append(LogRecord(_RULE_COUNTER_ION, (), 'the selected counter-ions cannot balance the drawing',
                                 REFUSED))
            return False

        # Site recognition used a normalized copy. Check every proposed edit against the input
        # before writing any of them, especially hydrogens folded into the probe.
        changes = {}
        for n in donors:
            count = molecule.implicit_h_of(n)
            if not count or molecule.charge_of(n):
                log.append(LogRecord(_RULE_COUNTER_ION, (n,),
                                     'deprotonation requires a neutral site with an implicit hydrogen', REFUSED))
                return False
            order_sum, environment, aromatic = environment_of(molecule, n)
            if not aromatic and valence_check(molecule.element_of(n), -1, molecule.radical_of(n),
                                              order_sum, count - 1, environment) == 'violation':
                log.append(LogRecord(_RULE_COUNTER_ION, (n,), 'deprotonation would break valence', REFUSED))
                return False
            changes[n] = count - 1

        with molecule.edit() as edit:
            for n, count in changes.items():
                edit.set_charge(n, -1)
                edit.set_hydrogens(n, count)
        for n in changes:
            log.append(LogRecord(_RULE_COUNTER_ION, (n,),
                                 f'atom {n} lost an implicit proton to balance a permanent cation', REPAIRED))
    return True


def _undrawn_metal_duty(rows: list[dict]) -> None:
    """Mark every anion and every neutral acid on duty when a lone metal lacks its anion.  In place.

    TWO SPELLINGS OF ONE DRAWING ERROR, and the anion is absent from the drawing rather than from the
    compound either way: a metal drawn neutral states no charge at all, and a metal in a record whose drawn
    charges do not balance -- in either direction -- carries a charge the drawing does not account for.
    `CC(=O)O.[Na].CCBr`, `CC(=O)O.[Na+].CCBr` and `CC(=O)[O-].CC(=O)[O-].[Mg+].CCBr` all keep their acetate.

    ALL-OR-NOTHING, WITH NO BUDGET AND NO ORDERING: the missing charge is exactly the quantity the record
    does not state, so there is nothing to count equivalents against.  And `decompose_salts` reports rather
    than repairs, so it may not borrow the metal stage's determination of that charge -- the answer for
    a magnesium drawn `[Mg+]` must not depend on whether the caller standardized first.
    """
    unpaid = sum(row['charge'] for row in rows) != 0
    if not any(row['is_lone_metal'] and (unpaid or not row['charge']) for row in rows):
        return
    for row in rows:
        if row['is_partner']:
            row['on_duty'] = True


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
        if any(row['klass'] in SOLVENT_CLASSES and not row['charge'] for row in build):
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
    lone metals, ammonia and recognized solvents, every component becomes a parent.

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
    donors = _counter_ion_duty(drawing, build)
    _undrawn_metal_duty(build)

    ammonium = _ammonium_duty(build)
    roles = ['stabilizer' if row['eligible'] and not row['on_duty'] else 'parent' for row in build]
    # A counter-ion can supply the parent in a salt hydrate. A lone metal or ammonia alone cannot.
    guarded = not any(role == 'parent' and not row['is_lone_metal'] and not row['is_ammonia']
                      and row['klass'] not in SOLVATE_CLASSES for row, role in zip(build, roles))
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
                           _tags(build, roles, guarded, ammonium, donors is None),
                           sum(row.charge for row in components),
                           sum(row.residual_charge for row in components), drawing)


#: Table-qualified, as every rule id must be.  Two: charging a metal the drawing left neutral and moving a
#: proton onto it are different claims about the drawing, and a consumer filtering the log can decline one.
_RULE_METAL = 'salts:metal-charge'
_RULE_PROTON = 'salts:charge-transfer'

#: The `<= 3` cut of §12.2's step 1.  An s- or p-block metal takes its group number as its ionic charge;
#: above that the electron count implies no charge at all -- Ti 4, Fe 8, Zn 12, Ag 11 are counts and not
#: charges -- and 0 is the f block's unknown, which refuses for the same reason.
_DETERMINATE_VALENCE = 3

#: The s block, as `valence_electrons`: group 1 answers 1 and group 2 answers 2, while the d block answers
#: its full count (Fe 8, Ag 11, Zn 12) and aluminium 3, so these two values name no other metal.
_REDUCING_ELECTRONS = frozenset({1, 2})

#: Beryllium, the one s-block metal that does not reduce water or an alcohol, excluded by element.
_BERYLLIUM = 4


def _hydride(molecule: MoleculeContainer, n: int, log: MutableSequence) -> bool:
    """Does charging free metal `n` mean losing a hydrogen it was drawn with?  Logs the refusal if so.

    `standardize()` recomputes the implicit hydrogen count of every atom this stage writes, and the count
    an ionic metal derives is 0, so writing a charge here is what would delete the hydride.  `[NaH].CCO` is
    sodium hydride in ethanol AS DRAWN; sodium ethoxide and H2 is a reaction, which this pass does not run.
    The same guard `split_salts` applies before cutting a bond, for the same reason.
    """
    hydrogens = molecule.implicit_h_of(n)
    if hydrogens is None:
        count = 'an unknown number of'
    elif hydrogens:
        count = str(hydrogens)
    else:
        return False
    log.append(LogRecord(_RULE_METAL, (n,),
                         f'atom {n} is a free metal carrying {count} implicit hydrogen(s); charging it '
                         f'would drop them, so the whole record is left as drawn', REFUSED))
    return True


def _fix_metal_charges(molecule: MoleculeContainer, log: MutableSequence) -> set[int]:
    """Move the charges a salt was drawn without: `CC(=O)O.[Na]` is `CC(=O)[O-].[Na+]`.  Written ids.

    A `standardize()` stage and not a public pass, for the reasons `unite_organometallics()` gives plus
    one: run before that stage, this one would count a free halide as an anion equivalent that is about to
    stop being free.  `CC[Zn].[Cl-].CC(=O)O.[Na]` is the record that forces the order.

    THE STAGE WRITES CHARGES AND NOTHING ELSE -- no hydrogen count, no bond, no atom.  `standardize()`
    recomputes the implicit hydrogen count of every id returned here, through `calc_implicit`, which is the
    one derivation.  Every such id is a free metal or a site this stage has just charged, so none of them is
    the one atom class the ring decides: `calc_implicit` on an uncharged aromatic pnictogen answers
    `H_UNKNOWN`, while the `[n-]` a deprotonated tetrazole leaves has its class fixed by the charge and
    answers 0.

    ALL-OR-NOTHING PER RECORD, not per site, and both steps are planned entirely in reads: step 1 charges a
    metal on the strength of a balance step 2 may refuse.  `[Na]` alone is that case, and it comes back as
    `[Na]`.

    WATER AND AN ALCOHOL ARE SITES ONLY FOR AN S-BLOCK METAL.  `CCO.[Na]` is sodium ethoxide and
    `CCO.[Zn]` is left as drawn: the table's `metal_protic` rows join the rung ladder only when every free
    metal in the record is group 1 or group 2 and none is beryllium.  They sit on rung 6, below every acid,
    so a record holding both an acid and an alcohol spends its metal on the acid.
    """
    metals = [atom.n for atom in molecule.atoms() if atom.is_metal and not atom.degree]
    if not metals:
        return set()

    charges = {n: molecule.charge_of(n) for n in metals}
    planned: dict[int, int] = {}
    total = sum(charges.values())
    if not any(charges.values()):
        # step 1: no metal carries a charge, so the drawing states nothing to override
        for n in metals:
            if _hydride(molecule, n, log):
                return set()
            electrons = molecule.atom(n).valence_electrons
            if not 0 < electrons <= _DETERMINATE_VALENCE:
                if electrons == 0:
                    msg = (f'atom {n} is a free metal whose valence electron count is not known for this '
                           f'element; no ionic charge follows, so the whole record is left as drawn')
                else:
                    msg = (f'atom {n} is a free metal with {electrons} valence electrons, a count and not '
                           f'a charge; no ionic charge follows, so the whole record is left as drawn')
                log.append(LogRecord(_RULE_METAL, (n,), msg, REFUSED))
                return set()
            planned[n] = electrons
        total = sum(planned.values())

    # A: the anion equivalents already drawn, net of any cation that is not one of these free metals
    negative = positive = 0
    for atom in molecule.atoms():
        if atom.n in charges:
            continue
        if atom.charge < 0:
            negative -= atom.charge
        elif atom.charge > 0:
            positive += atom.charge
    anions = max(0, negative - positive)

    sites: list[tuple[int, int, int, str]] = []
    if total > anions:
        by_klass = salts_rows_by_klass()
        rows = by_klass['protic_acid']
        if all(molecule.atom(n).valence_electrons in _REDUCING_ELECTRONS and
               molecule.element_of(n) != _BERYLLIUM for n in metals):
            rows += by_klass['metal_protic']
        ranks = _positions(molecule)
        sites = sorted((rule.order, ranks[n], n, rule.id) for n, rule in _acidic_sites(molecule, rows).items())

    deficit = total - anions
    if deficit > 0 and len(sites) < deficit:
        log.append(LogRecord(_RULE_PROTON, tuple(metals),
                             f'the free metals carry {total:+d} against {anions} drawn anion '
                             f'equivalent(s) and {len(sites)} acidic site(s); the charge has nothing to '
                             f'sit on, so the whole record is left as drawn', REFUSED))
        return set()

    raises: dict[int, int] = {}
    if deficit < 0:
        # case 2: drawn anions outnumber the metals' charge, so every free metal below its group number
        # takes it -- one ionic charge per metal, the assumption step 1 makes -- and the resulting total
        # must equal the drawn anions exactly.  No drawn anions means nothing in the record states which
        # way a charge should move.
        if not anions:
            log.append(LogRecord(_RULE_METAL, tuple(metals),
                                 f'the free metals carry {total:+d} with no drawn anion equivalents; '
                                 f'the record states no direction for a charge move, so it is left '
                                 f'as drawn', REFUSED))
            return set()
        group_numbers: dict[int, int] = {}
        for n in metals:
            electrons = molecule.atom(n).valence_electrons
            if not 0 < electrons <= _DETERMINATE_VALENCE:
                if electrons == 0:
                    msg = (f'atom {n} is a free metal whose valence electron count is not known for this '
                           f'element; no ionic charge follows, so the whole record is left as drawn')
                else:
                    msg = (f'atom {n} is a free metal with {electrons} valence electrons, a count and not '
                           f'a charge; no single ionic charge follows, so the whole record is left as '
                           f'drawn')
                log.append(LogRecord(_RULE_METAL, (n,), msg, REFUSED))
                return set()
            group_numbers[n] = electrons
        held = {n: planned.get(n, charges[n]) for n in metals}
        raises = {n: group_numbers[n] for n in metals if held[n] < group_numbers[n]}
        for n in raises:
            if _hydride(molecule, n, log):
                return set()
        reached = sum(raises.get(n, held[n]) for n in metals)
        if reached != anions:
            log.append(LogRecord(_RULE_METAL, tuple(metals),
                                 f'the free metals at their group numbers carry {reached:+d} against '
                                 f'{anions} drawn anion equivalent(s), so no assignment of ionic charges '
                                 f'balances the record; it is left as drawn', REFUSED))
            return set()

    taken = sites[:deficit] if deficit > 0 else []
    if not planned and not raises and not taken:
        return set()

    with molecule.edit():
        for n, charge in planned.items():
            molecule.set_charge(n, charge)
        for n, charge in raises.items():
            molecule.set_charge(n, charge)
        for _, _, n, _ in taken:
            molecule.set_charge(n, -1)   # _acidic_sites only admits uncharged sites

    for n, charge in planned.items():
        log.append(LogRecord(_RULE_METAL, (n,), f'atom {n} is a free metal drawn neutral; charged '
                                                f'{charge:+d}, its group number', REPAIRED))
    for n, charge in raises.items():
        log.append(LogRecord(_RULE_METAL, (n,), f'atom {n} carries less charge than the drawn anions need; '
                                                f'raised to {charge:+d}, its group number', REPAIRED))
    for order, _, n, row_id in taken:
        log.append(LogRecord(_RULE_PROTON, (n,), f'atom {n} matches {row_id} at acidity rung {order} and '
                                                 f'is the site the metals take a proton from; charged -1',
                             REPAIRED))
    return set(planned) | set(raises) | {n for _, _, n, _ in taken}
