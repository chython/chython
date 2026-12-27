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
"""`audit_stereo`: what a drawing's stereo labels state, as findings an agent can act on.

A reader: the molecule is not changed and nothing is logged.  Codes and messages are `tables/stereo_audit.tsv`.
"""
from collections import namedtuple
from collections.abc import Sequence
from typing import NamedTuple
from ._tables import stereo_audit_codes
from ..core import (SU_ALLENE, SU_CIS_TRANS, SU_TETRA, STEREO_ABS, STEREO_AND, STEREO_OR, STEREO_UNSPECIFIED,
                    WEDGE_EITHER, identity_memo)


__all__ = ['Fix', 'Finding', 'RegistrationFinding', 'StereoAudit', 'audit_stereo']

_SEVERITY_ORDER = {'error': 0, 'warning': 1, 'info': 2}
# Configuration evidence can explain a missing sign. Other events (for example a competing
# group assignment on the same atom) are separate decisions. Each rule belongs to one set.
_READ_CONFIGURATION = frozenset((
    'smiles:stereo-unknown', 'smiles:chiral-class-unsupported', 'smiles:stereo-no-unit',
    'smiles:stereo-unit-incomplete', 'smiles:stereo-too-many-dirs', 'smiles:stereo-ambiguous-h',
    'smiles:stereo-unsupported-unit', 'smiles:stereo-allene-bad-bonds', 'smiles:stereo-allene-overfilled',
    'smiles:stereo-allene-conflict', 'smiles:stereo-one-sided', 'smiles:stereo-same-side', 'smiles:cx-wavy-bond',
    'smiles:stereo-unused-dirs', 'smiles:cx-wavy-bad-index', 'smiles:cx-wedge-bad-index', 'smiles:cx-wedge-not-applied',
    'smiles:cx-cis-trans-unknown', 'smiles:cx-wedge-contradictory', 'smiles:cip-undetermined', 'ctab:wedge-dropped',
    'ctab:configuration-out-of-range', 'v2000:bad-bond-stereo', 'v3000:bond-bad-cfg',
    'v3000:collection-member-unconfigured', 'wedge:either-bond', 'wedge:drawing-field-disagree', 'wedge:reanchored',
    'wedge:3d-wedge-overridden', 'wedge:no-coords-read', 'wedge:hash-between-centres', 'wedge:non-stereogenic',
    'wedge:on-double-bond', 'wedge:undrawn-directions', 'wedge:ambiguous-drawing', 'wedge:ambiguous-parity-frame',
    'wedge:degenerate-geometry', 'wedge:collinear', 'wedge:same-side-substituents', 'wedge:no-partner-terminal',
    'wedge:bad-letter', 'wedge:ambiguous-bare-letter', 'wedge:wrong-ref-count', 'wedge:wrong-bond',
    'wedge:wrong-substituent', 'wedge:allene-chain-ends', 'wedge:allene-terminals', 'wedge:allene-one-direction',
    'wedge:allene-both-terminals', 'wedge:allene-same-direction', 'wedge:atropisomer-pivots',
    'wedge:atropisomer-both-pivots', 'wedge:atropisomer-same-direction', 'wedge:atropisomer-unsupported-mark',
    'wedge:helix-contradictory', 'wedge:hapto-not-bonded', 'wedge:unsupported-kind', 'wedge:unsettled',
    'cml:atom-parity-bad-value', 'cml:atom-parity-wrong-ref-count', 'cml:atom-parity-unknown-atom',
    'cml:atom-parity-wrong-frame', 'cml:atom-parity-conflict',
    'cml:atom-parity-phantom-twice', 'cml:bond-stereo-empty', 'cml:bond-stereo-unknown-letter',
    'cml:bond-stereo-unknown-convention', 'cml:bond-stereo-convention-value-bad',
    'cml:bond-stereo-cis-or-trans-unknown', 'cml:bond-stereo-wrong-ref-count', 'cml:bond-stereo-unknown-atom',
    'mrv:bond-stereo-empty', 'mrv:bond-stereo-bad-letter', 'mrv:bond-stereo-bad-value', 'mrv:bond-stereo-bad-code',
    'mrv:bond-stereo-foreign-dict', 'mrv:bond-stereo-cis-trans-unknown',
))

# All read rows of the log rule index in docs/stereo.rst are available in ordinary audits.
_PASS_THROUGH = _READ_CONFIGURATION | frozenset((
    'smiles:stereo-field-malformed', 'smiles:stored-stereo-invalid', 'smiles:stereo-allene-recentred',
    'smiles:doubled-bond-direction', 'smiles:ring-bond-dir-conflict', 'smiles:cx-ctu-bad-index',
    'smiles:cx-ctu-not-applied', 'smiles:cx-relative-flag-redundant',
    'smiles:cx-relative-flag-unbacked',
    'smiles:stereo-group-malformed', 'smiles:stereo-group-empty', 'smiles:stereo-group-bad-index',
    'smiles:stereo-group-duplicate', 'smiles:stereo-group-renumbered', 'smiles:stereo-group-refused',
    'smiles:cip-field-malformed', 'smiles:cip-field-bad-descriptor', 'smiles:cip-bad-index', 'smiles:cip-duplicate',
    'smiles:cip-refused', 'smiles:brace-axis-not-a-unit', 'smiles:brace-bond-not-a-bond', 'smiles:brace-bad-index',
    'smiles:brace-axis-duplicate', 'smarts:unresolved-stereo-dropped',
    'ctab:stereo-out-of-range', 'ctab:stereo-group-dropped', 'mrv:stereo-group-malformed',
    'ctab:chiral-flag-ignored', 'ctab:dimensionality-mismatch', 'v2000:cis-or-trans-on-non-double',
    'v2000:stereo-care', 'v2000:chiral-flag-contradicts-collection', 'v3000:chiral-flag-contradicts-collection',
    'v3000:collection-unknown', 'v3000:collection-no-group', 'v3000:collection-wrong-object',
    'v3000:collection-atom-ref', 'v3000:collection-bond-ref', 'v3000:collection-group-renumbered',
    'v3000:collection-group-dropped', 'v3000:collection-namespaces-merged', 'v3000:collection-duplicate-member',
    'sgroup:stereo-label-promoted', 'sgroup:stereo-label-not-promoted', 'sgroup:stereo-label-conflict',
    'mmcif:chem-comp-stereo',
    'cdx:stereo-groups-exhausted', 'container:bond-group-bits-dropped',
))

# Registration also includes stereo statements lost on import, edit or validation.
_HISTORY_CONFIGURATION = frozenset((
    'enrich:no-unit-here', 'enrich:frame-mismatch', 'enrich:parity-cleared', 'stereo:sign-cleared',
    'stereo-groups:dead', 'stereo-groups:not-stereogenic', 'stereo-groups:cip-dropped', 'stereo-groups:wedge-dropped',
    'pach:stereo-unit-gone', 'rdkit:chiral-tag-unsupported', 'rdkit:stereo-refs-missing', 'rdkit:cis-trans-unknown',
    'rdkit:bond-stereo-unsupported', 'rdkit:stereo-not-placeable', 'cdk:tetrahedral-not-placeable',
    'cdk:cis-trans-not-placeable', 'cdk:allene-not-placeable', 'indigo:tetrahedral-unit-not-found',
    'indigo:tetrahedral-pyramid-invalid', 'openbabel:tetrahedral-not-placeable', 'openbabel:cis-trans-not-placeable',
))
_HISTORY = _HISTORY_CONFIGURATION | frozenset((
    'edit:stereo-group-not-an-axis', 'edit:stereo-group-anchor-taken', 'container:cip-dropped',
    'pach:bond-group-unit-gone', 'cip:undecided', 'cip:disagreed', 'cip:dropped', 'stereo:racemate-unsigned',
    'stereo:bridgehead-racemate', 'rdkit:stereo-group-unsupported', 'rdkit:stereo-group-renumbered',
    'rdkit:stereo-group-overflow', 'rdkit:stereo-group-duplicate', 'rdkit:stereo-group-unresolved',
    'cdk:stereo-element-no-equivalent', 'cdk:stereo-element-read-error', 'indigo:stereo-group-converted-as-abs',
    'indigo:cis-trans-not-importable', 'clean2d:cis-trans-inverted', 'isomers:amidine-ez',
    'enrich:symmetry-unresolved', 'enrich:parity-conflict', 'enrich:parity-overridden', 'enrich:group-not-taken',
    'stereo:identity-approximate', 'stereo:bridgehead-unrealisable',
))
_CONFIGURATION_RECORDS = _READ_CONFIGURATION | _HISTORY_CONFIGURATION
_RESOLVED_BY_SIGN = frozenset((
    'smiles:stereo-unknown', 'smiles:stereo-one-sided', 'smiles:cx-wavy-bond', 'smiles:cx-cis-trans-unknown',
    'v3000:collection-member-unconfigured', 'wedge:either-bond', 'rdkit:cis-trans-unknown', 'enrich:parity-cleared',
    'stereo:sign-cleared',
))
_MISSING = ('stereo-audit:unknown-unit', 'stereo-audit:dead-waits-for',
            'stereo-audit:dead-unconfigured', 'stereo-audit:cip-unconfigured')
_RECOVERED = ('stereo:racemate-unsigned', 'stereo:bridgehead-racemate')
_GROUP_CONFLICT = ('smiles:stereo-group-duplicate', 'v3000:collection-duplicate-member',
                   'rdkit:stereo-group-duplicate', 'enrich:group-not-taken')
_FLAG_CONFLICT = ('v2000:chiral-flag-contradicts-collection', 'v3000:chiral-flag-contradicts-collection')
_SIGN_CONFLICT = ('enrich:parity-conflict', 'enrich:parity-overridden', 'enrich:symmetry-unresolved')
_CIP_RECORDS = ('cip:undecided', 'cip:disagreed', 'cip:dropped', 'smiles:cip-duplicate', 'smiles:cip-refused',
                'smiles:cip-field-malformed', 'smiles:cip-field-bad-descriptor', 'smiles:cip-bad-index')
# Map core log severity strings to the audit severity vocabulary.
_LOG_SEVERITY = {'lost': 'warning', 'refused': 'error', 'repaired': 'info', 'info': 'info'}
# String name to core kind int, for the `args` of `set-group` and `merge-groups`.
_KIND = {'ABS': STEREO_ABS, 'AND': STEREO_AND, 'OR': STEREO_OR}
_KIND_NAME = {v: k for k, v in _KIND.items()}
_MAX_STEREO_GROUP = 63                  # STEREO_GROUP_MAX in core/_molecule_arena.pxi, six bits per kind
_DEAD = ('stereo-audit:dead-unconfigured', 'stereo-audit:dead-not-stereogenic', 'stereo-audit:dead-restating-group')
_LABEL = {STEREO_ABS: 'abs', STEREO_AND: '&', STEREO_OR: 'o'}
_UNREALISABLE = 'stereo:bridgehead-unrealisable'
_STRENGTH = {STEREO_AND: 0, STEREO_OR: 1, STEREO_ABS: 2}
_SET_LABEL = ('stereo-audit:bridgehead-redundant-label', 'stereo-audit:bridgehead-half-labelled',
              'stereo-audit:bridgehead-merged-groups')


class Fix(NamedTuple):
    """One actionable suggestion: what to change, on which atoms, and what it costs.

    `action` is one of `'drop-label'`, `'set-sign'`, `'merge-groups'`, `'set-group'`, `'clear-sign'`, `'clear-stereo'`.
    `atoms` keeps the owner pair for an axis; `_apply_fix` resolves it to the unit's anchor before
    calling `set_parity`.  `args` carries the action's parameters: `('AND', 1)` for `set-group`;
    `(1,)` or `(2,)` for `set-sign`; `()` otherwise.  `preserves_meaning` is True only when the
    canonical copies agree and both searches are exact. It says nothing about the drawer's intent.
    `result` is `str()` of the canonical fixed copy.
    """
    action: str
    atoms: tuple
    args: tuple
    preserves_meaning: bool
    result: str


class Finding(NamedTuple):
    """One labelling observation, with its severity, context and actionable fixes.

    `code` is the qualified rule id (`'stereo-audit:<code>'` or a pass-through rule id).
    `severity` is `'error'`, `'warning'` or `'info'`.  `atoms` are the atoms the observation is
    about.  `group` is `(kind, stored_id)` from `stereo_groups()`, or None.  `because` names the
    atoms or groups that motivate the observation.  `message` is the formatted template sentence.
    `fixes` is a sequence of `Fix` suggestions (`Fixes`), equal to the tuple of them.
    """
    code: str
    severity: str
    atoms: tuple
    group: tuple | None
    because: tuple
    message: str
    fixes: tuple


# Keep the original seven-item Finding tuple for callers that unpack it.
RegistrationFinding = namedtuple('RegistrationFinding', (*Finding._fields, 'question', 'evidence'))
RegistrationFinding.__doc__ = """A Finding with an optional question and the original LogRecords behind it."""


class Fixes(Sequence):
    """A finding's fixes, built on first read: each costs a fixed copy's `str()` and identity, and a finding
    that only reports its fixes need not pay for them until someone looks.  Fixes with an equal `result`
    keep the first.  Equal to, hashed and pickled as the plain tuple of `Fix`."""
    __slots__ = ('_pending', '_fixes')

    def __init__(self, fixes):
        self._pending, self._fixes = tuple(fixes), None

    def _built(self):
        if self._fixes is None:
            unique = {}
            with identity_memo():                   # a finding's fixes share most of their identities
                for fix in self._pending:
                    fix = fix() if callable(fix) else fix
                    unique.setdefault(fix.result, fix)
            self._fixes, self._pending = tuple(unique.values()), ()
        return self._fixes

    def __getitem__(self, i):
        return self._built()[i]

    def __len__(self):
        return len(self._built())

    def __eq__(self, other):
        return self._built() == (other._built() if isinstance(other, Fixes) else other)

    def __hash__(self):
        return hash(self._built())

    def __repr__(self):
        return repr(self._built())

    def __reduce__(self):
        return tuple, (self._built(),)


class StereoAudit(NamedTuple):
    """The full result of one `audit_stereo` call.

    `findings` is ordered by severity (error, warning, info) then by first atom then by code.
    `clean` is True when no finding is above `'info'` severity.
    """
    findings: tuple

    @property
    def clean(self):
        """No error or warning findings."""
        return all(f.severity == 'info' for f in self.findings)

    @property
    def questions(self):
        """Registration findings that need a chemist's answer, including unsigned units at info severity."""
        return tuple(f for f in self.findings if isinstance(f, RegistrationFinding) and f.question)

    def as_dict(self, *, include_fixes=True):
        """JSON-compatible fields. Pass include_fixes=False to omit previews and leave deferred fixes unbuilt."""
        findings = []
        for f in self.findings:
            row = f._asdict()
            if include_fixes:
                row['fixes'] = [fix._asdict() for fix in f.fixes]
            else:
                del row['fixes']
            if isinstance(f, RegistrationFinding):
                row['evidence'] = [record._asdict() for record in f.evidence]
            findings.append(row)
        return {'clean': self.clean, 'findings': findings}


def _first(atoms):
    """Sort key: the first atom number, or 0 for a molecule-level finding."""
    a = atoms[0] if atoms else 0
    return a[0] if isinstance(a, tuple) else a


def _units_text(xs):
    """Units as plain text: `2, 5`; an axis is its owner pair, `4-6`."""
    return ', '.join(f'{x[0]}-{x[1]}' if isinstance(x, tuple) else str(x) for x in xs)


def _group_text(group):
    """A `(kind, id)` key, or a tuple of them, as CXSMILES labels: `&1`, `o2`, `abs`."""
    if not group:
        return ''
    keys = group if isinstance(group[0], tuple) else (group,)
    return ', '.join(_LABEL[k] if k == STEREO_ABS else f'{_LABEL[k]}{g}' for k, g in keys)


def _finding(code, atoms, group=None, because=(), fixes=(), **details):
    """Build one Finding from the table row for `code`.  `fixes` holds `Fix`es or `_Context.later` thunks."""
    row = stereo_audit_codes()[code]
    message = row.template.format(atoms=_units_text(atoms), because=_units_text(because),
                                  group=_group_text(group), **details)
    return Finding(f'stereo-audit:{code}', row.severity, tuple(atoms), group,
                   tuple(because), message, Fixes(fixes))


def _anchors(units):
    """Axis owner pair to its anchor, for `set_parity`, which takes a single atom."""
    return {u['owners']: u['anchor'] for u in units if isinstance(u['owners'], tuple)}


def _apply_fix(molecule, action, atoms, args, anchors=None):
    """A copy of `molecule` with one fix applied through the edit session.

    An owner-pair element in `atoms` is resolved to its unit's anchor through `anchors` (`_anchors`,
    computed from `molecule` when None) before calling `set_parity`.  `set_stereo_group` accepts
    pairs natively, so no resolution is needed for label actions.
    """
    owners_to_anchor = _anchors(molecule.stereo_units()) if anchors is None else anchors
    m = molecule.copy()
    with m.edit() as e:
        if action == 'set-sign':
            owner = atoms[0]
            target = owners_to_anchor[owner] if isinstance(owner, tuple) else owner
            e.set_parity(target, args[0])
        elif action in ('clear-sign', 'clear-stereo'):
            for a in atoms:
                target = owners_to_anchor[a] if isinstance(a, tuple) else a
                e.set_parity(target, 0)
                if action == 'clear-stereo':
                    e.set_stereo_group(a, STEREO_UNSPECIFIED)
        elif action == 'drop-label':
            for a in atoms:
                # STEREO_UNSPECIFIED (0) clears the group membership entirely -- the spelling
                # `clean_stereo_groups` uses by zeroing the group byte at each slot.
                e.set_stereo_group(a, STEREO_UNSPECIFIED)
        elif action in ('set-group', 'merge-groups'):
            kind = _KIND[args[0]]
            gid = args[1] if len(args) > 1 else 0
            for a in atoms:
                e.set_stereo_group(a, kind, gid)
        else:
            raise ValueError(f'unknown stereo fix {action!r}')
    return m


def _exact(molecule):
    return not molecule.identity_approximate and not molecule.stereo_truncated


class _Context:
    """The input, its baseline copy, and the unit table, computed once per `audit_stereo` call.

    The audit compares MEANINGS: `==` and `str()` follow the stored labels, so two molecules are compared, and
    a fix's `result` written, after `canonicalize_stereo_groups()` on a copy (`canonical`).
    """
    __slots__ = ('molecule', 'baseline', 'canonical_baseline', 'baseline_str', 'units', 'anchors', '_canon',
                 'exact', 'stored', 'stored_of', 'component_of', 'by_anchor', 'unsigned')

    def __init__(self, molecule):
        # a snapshot, since fixes deferred by `later` run after the call returns and the caller may edit
        self.molecule = molecule.copy()
        # str() and == can write to a log (`stereo:bridgehead-unrealisable`); a copy writes to its own
        self.baseline = molecule.copy()
        self._canon = {}
        self.canonical_baseline = self.canonical(self.baseline)
        self.baseline_str = str(self.canonical_baseline)
        self.exact = _exact(self.molecule) and _exact(self.canonical_baseline)
        self.units = self.molecule.stereo_units()
        self.unsigned = {u['owners'] for u in self.units
                         if u['stereogenic'] and not u['parity'] and not u['coupled_implied']}
        self.anchors = _anchors(self.units)
        self.by_anchor = {u['anchor']: u for u in self.units}
        self.stored = self.molecule.stereo_groups()
        self.stored_of = {x: key for key, members in self.stored.items() for x in members}
        self.component_of = {a: c for c, atoms in enumerate(self.molecule.connected_components) for a in atoms}

    def component(self, x):
        return self.component_of[x if isinstance(x, int) else x[0]]

    def canonical(self, molecule):
        """`molecule` canonicalized, on a copy, memoised for the molecules this audit made."""
        key = id(molecule)
        hit = self._canon.get(key)
        if hit is None or hit[0] is not molecule:
            out = molecule.copy()
            out.canonicalize_stereo_groups()
            hit = self._canon[key] = (molecule, out)
        return hit[1]

    def same(self, a, b):
        """Do `a` and `b` state one meaning?"""
        return self.canonical(a) == self.canonical(b)

    def apply(self, action, atoms, args=(), molecule=None):
        """`_apply_fix` on `molecule`, the input by default, resolving axes through the unit table."""
        return _apply_fix(self.molecule if molecule is None else molecule, action, atoms, args, self.anchors)

    def fix(self, action, atoms, args=()):
        """One Fix: the canonical `str()` of the fixed copy, and whether its meaning is the baseline's --
        `==`, `hash` and `str()` of the two canonicalized."""
        # This edit already owns its copy. Reuse the exactness check's cached view for the rewrite.
        fixed = self.apply(action, atoms, args)
        exact = self.exact and _exact(fixed)
        fixed.canonicalize_stereo_groups()
        fixed_str = str(fixed)
        base = self.canonical_baseline
        same = (exact and _exact(fixed) and fixed == base and hash(fixed) == hash(base)
                and fixed_str == self.baseline_str)
        return Fix(action, tuple(atoms), tuple(args), same, fixed_str)

    def later(self, action, atoms, args=()):
        """`fix` deferred until the finding's fixes are read: for a finding that only reports them."""
        return lambda: self.fix(action, atoms, args)


def _dead(ctx, code, atoms, group):
    """A dead-* finding on `atoms` of `group`, or None when dropping the label moves the meaning.

    A label whose drop moves `==`, `hash` or `str()` is respelled onto another unit by the canonical
    form, not dead, and gets no dead-* finding.
    """
    fix = ctx.fix('drop-label', atoms)
    if fix.preserves_meaning:
        return _finding(code, atoms, group=group, fixes=(fix,))


def _joint_unknown(ctx, silent):
    """One `unknown-unit` per ring system whose unsigned units state a configuration only together.

    An exocyclic C=C and the ring centre it desymmetrises (4-methylcyclohexylideneacetic acid), or a spiro
    atom and the ring centres on either side (spiro[3.3]heptane-2,6-dicarboxylic acid): signing one member
    alone restates the molecule, signing all of them does not.  The finding names every member.
    """
    out = []
    system = _ring_systems(ctx.molecule)
    groups = {}
    for u in silent:
        here = {system[a] for a in _unit_atoms(u) if a in system}
        if len(here) == 1:
            groups.setdefault(here.pop(), []).append(u)
    for members in groups.values():
        if len(members) < 2:
            continue
        signed = ctx.molecule
        for u in members:
            signed = ctx.apply('set-sign', (u['owners'],), (1,), molecule=signed)
        if not ctx.same(signed, ctx.baseline):
            atoms = tuple(sorted((u['owners'] for u in members), key=_member_key))
            out.append(_finding('unknown-unit', atoms))
    return out


def _units(ctx, registration):
    """Per-unit findings: unknown signs and dead labels."""
    out = []
    molecule = ctx.molecule
    units_by_anchor = ctx.by_anchor
    units_by_owners = {u['owners']: u for u in ctx.units if isinstance(u['owners'], tuple)}

    # unsigned stereogenic units; a unit the labels already state, signing it keeps the meaning.
    # One choice per coupled set. In registration, prefer a labelled member so the proposed
    # sign supports its label even if its unlabelled partner has a lower id.
    stereogenic = [u for u in ctx.units if u['stereogenic']]
    unsigned = {u['anchor'] for u in stereogenic if u['owners'] in ctx.unsigned}
    silent = []                         # unsigned units one sign alone does not state: `_joint_unknown`
    for u in stereogenic:
        if u['anchor'] not in unsigned:
            continue
        partners = tuple(sorted(c for c in u['coupled'] if c in unsigned))
        if partners:
            representative = min((*partners, u['anchor']),
                                 key=lambda n: (_label_strength(ctx.stored_of.get(n)) if registration else 0, n))
            if representative != u['anchor']:
                continue
        atoms = (u['owners'],)
        fixes = tuple(ctx.fix('set-sign', atoms, (p,)) for p in (1, 2))
        if not all(x.preserves_meaning for x in fixes):
            out.append(_finding('unknown-unit', atoms, because=partners, fixes=fixes))
        else:
            silent.append(u)
    out.extend(_joint_unknown(ctx, silent))

    # dead group members
    for (kind, gid), members in molecule.dead_stereo_groups().items():
        for x in members:
            if kind != STEREO_ABS and molecule.stereo_is_live(x):
                continue                # a live member of a dead AND/OR group: `_groups` reports the group
            if isinstance(x, tuple):
                u = units_by_owners.get(x)
            else:
                u = units_by_anchor.get(x)
            parity = u['parity'] if u is not None else molecule.parity_of(x)
            code = 'dead-unconfigured' if parity == 0 else 'dead-not-stereogenic'
            f = _dead(ctx, code, (x,), (kind, gid))
            if f is not None:
                out.append(f)
    return out


def _member_key(x):
    """Sort key over members: an atom number, an axis after the centre on its first owner."""
    return (x, 0) if isinstance(x, int) else (x[0], 1, x[1])


def _restates(ctx, members):
    """Is `members` a configuration that is its own mirror image?  With every label read as ABS, inverting
    them together restates the molecule and inverting any one of them does not: a cis 1,3-cyclobutane,
    whatever else the molecule carries.  One member is never one -- its sign then states nothing alone."""
    if len(members) < 2:
        return False
    labelled = tuple(x for ms in ctx.molecule.stereo_groups().values() for x in ms)
    fixed = ctx.apply('set-group', labelled, ('ABS',))
    anchors = ctx.anchors

    def inverted(xs):
        out = fixed.copy()
        with out.edit() as e:
            for x in xs:
                target = anchors[x] if isinstance(x, tuple) else x
                e.set_parity(target, 3 - fixed.parity_of(target))
        return out

    return ctx.same(inverted(members), fixed) and all(not ctx.same(inverted((x,)), fixed) for x in members)


def _unlabelled(ctx, live, dead, registration, excluded):
    """Ordinary audits check one site beside a relative label. Registration asks once per component."""
    relative = {}
    for key, members in ctx.stored.items():
        if key[0] != STEREO_ABS:
            for x in members:
                if x not in dead:
                    relative.setdefault(ctx.component(x), set()).add(key)
    if not registration and not relative:
        return []

    choices = [('ABS',)]
    for kind in (STEREO_AND, STEREO_OR):
        for gid in range(1, _MAX_STEREO_GROUP + 1):
            if (kind, gid) not in ctx.stored:
                choices.append((_KIND_NAME[kind], gid))
                break

    pending = {}
    targets = {}
    # With no group phases or open sites, the stored view already answers which signs
    # state a configuration. Clearing each one would introduce a new symmetry search.
    complete = registration and ctx.exact and not ctx.stored and not ctx.unsigned
    for u in ctx.units:
        x = u['owners']
        if not u['parity'] or x in ctx.stored_of or x in excluded:
            continue
        c = ctx.component(x)
        if not registration and c not in relative:
            continue
        if complete or (registration and u['coupled']):
            # Clearing a single signed bridgehead can leave the entire configuration implied.
            # Ask about the signed sites and label the whole coupled set in each proposal.
            if any(y in ctx.stored_of for y in u['coupled']) or not ctx.molecule.stereo_is_live(x):
                continue
        elif ctx.same(ctx.apply('clear-sign', (x,)), ctx.baseline):
            continue
        key = c if registration else x
        pending.setdefault(key, []).append(x)
        targets.setdefault(key, set()).add(x)
        if registration:
            targets[key].update(u['coupled'])

    active = {x: kind for (kind, _), members in live.items() for x in members}
    out = []
    for key, sites in pending.items():
        atoms = tuple(sorted(sites, key=_member_key))
        affected = tuple(sorted(targets[key], key=_member_key))
        options = list(choices)
        if registration:
            for kind, gid in sorted(relative.get(key, ())):
                # A canonical id need not be the stored id. Never join an absorbed or remote group.
                if any(ctx.component(x) == key and active.get(x) == kind for x in ctx.stored[kind, gid]):
                    options.append((_KIND_NAME[kind], gid))
        fixes = (ctx.later('set-group', affected, args) for args in options)
        out.append(_finding('unlabelled-sign', atoms, fixes=fixes))
    return out


def _relative_groups(ctx, live):
    """Independent inversions within one connected component, in either relative namespace."""
    by_component = {}
    for (kind, _), members in live.items():
        if kind == STEREO_ABS:
            continue
        split = {}
        for x in members:
            split.setdefault(ctx.component(x), []).append(x)
        for c, part in split.items():
            by_component.setdefault((kind, c), []).append((part, len(members)))

    relevant = {}
    for u in ctx.units:
        if u['stereogenic'] or (u['parity'] and ctx.molecule.stereo_is_live(u['owners'])):
            relevant.setdefault(ctx.component(u['owners']), []).append(u)
    out = []
    seen = set()
    for (kind, c), parts in by_component.items():
        if len(parts) == 1:
            [(part, size)] = parts
            units = relevant.get(c, ())
            if kind == STEREO_AND and size == len(units) == 1:
                [u] = units
                if u['owners'] == part[0] and u['parity'] and u['stereogenic'] and u['kind'] != SU_CIS_TRANS:
                    out.append(_finding('and-single-member-racemate', tuple(part), group=ctx.stored_of.get(part[0])))
            continue

        # Only suggest a merge if each independent part maps to a different stored group.
        # Include every member, even those in other fragments. A partial merge would split
        # a correlation the chemist already drew.
        keys = tuple(sorted({ctx.stored_of[x] for part, _ in parts for x in part
                             if x in ctx.stored_of and ctx.stored_of[x][0] == kind}))
        if len(keys) < 2 or keys in seen:
            continue
        seen.add(keys)
        atoms = tuple(sorted((x for key in keys for x in ctx.stored[key]), key=_member_key))
        fixes = ()
        if len(keys) == len(parts) and all(len({ctx.stored_of.get(x) for x in part}) == 1 for part, _ in parts):
            fixes = (ctx.later('merge-groups', atoms, (_KIND_NAME[kind], keys[0][1])),)
        out.append(_finding('and-split' if kind == STEREO_AND else 'or-split', atoms, group=keys, fixes=fixes))
    return out


def _groups(ctx, registration, excluded):
    """Group findings use stored keys for every label and every proposed edit."""
    out = []
    molecule = ctx.molecule
    stored = ctx.stored
    component = ctx.component

    # a dead group whose members are each live: inverting it restates the molecule
    dead_groups = molecule.dead_stereo_groups()
    for key, members in dead_groups.items():
        if key[0] == STEREO_ABS:
            continue                    # ABS has no inversion; `_units` reports its dead members
        restating = tuple(x for x in members if molecule.stereo_is_live(x))
        if restating:
            f = _dead(ctx, 'dead-restating-group', restating, key)
            if f is not None:
                out.append(f)

    live = molecule.live_stereo_groups()
    out.extend(_relative_groups(ctx, live))

    # a stored AND or OR member read as ABS: another group fixes its phase, or with no other group in its
    # component the configuration is its own mirror image, which a group states as ABS does
    absolute = set(live.get((STEREO_ABS, 0), ()))
    for key, members in stored.items():
        if key[0] not in (STEREO_AND, STEREO_OR):
            continue
        absorbed = tuple(x for x in members if x in absolute)
        if not absorbed:
            continue
        fix = ctx.fix('set-group', absorbed, ('ABS',))
        if not fix.preserves_meaning:
            continue                    # a respelling of the same groups, not an absorbed phase
        here = {component(x) for x in absorbed}
        because = tuple(sorted((x for k, ms in stored.items() if k != key for x in ms if component(x) in here),
                               key=_member_key))
        if not because or _restates(ctx, absorbed):
            out.append(_finding('meso-absolute', absorbed, group=key, fixes=(fix,)))
        else:
            code = 'and-absorbed' if key[0] == STEREO_AND else 'or-absorbed'
            out.append(_finding(code, absorbed, group=key, because=because, fixes=(fix,)))

    dead = {x for ms in dead_groups.values() for x in ms}
    out.extend(_unlabelled(ctx, live, dead, registration, excluded))
    return out


def _ring_systems(molecule):
    """Atom number to ring system id: rings sharing an atom, fused or spiro, are one system."""
    parent = {}

    def root(a):
        while parent[a] != a:
            a = parent[a]
        return a

    for ring in molecule.sssr:
        for a in ring:
            parent.setdefault(a, a)
        r = root(ring[0])
        for a in ring[1:]:
            q = root(a)
            if q != r:
                parent[q] = r
    return {a: root(a) for a in parent}


def _unit_atoms(u):
    """The anchor and owners of a unit."""
    x = u['owners']
    return {u['anchor'], *x} if isinstance(x, tuple) else {u['anchor'], x}


def _waits_for(ctx, registration):
    """`dead-waits-for`: a sign that states nothing until an unsigned unit of its ring system is signed.

    Unit `u` is a candidate when clearing its sign leaves the copy `==` the baseline.  It waits for an
    unsigned stereogenic unit `c` of its ring system when signing `c` moves the meaning and clearing `u`
    in that signed copy moves it again.  A `c` the drawing already states, as the spiro centre of
    `|&1:1,&2:6|` on 2,6-dimethylspiro[3.3]heptane, is not waited for.
    """
    out = []
    system = _ring_systems(ctx.molecule)
    if not system:
        return out
    stored_of = ctx.stored_of

    def systems(u):
        return {system[a] for a in _unit_atoms(u) if a in system}

    unsigned = [(c['owners'], systems(c)) for c in ctx.units
                if c['stereogenic'] and not c['parity'] and not c['coupled_implied']]
    unsigned = [(y, s) for y, s in unsigned if s]
    signed_copy = {}
    sign_fixes = {}
    dependants = {}
    for u in ctx.units:
        if not u['parity'] or not unsigned:
            continue
        here = systems(u)
        targets = [y for y, s in unsigned if s & here]
        x = u['owners']
        if not targets or not ctx.same(ctx.apply('clear-sign', (x,)), ctx.baseline):
            continue
        because, fixes = [], []
        for y in targets:
            if y not in signed_copy:
                signed = ctx.apply('set-sign', (y,), (1,))
                signed_copy[y] = None if ctx.same(signed, ctx.baseline) else signed   # None: the drawing states `y`
            signed = signed_copy[y]
            if signed is None or ctx.same(ctx.apply('clear-sign', (x,), molecule=signed), signed):
                continue
            if y not in sign_fixes:
                sign_fixes[y] = tuple(ctx.later('set-sign', (y,), (p,)) for p in (1, 2))
            if registration:
                dependants.setdefault(y, []).append(x)
            else:
                because.append(y)
                fixes.extend(sign_fixes[y])
        if because:
            out.append(_finding('dead-waits-for', (x,), group=stored_of.get(x), because=because, fixes=fixes))
    for y, xs in dependants.items():
        keys = sorted({stored_of[x] for x in xs if x in stored_of})
        group = keys[0] if len(keys) == 1 else tuple(keys) or None
        atoms = tuple(sorted(xs, key=_member_key))
        out.append(_finding('dead-waits-for', atoms, group=group, because=(y,), fixes=sign_fixes[y]))
    return out


def _logs_unrealisable(molecule):
    """Does an uncached write of `molecule` log `stereo:bridgehead-unrealisable`?

    Asked of a copy with its log cleared: `copy()` carries the log, and the writer logs the record once per
    log, so a record inherited from the source would answer for the source.  `copy()` also carries the
    cached `str()` and identity, which therefore log nothing; the slot-order spec `'i'` is never cached and
    always reads the coupled sets.
    """
    probe = molecule.copy()
    del probe.log[:]
    format(probe, 'i')
    return any(r.rule == _UNREALISABLE for r in probe.log)


def _label_strength(key):
    """How strongly a stored `(kind, id)` states a coupled set: AND, OR, ABS, none -- the core's order."""
    return 3 if key is None else _STRENGTH[key[0]]


def _bridgeheads(ctx):
    """Coupled bridgehead findings: unrealisable signs, implied members, and labels that disagree or are missing.

    A coupled set is one element and takes its sign and group from its free member: the signed member with
    the strongest stored label -- AND, then OR, then ABS, then none -- the first in unit order among equals.
    The set is labelled on every member: a member with no label beside a labelled set is
    `bridgehead-half-labelled`, another group of the same kind is `bridgehead-merged-groups`, which the
    set joins into one, and a weaker label is `bridgehead-redundant-label`.  A set is unrealisable when the core logs
    `stereo:bridgehead-unrealisable` on the baseline copy and on a copy with every other set's signs
    cleared.  A one-member `set-sign` fix is kept when that copy, so flipped, logs nothing; a set no single
    flip realises gets `clear-sign` over the set.  Every fix's `result` is the whole molecule fixed.
    """
    out = []
    units = ctx.by_anchor
    order = {u['anchor']: i for i, u in enumerate(ctx.units)}
    stored_of = ctx.stored_of
    sets, seen = [], set()
    for u in ctx.units:
        a = u['anchor']
        if not u['coupled'] or a in seen:
            continue
        members = tuple(sorted((a, *u['coupled'])))
        seen.update(members)
        signed = sorted((x for x in members if units[x]['parity']), key=order.__getitem__)
        if signed:
            sets.append((members, signed))

    conflict = _logs_unrealisable(ctx.baseline)
    for members, signed in sets:
        if conflict and len(signed) > 1:
            others = [x for _, s in sets if s is not signed for x in s]
            alone = ctx.apply('clear-sign', others) if others else None     # this set judged alone
            if alone is None or _logs_unrealisable(alone):
                atoms = tuple(sorted(signed))
                fixes = []
                for x in atoms:
                    args = (3 - units[x]['parity'],)
                    if not _logs_unrealisable(ctx.apply('set-sign', (x,), args, molecule=alone)):
                        fixes.append(ctx.fix('set-sign', (x,), args))
                if not fixes:
                    fixes.append(ctx.fix('clear-sign', atoms))
                out.append(_finding('bridgehead-unrealisable', atoms, fixes=fixes))
                continue
        source = min(signed, key=lambda x: (_label_strength(stored_of.get(x)), order[x]))
        for x in members:
            if units[x]['coupled_implied']:
                out.append(_finding('bridgehead-implied', (x,), because=(source,)))
        key = stored_of.get(source)
        for x in members:
            if x == source or (x not in stored_of and key is None):
                continue
            other = stored_of.get(x)
            args = None
            if key is not None:
                args = (_KIND_NAME[key[0]],) if key[0] == STEREO_ABS else (_KIND_NAME[key[0]], key[1])
            if other == key:
                continue
            if other is None:
                code, fixes = 'bridgehead-half-labelled', (ctx.fix('set-group', (x,), args),)
            elif key is not None and key[0] != STEREO_ABS and other[0] == key[0]:
                rest = tuple(sorted(ctx.stored[other], key=_member_key))
                code, fixes = 'bridgehead-merged-groups', (ctx.fix('merge-groups', rest, (_KIND_NAME[key[0]], key[1])),)
            else:
                code = 'bridgehead-redundant-label'
                fixes = (ctx.fix('set-group', (x,), args),) if key is not None else ()
                fixes += (ctx.fix('drop-label', (x,)),)
            fixes = tuple(f for f in fixes if f.preserves_meaning)
            if fixes:
                out.append(_finding(code, (x,), group=other, because=(source,), fixes=fixes))
    return out


_STRAINED_FUSIONS = {(3, 6), (4, 5)}     # trans is made but strained; smaller ones cannot be built (core)


def _frame_parity(refs, frame):
    """Parity of the permutation taking `(exo, *frame)` onto `refs`; None when a frame atom is not a ref."""
    perm = []
    for f in frame:
        if f not in refs:
            return None
        perm.append(refs.index(f))
    perm.insert(0, ({0, 1, 2, 3} - set(perm)).pop())
    return sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4)) & 1


def _fused_strained(ctx):
    """`fused-strained` on each trans-fused 3/6 or 4/5 pair: two signed fusion atoms sharing a bond.

    The frame is the core's for a coupled pair: (exo, then the three bridges ordered by their atom at `a`), the
    shared bond being the zero bridge, and out,out -- cis -- where the parity xor matches OUT_OUT_XOR (1).
    """
    molecule, out = ctx.molecule, []
    tetra = {u['anchor']: u for u in ctx.units if u['kind'] == 0 and u['parity'] and isinstance(u['owners'], int)}
    rings = [tuple(r) for r in molecule.sssr]
    for a in tetra:
        for b in molecule.neighbors_of(a):
            if b <= a or b not in tetra:
                continue
            through = sorted((r for r in rings if a in r and b in r
                              and abs(r.index(a) - r.index(b)) in (1, len(r) - 1)), key=len)
            if len(through) < 2 or (len(through[0]), len(through[1])) not in _STRAINED_FUSIONS:
                continue
            ua, ub = tetra[a], tetra[b]
            if sum(x is not None for x in ua['refs']) < 3 or sum(x is not None for x in ub['refs']) < 3:
                continue
            bridges = [(b, a)]
            for r in through[:2]:
                i, j = r.index(a), r.index(b)
                step = 1 if (i - j) % len(r) == 1 else -1           # walk from `a` away from `b`
                bridges.append((r[(i + step) % len(r)], r[(j - step) % len(r)]))
            bridges.sort()
            pa = _frame_parity(ua['refs'], [f for f, _ in bridges])
            pb = _frame_parity(ub['refs'], [g for _, g in bridges])
            if pa is None or pb is None:
                continue
            if ((ua['parity'] - 1) ^ (ub['parity'] - 1)) != 1 ^ pa ^ pb:          # not out,out: trans
                out.append(_finding('fused-strained', (a, b),
                                    fixes=(ctx.later('set-sign', (b,), (3 - ub['parity'],)),
                                           ctx.later('set-sign', (a,), (3 - ua['parity'],)))))
    return out


def _rejected(ctx, covered):
    """A stored sign may survive parsing on an inert site, even one with no perceived unit."""
    if not any(ctx.molecule.parity_of(n) for n in ctx.molecule.atom_numbers):
        return []
    out = []
    rejected = ctx.molecule.copy().validate_stereo()
    for n in rejected:
        # A realisable symmetric cage can carry redundant but correct fusion signs.
        # Coupled sets are checked together in _bridgeheads.
        if n in ctx.by_anchor and ctx.by_anchor[n]['coupled']:
            continue
        x = ctx.by_anchor[n]['owners'] if n in ctx.by_anchor else n
        if x not in covered:
            out.append(_finding('sign-not-stereogenic', (x,), fixes=(ctx.later('clear-sign', (x,)),)))
    return out


def _descriptors(ctx):
    """Compare input claims on a private copy. An unchanged nibble is no proof of assignment."""
    molecule = ctx.molecule
    atoms, bonds = molecule.atom_cips(), molecule.bond_cips()
    if not atoms and not bonds:
        return []
    assigned = {}
    if atoms:
        probe = molecule.copy()
        probe.assign_cip()
        assigned = probe.atom_cips()
    out = []
    for element, stated in (*atoms.items(), *bonds.items()):
        anchor = molecule.stereo_group_anchor_of(element)
        u = ctx.by_anchor.get(anchor)
        x = u['owners'] if u else element
        if u is None or not (u['parity'] or u['coupled_implied']):
            out.append(_finding('cip-unconfigured', (x,), stated=stated))
        elif (u['kind'] != SU_TETRA or element != anchor or element not in assigned
              or not u['stereogenic'] or not u['parity'] or assigned[element] not in ('R', 'S', 'r', 's')):
            out.append(_finding('cip-unverified', (x,), stated=stated))
        elif stated != assigned[element]:
            out.append(_finding('cip-disagreement', (x,), stated=stated, computed=assigned[element]))
    return out


def _limits(molecule):
    """Molecule-level limit findings: identity-approximate and truncated."""
    out = []
    if molecule.identity_approximate:
        out.append(_finding('identity-approximate', ()))
    if molecule.stereo_truncated:
        out.append(_finding('truncated', ()))
    return out


def _pass_through(molecule):
    """Read-time stereo log records, those `_PASS_THROUGH` names, forwarded as findings without fixes."""
    out = []
    for record in molecule.log:
        if record.rule in _PASS_THROUGH:
            out.append(_source_finding(record, record.atoms))
    return out


def _configuration_sites(finding):
    """Sites decided by an answer, including partners fixed by the same sign."""
    if finding.code == 'stereo-audit:dead-waits-for':
        return finding.because
    if finding.code in _MISSING:
        return finding.atoms + finding.because
    return finding.atoms


def _combine_configurations(ctx, findings):
    """Attach memberships and CIP claims to the missing configuration they qualify."""
    out, notes = [], {}
    for f in findings:
        if f.code in ('stereo-audit:dead-unconfigured', 'stereo-audit:cip-unconfigured'):
            notes.setdefault(f.atoms[0], []).append(f)
        else:
            if f.code == 'stereo-audit:dead-not-stereogenic':
                # Dropping just the label would leave the rejected sign for the next audit.
                f = f._replace(fixes=Fixes((ctx.later('clear-stereo', f.atoms),)))
            out.append(f)
    for i, f in enumerate(out):
        if f.code in _MISSING:
            more = [note for site in _configuration_sites(f) for note in notes.pop(site, ())]
            if more:
                out[i] = _with_claims(ctx, f, more)
    # Unsupported sites may carry claims even though no configuration can be proposed.
    for first, *more in notes.values():
        out.append(_with_claims(ctx, first, more) if more else first)
    return out


def _with_claims(ctx, f, more):
    """A shared decision has a single proposal to withdraw all affected memberships."""
    claims = [f, *more]
    labels = [x for x in claims if x.code == 'stereo-audit:dead-unconfigured']
    groups = tuple(sorted({x.group for x in labels}))
    group = groups[0] if len(groups) == 1 else groups or f.group
    fixes = f.fixes
    if labels:
        targets = tuple(sorted((x.atoms[0] for x in labels), key=_member_key))
        signs = (x for x in f.fixes if x.action == 'set-sign')
        fixes = Fixes((*signs, ctx.later('drop-label', targets)))
    code = f.code
    if code == 'stereo-audit:unknown-unit' and len(f.atoms) == 1:
        # The narrower rule already says that the sign is missing.
        claims = more
        code = (labels or more)[0].code
    message = '. '.join(x.message for x in claims)
    severity = min((x.severity for x in claims), key=_SEVERITY_ORDER.get)
    return f._replace(code=code, group=group, message=message, severity=severity, fixes=fixes)


def _at_anchor(ctx, n):
    """Use the same site for an axis named by its anchor or by its two owners."""
    if n in ctx.by_anchor:
        return ctx.by_anchor[n]['owners']
    if n in ctx.component_of:
        anchor = ctx.molecule.stereo_group_anchor_of(n)
        if anchor in ctx.by_anchor:
            return ctx.by_anchor[anchor]['owners']
    return n


def _record_sites(ctx, record):
    """A log can name an axis, several anchors, or one anchor followed by drawing references."""
    atoms = record.atoms
    if not atoms:
        return ()
    if record.rule == 'smiles:stereo-unused-dirs':
        # The reader lists all unused bond endpoints together. Associate them with an
        # allene only if one frame accounts for every endpoint, including a terminal.
        ends = set(atoms)
        axes = [u['owners'] for u in ctx.units if u['kind'] == SU_ALLENE and ends.intersection(u['owners'])
                and ends.issubset((*u['owners'], *u['refs']))]
        return tuple(axes) if len(axes) == 1 else ()
    if record.rule in (*_SIGN_CONFLICT, 'enrich:parity-cleared', 'clean2d:cis-trans-inverted',
                       'sgroup:stereo-label-not-promoted', 'enrich:group-not-taken'):
        return tuple(dict.fromkeys(_at_anchor(ctx, n) for n in atoms))
    if len(atoms) == 2:
        pair = tuple(sorted(atoms))
        if pair in ctx.anchors:
            return (pair,)
        if pair[0] != pair[1] and all(n in ctx.component_of for n in pair):
            anchor = ctx.molecule.stereo_group_anchor_of(pair)
            if anchor in ctx.by_anchor:
                return (ctx.by_anchor[anchor]['owners'],)
        if record.rule in _CIP_RECORDS:
            return (pair,)  # a bond descriptor, even if no unit survived
    if record.rule in (*_RECOVERED, _UNREALISABLE):
        return atoms
    if record.rule in ('edit:stereo-group-not-an-axis', 'pach:bond-group-unit-gone'):
        return (min(atoms),)
    return (_at_anchor(ctx, atoms[0]),)


def _group_field(rule):
    return 'stereo-group' in rule or rule.startswith('v3000:collection-') or rule == 'ctab:stereo-out-of-range'


def _source_decision(record, sites):
    """Identify a source check by its subject and stable sites, independent of message wording.

    Bad indices may name no atom at all. Check the source once for those fields of each kind
    without guessing which site the author meant. Keep every distinct record as evidence.
    """
    rule, atoms = record.rule, record.atoms
    if rule in _CIP_RECORDS:
        return 'cip', sites
    if rule in ('sgroup:stereo-label-conflict', 'sgroup:stereo-label-not-promoted'):
        return 'data-label', atoms
    if rule in ('wedge:either-bond', 'wedge:drawing-field-disagree'):
        return 'drawing', sites
    if rule in _CONFIGURATION_RECORDS:
        return 'configuration', sites or atoms
    if rule in _SIGN_CONFLICT:
        return 'source-conflict', sites
    if rule in _GROUP_CONFLICT:
        return 'group', sites
    if rule == 'clean2d:cis-trans-inverted':
        return rule, sites
    if rule in _FLAG_CONFLICT:
        return 'chiral-flag', atoms
    if _LOG_SEVERITY[record.severity] != 'info':
        if _group_field(rule):
            return 'group-field', atoms
        if not atoms and rule != 'smiles:cx-relative-flag-unbacked':
            return 'configuration', ()
    return rule, atoms


def _question(ctx, f, evidence):
    """Format the decision independently of the diagnostic text and its severity."""
    sites = _units_text(f.atoms)
    if any(r.rule in _RECOVERED for r in evidence):
        return f'Was a mixture of both configurations intended at {sites}?'
    if not f.code.startswith('stereo-audit:'):
        where = f' at {sites}' if sites else ''
        if f.code in _GROUP_CONFLICT:
            return f'Which enhanced stereo group should apply{where}?'
        if f.code == 'smiles:cx-relative-flag-unbacked':
            return 'Which sites, if any, should carry the relative stereo label?'
        if f.code in _FLAG_CONFLICT:
            if any(kind != STEREO_ABS for kind, _ in ctx.stored):
                return 'Should the chiral flag be cleared, or should the AND or OR groups be corrected?'
            return None
        if any(r.rule == 'sgroup:stereo-label-conflict' for r in evidence):
            return f'Which of the conflicting stereo labels is correct{where}?'
        if f.code == 'sgroup:stereo-label-not-promoted':
            return f'How should the data label be reconciled with the drawn stereochemistry{where}?'
        if f.code in _SIGN_CONFLICT:
            return f'The sources disagree{where}. Which configuration is correct?'
        if f.code in _CIP_RECORDS:
            if not sites:
                return 'Which CIP descriptors and sites can be confirmed from the source?'
            return f'Which CIP descriptor, if any, can be confirmed{where}?'
        if f.code == 'clean2d:cis-trans-inverted':
            return f'Should the drawing or the recorded double bond configuration{where} be corrected?'
        if any(r.rule == 'stereo:sign-cleared' for r in evidence):
            return f'Was the structure drawn correctly{where} before validation cleared the sign?'
        if f.code == 'wedge:either-bond' and any(r.rule == 'wedge:drawing-field-disagree' for r in evidence):
            return f'The drawing marks the configuration unknown{where}. Is the stated configuration correct?'
        if f.code == 'wedge:drawing-field-disagree':
            return f'Which configuration should be recorded{where} given the conflicting drawing and stereo field?'
        if f.code == 'wedge:either-bond' and f.atoms and f.atoms[0] in ctx.stored_of:
            return f'Should the drawing still mark the configuration unknown{where}?'
        if f.severity == 'info':
            return None
        if _group_field(f.code):
            return f'Which enhanced stereo groups and members does the source specify{where}?'
        return f'What stereochemistry does the source specify{where}?'
    template = stereo_audit_codes()[f.code.split(':')[1]].question
    if template == '-':
        return None
    if f.code == 'stereo-audit:unknown-unit' and len(f.atoms) > 1:
        template = 'Which relative configuration, if any, is known for sites {atoms} together?'
    if f.code in _MISSING and f.code != 'stereo-audit:dead-waits-for' and f.because:
        sites = _units_text(sorted(_configuration_sites(f), key=_member_key))
        if f.code == 'stereo-audit:unknown-unit':
            template = 'Which configuration is known for the coupled bridgeheads at {atoms}, if any?'
    if f.code == 'stereo-audit:dead-unconfigured':
        keys = f.group if isinstance(f.group[0], tuple) else (f.group,)
        targets = set(_configuration_sites(f))
        if not targets & ctx.unsigned:
            template = 'Is the structure correct at {atoms}, or should the unsupported label {group} be removed?'
        elif all(key[0] == STEREO_AND and targets.issuperset(ctx.stored[key]) for key in keys):
            if len(targets) > 1:
                template = 'Is one mixture intended for the coupled bridgeheads at {atoms} labelled {group}?'
            else:
                template = ('Does {group} at {atoms} mean a mixture of both configurations, '
                            'or should the drawing or group be corrected?')
        elif len(keys) > 1:
            template = 'Which configuration and group should the coupled bridgeheads at {atoms} share?'
    return template.format(atoms=sites, because=_units_text(f.because), group=_group_text(f.group))


def _source_finding(record, atoms):
    return Finding(record.rule, _LOG_SEVERITY[record.severity], atoms, None, (), record.message, ())


def _recoveries(ctx, decisions, records, configurations, racemates):
    """Only a validation repair needs confirmation. A chemist's signed AND group is already explicit."""
    recovered = {}
    for record, sites in records:
        if record.rule not in _RECOVERED or not sites:
            continue
        x = sites[0]
        group = ctx.stored_of.get(x)
        if (not group or group[0] != STEREO_AND or set(ctx.stored[group]) != set(sites)
                or x in recovered or any(s in configurations for s in sites)):
            continue
        i = racemates.get(x)
        if i is None:
            i = len(decisions)
            decisions.append(_source_finding(record, sites)._replace(group=group))
        recovered.update(dict.fromkeys(sites, i))
    return recovered


def _registration(ctx, findings):
    """Attach source evidence to its decision. Preserve unrelated records even at one site."""
    decisions = _combine_configurations(ctx, findings)
    configurations, labels, descriptors, racemates = {}, {}, {}, {}
    approximate = None
    for i, f in enumerate(decisions):
        if f.code == 'stereo-audit:unlabelled-sign':
            labels.update(dict.fromkeys(f.atoms, i))
        elif f.code.startswith('stereo-audit:cip-'):
            descriptors.update(dict.fromkeys(f.atoms, i))
        elif f.code == 'stereo-audit:and-single-member-racemate':
            racemates.update(dict.fromkeys(f.atoms, i))
        elif f.code == 'stereo-audit:identity-approximate':
            approximate = i
        if f.code in (*_MISSING, 'stereo-audit:sign-not-stereogenic', 'stereo-audit:dead-not-stereogenic',
                      'stereo-audit:bridgehead-unrealisable'):
            configurations.update(dict.fromkeys(_configuration_sites(f), i))

    relevant = (r for r in ctx.molecule.log if r.rule in _PASS_THROUGH or r.rule in _HISTORY)
    records = [(r, _record_sites(ctx, r)) for r in dict.fromkeys(relevant)]
    # Validation can supply a sign for a mixture. An earlier wavy bond then belongs to
    # the confirmation of that repair, even if the source record precedes it in the log.
    recovered = _recoveries(ctx, decisions, records, configurations, racemates)

    evidence, standalone = {}, {}
    signed = {u['owners'] for u in ctx.units if u['parity'] or u['coupled_implied']}
    wavy = {frozenset((n, m)) for n, m, code in ctx.molecule.wedges() if code == WEDGE_EITHER}
    for record, sites in records:
        rule = record.rule
        x = sites[0] if sites else None
        slots = set()
        if rule in ('smiles:cx-relative-flag-unbacked', 'ctab:chiral-flag-ignored'):
            slots.update(labels.values())
            if not signed:
                slots.update(i for i in configurations.values() if decisions[i].code in _MISSING)
            if not slots and signed and ctx.stored:
                continue
        elif rule in _RECOVERED:
            if x not in recovered:
                continue
            slots.add(recovered[x])
        elif rule == _UNREALISABLE:
            # A previous write may have logged a pair that has since been corrected.
            slots.update(configurations[s] for s in sites if s in configurations)
            slots.update(recovered[s] for s in sites if s in recovered)
            if not slots:
                continue
        elif rule == 'stereo:identity-approximate':
            if approximate is None:
                continue
            slots.add(approximate)
        elif rule in _CONFIGURATION_RECORDS:
            slots.update(configurations[s] for s in sites if s in configurations)
            slots.update(recovered[s] for s in sites if s in recovered)
            if not slots and rule == 'stereo:sign-cleared' and x in ctx.by_anchor and ctx.by_anchor[x]['coupled']:
                continue  # a redundant cage fusion
            # An actual either mark still contradicts the new sign. A historical source mark
            # without a surviving drawing needs no further answer once the sign has a group.
            still_wavy = rule == 'wedge:either-bond' and frozenset(record.atoms[-2:]) in wavy
            if not slots and sites and signed.issuperset(sites) and rule in _RESOLVED_BY_SIGN and not still_wavy:
                slots.update(labels[s] for s in sites if s in labels)
                if not slots:
                    continue
        elif rule in ('indigo:stereo-group-converted-as-abs', 'smiles:stereo-group-refused',
                      'ctab:stereo-group-dropped', 'mrv:stereo-group-malformed', 'sgroup:stereo-label-not-promoted',
                      'edit:stereo-group-not-an-axis', 'pach:bond-group-unit-gone', 'enrich:group-not-taken'):
            slots.update(labels[s] for s in sites if s in labels)
            slots.update(configurations[s] for s in sites if s in configurations)
        elif rule in _CIP_RECORDS:
            if x in descriptors:
                slots.add(descriptors[x])
            elif x in configurations:
                slots.add(configurations[x])

        if not slots:
            key = _source_decision(record, sites)
            if key not in standalone:
                standalone[key] = len(decisions)
                decisions.append(_source_finding(record, key[1]))
            if rule == 'stereo:sign-cleared':
                configurations.update(dict.fromkeys(sites, standalone[key]))
            slots.add(standalone[key])
        severity = _LOG_SEVERITY[record.severity]
        for i in slots:
            if _SEVERITY_ORDER[severity] < _SEVERITY_ORDER[decisions[i].severity]:
                decisions[i] = decisions[i]._replace(severity=severity)
            evidence.setdefault(i, []).append(record)

    out = []
    for i, f in enumerate(decisions):
        records = tuple(evidence.get(i, ()))
        out.append(RegistrationFinding(*f, _question(ctx, f, records), records))
    return out


def audit_stereo(molecule, *, registration=False):
    """One report of what `molecule`'s stereo labels state; see `docs/stereo.rst`, Auditing labels.

    A reader: the molecule is not changed and `molecule.log` is not written.  `str()` and `==` are
    computed on a copy taken here, so even a bridgehead molecule that logs on `str()` stays clean.
    Every finding carries the code it describes and a tuple of `Fix` suggestions.  `StereoAudit.clean`
    is True when no finding is above `'info'` severity.

    With `registration=True`, ask once per component about unlabelled drawn configurations.
    Group dependent signs by the missing decision, attach contributing log records as evidence,
    and include existing groups as alternatives. `report.questions` selects the findings to ask.

    Every fix and comparison is a copy of one constitution, so the whole audit runs in one
    `identity_memo()` scope: each phase combination's identity is computed once across all of them.
    """
    with identity_memo():
        return _audit(molecule, registration)


def _audit(molecule, registration=False):
    ctx = _Context(molecule)
    bridgeheads = _bridgeheads(ctx)
    # `bridgehead-unrealisable` alone names the members of an impossible pair
    impossible = {x for f in bridgeheads if f.code == 'stereo-audit:bridgehead-unrealisable' for x in f.atoms}
    # `bridgehead-redundant-label` names the label of its whole set
    relabelled = {x for f in bridgeheads if f.code in _SET_LABEL for x in (*f.atoms, *f.because)}
    waits = [f for f in _waits_for(ctx, registration) if not impossible.intersection(f.atoms)]
    waiting = {x for f in waits for x in f.atoms}
    awaited = {(c,) for f in waits for c in f.because}
    out = waits + bridgeheads + _fused_strained(ctx)
    excluded = impossible | waiting | relabelled
    for f in _units(ctx, registration) + _groups(ctx, registration, excluded):
        if impossible.intersection(f.atoms):
            continue
        if f.code in _DEAD and waiting.issuperset(f.atoms):
            continue                    # replaced by `dead-waits-for`
        if f.code == 'stereo-audit:unknown-unit' and f.atoms in awaited:
            continue                    # `dead-waits-for` names it and carries its set-sign fixes
        out.append(f)
    covered = {x for f in out if f.code == 'stereo-audit:dead-not-stereogenic' for x in f.atoms}
    out.extend(_rejected(ctx, covered | impossible | waiting))
    out.extend(f for f in _descriptors(ctx) if not impossible.intersection(f.atoms))
    out.extend(_limits(ctx.molecule))
    if registration:
        out = _registration(ctx, out)
    else:
        out.extend(_pass_through(ctx.molecule))
    out.sort(key=lambda f: (_SEVERITY_ORDER[f.severity], _first(f.atoms), f.code))
    return StereoAudit(tuple(out))
