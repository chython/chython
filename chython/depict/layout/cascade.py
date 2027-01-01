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
"""The cascade layout: templated ring systems on a honeycomb tree, then a deterministic fit, then the pose.

| stage | rule |
| --- | --- |
| start | `primitive.Initial`: the tree, each ring system's `system_drawing`, substituent exits, boundary bonds at `L` |
| fit | while a defect, a broken stated cis/trans or an atom inside a ring is left, up to `FIT` moves: of the flips, \
anchored rotations and stretches of tree bonds whose subtree holds some atoms of the trouble but not all, none \
putting an atom inside a ring, a substituent `in_ring_angle` of its atom, two bonds of an acyclic atom or, but in \
the fit allowing atoms off even, two substituents of a ring atom within `PINCH`, the move repairing most cis/trans \
units, then a stretch along a linear atom of no metal, then removing most defects, then bending fewest substituents \
within `EXIT` of their atom's ring bonds, then squeezing fewest pairs of a ring atom's two substituents (see \
`_squeezed`), a bend or squeeze kept only for a defect it clears, then leaving fewest atoms off even (see `_off`), \
then taking most atoms out of rings, then not stretching a bond to a terminal atom; ties to the kind in `KIND` \
order, then the smaller move, then a stretch of a bond between two sp3 atoms, then the step order; no move breaks a \
stated cis/trans or a linear atom, and no stretch leaves a bond past `STRETCHED` |
| unstick | a defect, an atom off even or a long bond left: a flip, bend or stretch taken at a bond joining two \
massive fragments, or a cheap one near the trouble, when the repair after it leaves a better scene (see `_unstick`) |
| settle | a ring substituent inside a ring, bent onto it or off its bisector put on the bisector, the rest repaired \
round it (see `_settle`) |
| spacing | separate crowded ring labels with a flip, stretch or small turn, and stretch between crowded crosses |
| unload | nothing wrong left: flips opening the most locally overloaded corners (see `_unload`) |
| nudge | a defect left: an atom of it moved by one of `NUDGES` when that removes a defect |
| macrocycles | retry unresolved overlaps or stereo with the controller's ring variants, accepting a clean drawing |
| pose | `level`, `horizontal`, `lean` of the ortho-fused systems, `straight` when acyclic, `upright`; a component \
whose largest system is a shape keeps the shape's orientation |
| components | left to right by rank, `pose.GAP` apart |

The ring systems: each drawn once, by kind, its drawing and mirror image in plane coordinates.

| kind | drawing |
| --- | --- |
| shape | `shapes.fused3d`: a predefined cage, rings fused to it on one edge each as regular polygons |
| circle | a crown `cycles` calls a `Circle`: `templates.crown`, its edge-fused rings regular polygons outward; a ring \
of `MEDIUM` atoms with smaller rings fused on its edges: the regular polygon, those outward (`_medium`); a ring of \
`WRAP` atoms sharing a path with fused smaller rings: those regular, the ring an arc round them (`_wrap`) |
| | sparse saturated odd rings through 15 atoms use a regular polygon. Larger fused rings with stated double-bond \
stereo can use an arc with local reflections to keep the configuration |
| ring | one ring of up to `TEMPLATE` atoms: its regular polygon |
| system | rings of up to `TEMPLATE` atoms: the first clean `edits._block_drawings` drawing, else the first; an \
ortho-fused system's the most regular of the first `REGULAR` clean ones, its rings evened by `relax.regularize` |
| | long lattice bridges in clean, untemplated systems are shortened when the rings become more regular |
| | an ortho-fused macrocycle or one returning along a single fused unit: small rings evened too, unless that \
adds a defect |
| units | a macrocycle holding a ring of up to `TEMPLATE` atoms: the first clean drawing, if it has no defect of \
its own |
| tree | any other macrocycle: None, so it rides the tree |

A system or units drawing is a function of the system's key alone: its all-carbon skeleton with one stub per bond
leaving it. It is computed once on the key renumbered in its canonical order, that order deciding every tie, and
cached;
a molecule gets it through the skeleton mapping whose canonical ranks come first, so no drawing depends on atom
order or on which molecule was drawn before.
"""
from itertools import combinations, islice
from math import atan2, cos, dist, fsum, hypot, pi, sin, tan

from ...core import MoleculeContainer
from .lattice import L, project
from .relax import balance_lengths, count_defects
from .shapes import fused3d, shape
from .tree import Grid


__all__ = ['TEMPLATE', 'FIT', 'STRETCHED', 'system_drawing', 'covered', 'fit', 'cascade_layout', 'in_ring_angle']

TEMPLATE = 9            # the largest ring a polygon or a system drawing covers
MAPPINGS = 48           # skeleton symmetries tried when mapping a cached drawing onto a molecule
CACHE = 4096
REGULAR = 8             # clean system drawings compared for the most regular
LONGEST_BOND = 2 * L    # the longest bond a nudge of a bridged system's drawing leaves
SPACE = .7 * L          # two atoms nearer than this, neither bonded nor geminal, are spaced by a flip or stretch
LABEL_SPACE = .85 * L   # clearance between labels around crowded ring exits
FIT = 32                # fitting moves at most per component
STRETCHED = 3 * L       # the longest a fitting stretch leaves a bond
EXIT = pi / 2 - 1e-6    # the least angle a fitting move leaves between a substituent and its atom's ring bonds
PINCH = pi / 3 - 1e-6   # the least angle a fitting move leaves between two bonds of an acyclic atom, or two
                        # substituents of a ring atom
LARGE = 300             # heavy atoms of a component past which smiles-drawer draws it, not the fit
CRAMP = pi / 8          # a substituent's bond this near a ring bond of its atom is folded onto the ring, unless
                        # the atom has two of each: then `PINCH`
EVEN = pi / 36          # how far below `360 / n` a gap of an acyclic atom of n bonds is off even
UNSTICK = 8             # flips and bends the fit tries with a repair after each, when stuck
AFTER = 8               # repair moves after such a move
MASSIVE = 6             # atoms on each side of a bridge the stuck fit moves whole
REACH = 2               # steps a kick's stretch at a bridge takes at most
WIDE = 12               # kicks at bridges tried per round
POLISH = 4              # rounds of kicks once no defect is left
CROWDED = .99 * L       # unbonded atoms nearer than the lattice's 1 L overload a corner
LOOSE = 1.5 * L         # and nearer than this, a tie between two flips decided
UNLOAD = .01            # the least overload, in L squared, a flip of `_unload` removes
SETTLE = 8              # substituents a component's settle tries
SMALL_SETTLE = 40       # the most atoms a settled substituent holds
NUDGES = tuple((r * cos(k * pi / 6), r * sin(k * pi / 6)) for r in (L / 4, L / 2) for k in range(12))
KIND = {'flip': 0, 'rotate': 1, 'stretch': 2}
MEDIUM = (9, 12)        # a fused ring this size is a regular polygon, off the lattice
WRAP = (10, 16)         # a ring this size sharing a path with fused smaller rings is drawn round them
JOIN = tuple(1 + k / 10 for k in range(21))           # `_joined`: the stretches of the joining bond, least first
TURNS = tuple(sorted(range(-90, 91, 5), key=abs))     # and its turns off the far atom's bisector, in degrees
BEND = 1                # degrees: `_joined` ranks walks by their `bend` in steps this wide
SPREAD = (.85, 1.25)    # in `L`, the bonds a `_walk` may take
TILTED = 3              # the best `_joined` poses whose walks are tried with their ends shaped by `TILTS`
# a `_walk`'s ends: degrees off their bisectors, and how much harder it leaves the first than it reaches the second
TILTS = tuple(sorted(((u, v, w) for u in range(-30, 31, 10) for v in range(-30, 31, 10) for w in (.5, .7, 1, 1.4, 2)),
                     key=lambda t: (abs(t[0]) + abs(t[1]), abs(t[2] - 1))))
CURVE = 48              # the samples of a `_walk`'s cubic


def system_drawing(mol, atoms, rings, rank):
    """`(kind, [drawing, mirror image])` of the ring system `atoms` with `rings`, each drawing `{atom: (x, y)}`, or
    None to leave it to the tree; `kind` one of the table's."""
    found = fused3d(mol, atoms, rings, rank)
    if found is not None:
        return 'shape', [p for p, _ in found[1]]
    found = _circle(mol, atoms, rings, rank)
    if found is None:
        found = _medium(mol, atoms, rings)
    if found is None:
        found = _peri(mol, atoms, rings)
    if found is None:
        found = _wrap(mol, atoms, rings)
    if found is not None:
        return 'circle', [found, {x: (-p[0], p[1]) for x, p in found.items()}]
    if len(rings) == 1:
        ring = rings[0]
        if len(ring) > TEMPLATE:
            return None
        plane = _regular(ring)
        return 'ring', [plane, {x: (-p[0], p[1]) for x, p in plane.items()}]
    if min(map(len, rings)) > TEMPLATE:
        return None
    key, order = _key(mol, atoms)
    drawn = _drawing(key)
    if drawn is None:
        return None
    ref, pts = drawn
    best = None
    for mapping in islice(ref.as_query().get_mapping(key), MAPPINGS):
        mine = {order[mapping[i] - 1]: p for i, p in pts.items()}
        tie = tuple(rank[x] for _, x in sorted((i, order[mapping[i] - 1]) for i in pts))
        if best is None or tie < best[0]:
            best = (tie, mine)
    if best is None:
        return None
    plane = best[1]
    return ('system' if max(map(len, rings)) <= TEMPLATE else 'units'), [plane, {x: (-p[0], p[1]) for x, p in
                                                                           plane.items()}]


def _circle(mol, atoms, rings, rank):
    """The crown drawing of a block whose main cycle `cycles` calls a `Circle`, `{atom: (x, y)}`, or None: the
    cycle on `templates.crown`; each ring fused on one of its edges the regular polygon on that edge, away from the
    centre; None when an atom is left or a stated
    cis/trans unit would break, its substituents where their exits put them."""
    from ...core.chains import MACRO, Circle, cycles
    from .templates import crown
    if max(map(len, rings)) < MACRO:
        return None
    component = next(c for c in mol.connected_components if atoms <= set(c))
    found = cycles(mol.substructure(component))
    if not isinstance(found, Circle) or not set(found.ring) <= atoms:
        return None
    plane = {x: (p[0] * L, p[1] * L) for x, p in zip(found.ring, crown(len(found.ring), found.period))}
    for r in rings:
        if set(r) <= set(plane):
            continue
        shared = [x for x in r if x in plane]
        if len(shared) != 2 or shared[1] not in mol.neighbors_of(shared[0]):
            return None
        r = list(r)
        i = r.index(shared[0])
        path = r[i:] + r[:i]                            # from one shared atom round to the other
        if path[1] == shared[1]:
            path = [path[0]] + path[1:][::-1]
        (ax, ay), (bx, by) = plane[path[0]], plane[path[-1]]
        mx, my = (ax + bx) / 2, (ay + by) / 2
        k = len(r)
        h = L / (2 * tan(pi / k))
        nx, ny = -(by - ay) / L, (bx - ax) / L          # the edge's normal, turned outward
        if nx * mx + ny * my < 0:
            nx, ny = -nx, -ny
        cx, cy = mx + nx * h, my + ny * h
        rad = L / (2 * sin(pi / k))
        t0 = atan2(ay - cy, ax - cx)
        t1 = atan2(by - cy, bx - cx)
        step = min((2 * pi / k, -2 * pi / k),           # the way round that ends on the other shared atom
                   key=lambda d: abs((t0 + d * (k - 1) - t1 + pi) % (2 * pi) - pi))
        for j, x in enumerate(path[1:-1], 1):
            plane[x] = (cx + rad * cos(t0 + step * j), cy + rad * sin(t0 + step * j))
    if set(plane) != set(atoms):
        return None
    from .relax import _ct_broken, _frames
    probe = dict(plane)                                 # each substituent where its exit will put it: the bisector
    for x in found.ring:
        ring_nb = [y for y in mol.neighbors_of(x) if y in plane]
        ux = sum(plane[x][0] - plane[y][0] for y in ring_nb)
        uy = sum(plane[x][1] - plane[y][1] for y in ring_nb)
        d = hypot(ux, uy) or 1.
        for y in mol.neighbors_of(x):
            if y not in plane:
                probe[y] = (plane[x][0] + ux / d * L, plane[x][1] + uy / d * L)
    frames = _frames(mol, probe)
    return None if _ct_broken(mol, probe, frames, set(probe)) else plane


def _medium(mol, atoms, rings):
    """A block of a ring of `MEDIUM` atoms and smaller rings fused to it on one edge each, `{atom: (x, y)}`, or
    None: the medium ring a regular polygon, every other ring one outward on its edge, off the lattice; None when a
    ring shares no single edge, lands on the drawing, or a stated cis/trans unit would break."""
    from .relax import _ct_broken, _frames
    from .shapes import _polygons
    big = max(rings, key=len)
    if len(rings) == 1:
        # A sparsely substituted odd cycle cannot close on the honeycomb without a sharp turn.
        if not TEMPLATE < len(big) <= WRAP[1] or not len(big) % 2 or sum(mol.degree_of(x) - 2 for x in big) > 1:
            return None
        if any(mol.order_of(x, big[i - 1]) != 1 for i, x in enumerate(big)):
            return None
    elif not MEDIUM[0] <= len(big) <= MEDIUM[1] or sum(len(r) >= MEDIUM[0] for r in rings) > 1:
        return None
    elif len(big) == TEMPLATE and any(mol.degree_of(x) > 3 for x in big):
        # Keep the system template at a four-arm junction rather than forcing the nonagon's 140-degree angle.
        return None
    plane = _regular(big)
    _dent(mol, plane, big, rings, _ring_frames(mol, big))
    plane = _polygons(mol, plane, [q for q in rings if q is not big])
    if plane is None or set(plane) != set(atoms):
        return None
    probe = dict(plane)                                 # each substituent on its atom's outward bisector
    for x in atoms:
        ring_nb = [y for y in mol.neighbors_of(x) if y in plane]
        ux = sum(plane[x][0] - plane[y][0] for y in ring_nb)
        uy = sum(plane[x][1] - plane[y][1] for y in ring_nb)
        d = hypot(ux, uy) or 1.
        for y in mol.neighbors_of(x):
            if y not in plane:
                probe[y] = (plane[x][0] + ux / d * L, plane[x][1] + uy / d * L)
    return None if _ct_broken(mol, probe, _frames(mol, probe), set(probe)) else plane


def _ring_frames(mol, big):
    """Express each stated ring double bond using its ring neighbours, even before branches are placed."""
    from .relax import _frames
    at = {x: i for i, x in enumerate(big)}
    frames = []
    n = len(big)
    for unit, (a, u, v, b), ends in _frames(mol, mol):
        if u not in at or v not in at or (at[u] - at[v]) % n not in (1, n - 1):
            continue
        if (at[u] - at[v]) % n == 1:
            a, u, v, b = b, v, u, a
        near, far = big[at[u] - 1], big[(at[v] + 1) % n]
        if (near != a) != (far != b):
            unit = dict(unit, parity=3 - unit['parity'])
        frames.append((unit, (near, u, v, far), ends))
    return sorted(frames, key=lambda f: at[f[1][1]])


def _dent(mol, plane, big, rings, frames):
    """Each stated trans double bond of the polygon `big` that `plane` draws cis made trans, in place: one of its
    atoms reflected across the chord of its two ring neighbours, every bond kept; the atom in no other ring and with
    fewer substituents first.  A regular polygon draws every ring double bond cis."""
    from .relax import _ct_broken
    n = len(big)
    at = {x: i for i, x in enumerate(big)}
    for unit in frames:
        _, (_, u, v, _), _ = unit
        if not _ct_broken(mol, plane, [unit], {u, v}):
            continue
        for x in sorted((u, v), key=lambda x: (sum(x in q for q in rings), mol.degree_of(x), -at[x])):
            if sum(x in q for q in rings) > 1:
                continue
            a, b = big[(at[x] - 1) % n], big[(at[x] + 1) % n]
            (ax, ay), (bx, by), (px, py) = plane[a], plane[b], plane[x]
            ex, ey = bx - ax, by - ay
            k = ((px - ax) * ex + (py - ay) * ey) / (ex * ex + ey * ey)
            dented = {**plane, x: (2 * (ax + k * ex) - px, 2 * (ay + k * ey) - py)}
            if not _ct_broken(mol, dented, [unit], {u, v}):
                plane.update(dented)
                break

def _peri(mol, atoms, rings):
    """A block whose largest ring, of 7 to `TEMPLATE` atoms, closes round an ortho-fused set of smaller rings at a
    peri atom, `{atom: (x, y)}`, or None: the smaller rings regular polygons each fused on one edge, the largest
    ring's free atoms an arc of equal bonds from one placed atom to the other, outward -- an indole's pyrrole stays
    regular and the azepine bridging it takes the strain.  None when the rest is no such arc or it lands on the
    drawing."""
    from .shapes import _polygons
    big = max(rings, key=len)
    small = [r for r in rings if r is not big]
    if not 7 <= len(big) <= TEMPLATE or not small or any(len(r) >= len(big) for r in small) or \
            not any(sum(x in r for r in rings) == 3 for x in big):
        return None
    first = small[0]
    n = len(first)
    rad = L / (2 * sin(pi / n))
    plane = {x: (rad * cos(2 * pi * i / n), rad * sin(2 * pi * i / n)) for i, x in enumerate(first)}
    plane = _polygons(mol, plane, small[1:])
    if plane is None:
        return None
    added = _arc(plane, big)
    if added is None:
        return None
    plane.update(added)
    return plane if set(plane) == set(atoms) else None


def _arc(plane, big):
    """`{atom: (x, y)}` for the atoms of the ring `big` not in `plane`, one contiguous run, an arc of equal bonds `L`
    from one placed atom to the other bulging away from the drawn atoms' centroid; None when the run is not one, its
    chord is too long, or an arc atom lands within `L / 2` of a drawn one."""
    k = len(big)
    free = [i for i, x in enumerate(big) if x not in plane]
    if not free or len(free) == k:
        return None
    start = next(i for i in range(k) if big[i] in plane and big[(i + 1) % k] not in plane)
    path = [big[start]]
    i = (start + 1) % k
    while big[i] not in plane:
        path.append(big[i])
        i = (i + 1) % k
    path.append(big[i])
    if len(path) - 2 != len(free):
        return None
    (ax, ay), (bx, by) = plane[path[0]], plane[path[-1]]
    c = hypot(bx - ax, by - ay)
    m = len(path) - 1                                   # bonds of the arc, each `L`
    if c >= m * L or c < 1e-9:
        return None
    lo, hi = 1e-6, 2 * pi / m - 1e-6                    # the arc's turn per bond: chord `c` of `m` chords `L`
    for _ in range(60):
        phi = (lo + hi) / 2
        if L * sin(m * phi / 2) / sin(phi / 2) > c:
            lo = phi
        else:
            hi = phi
    r = L / (2 * sin(phi / 2))
    mx, my = (ax + bx) / 2, (ay + by) / 2
    gx = sum(p[0] for p in plane.values()) / len(plane)
    gy = sum(p[1] for p in plane.values()) / len(plane)
    nx, ny = -(by - ay) / c, (bx - ax) / c
    if (mx - gx) * nx + (my - gy) * ny < 0:
        nx, ny = -nx, -ny                               # bulging away from what is drawn
    h = r * cos(m * phi / 2)
    cx, cy = mx - nx * h, my - ny * h
    ta = atan2(ay - cy, ax - cx)
    step = min((phi, -phi), key=lambda d: abs((ta + m * d - atan2(by - cy, bx - cx) + pi) % (2 * pi) - pi))
    added = {x: (cx + r * cos(ta + step * j), cy + r * sin(ta + step * j)) for j, x in enumerate(path[1:-1], 1)}
    if any(hypot(q[0] - p[0], q[1] - p[1]) < L / 2 for q in added.values() for p in plane.values()):
        return None
    return added


def _wrap(mol, atoms, rings):
    """A block whose one ring of `WRAP` atoms shares a path of two bonds or more with an ortho-fused set of smaller
    rings, `{atom: (x, y)}`, or None: that set regular polygons each fused on one edge, the large ring's free atoms an
    `_arc` round, the shared path's inner atoms inside it, and every ring left fused on by `_outward`; `_joined` when
    two such sets share the large ring; None when the set reaches the large ring off that path or anything lands on
    the drawing."""
    from .shapes import _polygons
    big = max(rings, key=len)
    small = [r for r in rings if r is not big]
    if len(big) < WRAP[0] or not small or any(len(r) > TEMPLATE for r in small):
        return None
    on = set(big)
    long = len(big) > WRAP[1]
    if long:
        from .relax import _ct_broken
        frames = _ring_frames(mol, big)
        if not frames:
            return None
    seed = [r for r in small if len(on.intersection(r)) >= 3]
    if len(seed) != 1:
        return None if long else _joined(mol, atoms, big, small)
    core, shared = [seed[0]], on.intersection(seed[0])
    grown = True
    while grown:
        grown = False
        for r in small:
            if r not in core and on.intersection(r) <= shared and \
                    any(len(set(r) & set(q)) == 2 for q in core):
                core.append(r)
                grown = True
    plane = _polygons(mol, _regular(core[0]), core[1:])
    if plane is None:
        return None
    added = _arc(plane, big)
    if added is not None:
        got = _outward(mol, {**plane, **added}, [r for r in small if r not in core])
        if got is not None and set(got) == set(atoms) and _closest(got) >= L / 2:
            if long:
                # Dents in a conjugated chain can change the preceding double bond's frame.
                wrong = _ct_broken(mol, got, frames, on)
                while wrong:
                    _dent(mol, got, big, rings, frames)
                    remaining = _ct_broken(mol, got, frames, on)
                    if remaining >= wrong:
                        return None
                    wrong = remaining
                if _closest(got) < L / 2:
                    return None
            return got
    return None if long else _joined(mol, atoms, big, small)


def _joined(mol, atoms, big, small):
    """A large ring round two ortho-fused sets of smaller rings, each sharing a path of two bonds or more with it and
    bonded to the other across it, `{atom: (x, y)}`, or None: each set regular polygons, the bond joining them on the
    exterior bisector of one end, stretched by one of `JOIN` and turned at the other end by one of `TURNS`, the large
    ring's free atoms a `_walk` round from bisector to bisector with no atom inside the ring and none within `3 L / 4`
    of another; of those, the walk turning most evenly, then the least stretch and turn, its ends then shaped by
    `TILTS` where that rounds it further."""
    on = set(big)
    units = []
    for r in small:
        hit = [u for u in units if any(len(set(r) & set(q)) >= 2 for q in u)]
        units = [u for u in units if all(u is not h for h in hit)] + [[r, *(q for h in hit for q in h)]]
    two = [u for u in units if len(on.intersection(x for r in u for x in r)) >= 3]
    if len(two) != 2:
        return None
    rest = [r for u in units if all(u is not t for t in two) for r in u]
    drawn = []
    for unit in two:
        seed = max(unit, key=lambda r: len(on.intersection(r)))
        plane = _outward(mol, _regular(seed), [r for r in unit if r is not seed])
        if plane is None:
            return None
        drawn.append(plane)
    joints = [(x, y) for x in drawn[0] if x in on for y in mol.neighbors_of(x) if y in on and y in drawn[1]]
    if len(joints) != 1:
        return None
    (a, b), = joints
    ends = ((drawn[0], a, drawn[1], b), (drawn[1], b, drawn[0], a))
    def finish(plane, tilt):
        walked = _walk(mol, plane, big, tilt)
        if walked is None:
            return None
        bend, added = walked
        got = _outward(mol, {**plane, **added}, rest)
        if got is None or set(got) != set(atoms) or _closest(got) < 3 * L / 4:
            return None
        ring = [got[x] for x in big]
        if any(_inside(got[x], ring) for x in got if x not in on):
            return None
        return round(bend / BEND), got

    poses = []
    for stretch in JOIN:
        for turn in TURNS:
            for fixed, f, moved, g in ends:
                dx, dy = _bisector(mol, fixed, f)
                jx, jy = fixed[f][0] + stretch * L * dx, fixed[f][1] + stretch * L * dy
                for mirror in (1, -1):
                    flip = {x: (p[0], mirror * p[1]) for x, p in moved.items()}
                    ex, ey = _bisector(mol, flip, g)
                    t = atan2(-dy, -dx) - atan2(ey, ex) + turn * pi / 180
                    c, s = cos(t), sin(t)
                    gx, gy = flip[g]
                    plane = {**fixed, **{x: (jx + (p[0] - gx) * c - (p[1] - gy) * s,
                                             jy + (p[0] - gx) * s + (p[1] - gy) * c) for x, p in flip.items()}}
                    if _closest(plane) < 3 * L / 4:
                        continue
                    done = finish(plane, TILTS[0])
                    if done is not None:
                        poses.append((done[0], len(poses), plane, done[1]))
    best = None
    for score, n, plane, got in sorted(poses, key=lambda p: p[:2])[:TILTED]:
        if best is None or score < best[0]:
            best = (score, got)
        for tilt in TILTS[1:]:                          # the run's ends let off their bisectors to round it
            done = finish(plane, tilt)
            if done is not None and (best is None or done[0] < best[0]):
                best = done
    return None if best is None else best[1]


def _walk(mol, plane, big, tilt):
    """`(bend, {atom: (x, y)})` for the one run of `big`'s atoms not in `plane`, or None: atoms at equal steps along
    the cubic from one placed end to the other, leaving and reaching them on their exterior bisectors turned by
    `tilt[0]` and `tilt[1]` degrees, its first tangent `tilt[2]` times its last, as long as the run's bonds `L`;
    `bend` in degrees the root mean square of what the run's ends leave their bisectors and each turn inside it a
    regular polygon's; None when the run is not one or a bond leaves `SPREAD`."""
    k = len(big)
    start = next((i for i in range(k) if big[i] in plane and big[(i + 1) % k] not in plane), None)
    if start is None:
        return None
    path = [big[start]]
    i = (start + 1) % k
    while big[i] not in plane:
        path.append(big[i])
        i = (i + 1) % k
    path.append(big[i])
    if len(path) - 2 != sum(x not in plane for x in big):
        return None
    (ax, ay), (bx, by) = plane[path[0]], plane[path[-1]]
    (sx, sy), (ex, ey) = _bisector(mol, plane, path[0]), _bisector(mol, plane, path[-1])
    ends = [(ax - sx * L, ay - sy * L), (ax, ay)], [(bx, by), (bx - ex * L, by - ey * L)]
    u, v = tilt[0] * pi / 180, tilt[1] * pi / 180
    sx, sy = sx * cos(u) - sy * sin(u), sx * sin(u) + sy * cos(u)
    ex, ey = ex * cos(v) - ey * sin(v), ex * sin(v) + ey * cos(v)
    m = len(path) - 1
    f0, f1 = tilt[2] ** .5, tilt[2] ** -.5

    def curve(h):
        out = []
        for n in range(CURVE + 1):
            t = n / CURVE
            t2, t3 = t * t, t * t * t
            p0, m0, p1, m1 = 2 * t3 - 3 * t2 + 1, (t3 - 2 * t2 + t) * h * f0, 3 * t2 - 2 * t3, (t3 - t2) * h * f1
            out.append((p0 * ax + m0 * sx + p1 * bx - m1 * ex, p0 * ay + m0 * sy + p1 * by - m1 * ey))
        return out

    def length(pts):
        return sum(hypot(p[0] - q[0], p[1] - q[1]) for p, q in zip(pts, pts[1:]))
    lo, hi = 0., 4 * m * L
    if length(curve(lo)) > m * L or length(curve(hi)) < m * L:
        return None
    for _ in range(24):
        h = (lo + hi) / 2
        if length(curve(h)) < m * L:
            lo = h
        else:
            hi = h
    dense = curve(h)
    step = length(dense) / m
    pts, run, want = [], 0., step
    for p, q in zip(dense, dense[1:]):
        d = hypot(q[0] - p[0], q[1] - p[1])
        while run + d >= want and len(pts) < m - 1:
            f = (want - run) / d
            pts.append((p[0] + f * (q[0] - p[0]), p[1] + f * (q[1] - p[1])))
            want += step
        run += d
    chain = [*ends[0], *pts, *ends[1]]
    if any(not SPREAD[0] * L <= hypot(p[0] - q[0], p[1] - q[1]) <= SPREAD[1] * L for p, q in zip(chain[1:], pts)):
        return None
    turns = [(atan2(r[1] - q[1], r[0] - q[0]) - atan2(q[1] - p[1], q[0] - p[0]) + pi) % (2 * pi) - pi
             for p, q, r in zip(chain, chain[1:], chain[2:])]
    inner = turns[1:-1]
    even = (2 * pi / k) if sum(inner) > 0 else (-2 * pi / k)     # the turn of a regular `k`-gon
    off = [turns[0], turns[-1], *(t - even for t in inner)]
    return (sum(t * t for t in off) / len(off)) ** .5 * 180 / pi, dict(zip(path[1:-1], pts))


def _regular(ring):
    """`{atom: (x, y)}`: `ring` a regular polygon of side `L` round the origin."""
    n = len(ring)
    rad = L / (2 * sin(pi / n))
    return {x: (rad * cos(2 * pi * i / n), rad * sin(2 * pi * i / n)) for i, x in enumerate(ring)}


def _bisector(mol, plane, x):
    """The unit vector from `x` away from its neighbours drawn in `plane`."""
    vx = vy = 0.
    for y in mol.neighbors_of(x):
        if y in plane:
            vx += plane[y][0] - plane[x][0]
            vy += plane[y][1] - plane[x][1]
    h = hypot(vx, vy) or 1.
    return -vx / h, -vy / h


def _closest(plane):
    pts = list(plane.values())
    return min(hypot(p[0] - q[0], p[1] - q[1]) for i, p in enumerate(pts) for q in pts[:i])


def _inside(point, polygon):
    """Whether `point` lies inside `polygon`, a list of `(x, y)`, by ray crossings."""
    x, y = point
    hit = False
    for (x1, y1), (x2, y2) in zip(polygon[-1:] + polygon[:-1], polygon):
        if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
            hit = not hit
    return hit


def _outward(mol, plane, rest):
    """`plane` with each ring of `rest` fused on: a regular polygon on the one edge it shares, an `_arc` from a
    longer shared path; None when a ring is neither or lands on the drawing."""
    from .shapes import _polygons
    rest = list(rest)
    while rest:
        for r in rest:
            on = sum(x in plane for x in r)
            if on == 2:
                got = _polygons(mol, plane, [r])
            elif 2 < on < len(r):
                got = _arc(plane, r)
                got = None if got is None else {**plane, **got}
            else:
                continue
            if got is not None:
                break
        else:
            return None
        plane = got
        rest.remove(r)
    return plane


def _key(mol, atoms):
    """`(key molecule, order)`: `atoms` and their bonds as an all-carbon, all-single-bond graph with one stub atom
    per bond leaving them; `order[i]` the atom of `mol` the key's atom `i + 1` stands for, None for a stub."""
    inside = sorted(atoms)
    out = MoleculeContainer()
    order = []
    with out.edit() as e:
        index = {}
        for x in inside:
            index[x] = e.add_atom('C')
            order.append(x)
        for x in inside:
            for y in mol.neighbors_of(x):
                if y in index:
                    if x < y:
                        e.add_bond(index[x], index[y], 1)
                else:
                    e.add_bond(index[x], e.add_atom('C'), 1)
                    order.append(None)
    return out, order


_DRAWINGS = {}           # key bytes -> drawing; cleared past `CACHE` keys


def _drawing(key):
    """`(key molecule, {key atom: (x, y)})` of the system the key stands for, or None; computed once per key."""
    k = key.canonical_bytes
    if k in _DRAWINGS:
        return _DRAWINGS[k]
    from .edits import _block_drawings                   # the block functions need the full layout package
    from .rings import ring_blocks
    key = _canonical_copy(key)                          # numbered by canonical rank: one drawing per key bytes
    rank = key.canonical_order()
    blocks = [b for b in ring_blocks(key) if len(b[0]) > 1]
    out = None
    CLEANS = REGULAR
    if blocks:
        atoms, rings = max(blocks, key=lambda b: len(b[0]))
        ortho = all(sum(x in r for r in rings) <= 2 for x in atoms)     # no peri or bridged atom
        first, best = None, None
        for pts, clean in _block_drawings(key, atoms, rings, rank):
            plane = {x: project(p) for x, p in pts.items()}
            if first is None:
                first = plane
            if clean and not ortho:
                best = (0., plane)
                break
            if clean:                                   # of the clean drawings the most regular, the first on a tie
                bad = _irregularity(plane, rings)
                if best is None or bad < best[0] - 1e-9:
                    best = (bad, plane)
                if bad < 1e-6:
                    break
                CLEANS -= 1
                if not CLEANS:
                    break
        if best is not None:
            first = best[1]
        if first is not None and not ortho and max(map(len, rings)) <= TEMPLATE:
            _untangle(key, first, atoms)                # a bridged small-ring system's own defects, nudged out once
            if sum(len(r) == 5 for r in rings) >= 2:
                from .relax import wheels
                wheels(key.substructure(atoms), first, rings, rank)
            _shorten_bridges(key, first, atoms, rings, rank)
        if first is not None and (ortho or _single_return(rings)):
            from .relax import regularize                   # the key has no stated geometry to keep: even its rings
            ring = key.substructure(atoms)               # the drawing holds the ring atoms alone
            kept = dict(first)
            regularize(ring, first, [tuple(r) for r in rings], {x: rank[x] for x in ring})
            if max(map(len, rings)) > TEMPLATE and _defects(key, first, atoms) > _defects(key, kept, atoms):
                first.clear()                           # a macrocycle evened onto itself: drawn as it was
                first.update(kept)
        if first is not None and (max(map(len, rings)) <= TEMPLATE or not _defects(key, first, atoms)):
            out = (key, first)
    if len(_DRAWINGS) >= CACHE:
        _DRAWINGS.clear()
    _DRAWINGS[k] = out
    return out


def _single_return(rings):
    """One macrocycle returning along a single path of an otherwise ortho-fused unit.
    Its free chain can stretch at the exit without disturbing another unit on the macrocycle.
    """
    big = max(rings, key=len)
    if len(big) <= TEMPLATE:
        return False
    small = [r for r in rings if r is not big]
    unit = set().union(*small)
    return all(len(r) <= 8 for r in small) and all(sum(x in r for r in small) <= 2 for x in unit) and \
        sum(x in unit and big[i - 1] not in unit for i, x in enumerate(big)) == 1


def _defects(key, plane, atoms):
    """The defects of the ring system `atoms` of `key` drawn as `plane`."""
    return sum(count_defects(plane, list(atoms), [(n, m) for n in atoms for m in key.neighbors_of(n) if m in atoms
                                                  and n < m]))


def _untangle(key, plane, atoms):
    """While `plane`'s drawing of `atoms` has atoms close or on a bond, up to `FIT` times: nudge in place the atom
    of a defect by the move of `NUDGES` leaving fewest of those, then fewest crossings, ties to the shorter move and
    the lower rank, until none leaves fewer."""
    rank = key.canonical_order()
    bonds = [(n, m) for n in atoms for m in key.neighbors_of(n) if m in atoms and n < m]
    order = sorted(atoms, key=rank.__getitem__)
    def worst(plane):                                   # atoms close or on a bond first, then crossings
        close, cross, on = count_defects(plane, order, bonds)
        return close + on, cross
    now = worst(plane)
    for _ in range(FIT):
        if not now[0]:
            return
        best = None
        from .relax import defect_atoms
        trouble = defect_atoms(plane, order, bonds)
        for x in (x for x in order if x in trouble):
            old = plane[x]
            for k, (dx, dy) in enumerate(NUDGES):
                plane[x] = (old[0] + dx, old[1] + dy)
                if any(hypot(plane[x][0] - plane[y][0], plane[x][1] - plane[y][1]) > LONGEST_BOND
                       for y in key.neighbors_of(x) if y in atoms):
                    continue
                d = worst(plane)
                if d < now and (best is None or (d, k) < best[0][:2]):
                    best = ((d, k, rank[x]), x, plane[x])
            plane[x] = old
        if best is None:
            return
        (now, _, _), x, q = best
        plane[x] = q


def _shorten_bridges(key, plane, atoms, rings, rank):
    """Redistribute the strain of a long lattice bridge in a clean, planar small-ring system."""
    from .templates import template_block
    bonds = sorted((x, y) for x in atoms for y in key.neighbors_of(x) if y in atoms and x < y)
    if not any(dist(plane[x], plane[y]) > LONGEST_BOND + 1e-9 for x, y in bonds) or \
            template_block(key, atoms, rings, rank) is not None or _defects(key, plane, atoms):
        return
    unbonded = [(x, y) for x, y in combinations(sorted(atoms), 2) if y not in key.neighbors_of(x)]
    trial = plane.copy()
    for _ in range(FIT):
        balance_lengths(trial, bonds, unbonded)
        lengths = [dist(trial[x], trial[y]) for x, y in bonds]
        if max(lengths) < 4 / 3 * min(lengths):
            if not _defects(key, trial, atoms) and _irregularity(trial, rings) < _irregularity(plane, rings):
                plane.update(trial)
            return


def _irregularity(plane, rings):
    """The worst ring of `plane`: its largest bond's departure from `L`, in `L`s, plus its largest angle's from the
    regular polygon's, in radians."""
    worst = 0.
    for r in rings:
        n = len(r)
        ideal = pi - 2 * pi / n
        bond = max(abs(hypot(plane[a][0] - plane[b][0], plane[a][1] - plane[b][1]) / L - 1)
                   for a, b in zip(r, r[1:] + r[:1]))
        angle = 0.
        for i in range(n):
            a, x, b = plane[r[i - 1]], plane[r[i]], plane[r[(i + 1) % n]]
            t = abs((atan2(a[1] - x[1], a[0] - x[0]) - atan2(b[1] - x[1], b[0] - x[0]) + pi) % (2 * pi) - pi)
            angle = max(angle, abs(t - ideal))
        worst = max(worst, bond + angle)
    return worst


def _canonical_copy(mol):
    """`mol` with its atoms numbered in canonical rank order, so equal canonical bytes give one numbering."""
    rank = mol.canonical_order()
    order = sorted(mol, key=rank.__getitem__)
    out = MoleculeContainer()
    with out.edit() as e:
        index = {x: e.add_atom(mol.atom(x).atomic_symbol) for x in order}
        for n, m in sorted(((n, m) for n in mol for m in mol.neighbors_of(n) if rank[n] < rank[m]),
                           key=lambda b: (rank[b[0]], rank[b[1]])):
            e.add_bond(index[n], index[m], mol.bond(n, m).order)
    return out


def fit(initial):
    """The plane of `initial`'s component after the fit: `{atom: (x, y)}`. The fit runs by flips and bends alone and
    with stretches allowed, neither leaving an atom off even, an acyclic atom's gaps at `360 / n` or a ring atom's lone
    substituent on its bisector, the better by `_judge` winning, the flips on a tie; when the winner leaves a defect or
    a broken cis/trans, the fit allowing atoms off even is run too, and the one leaving less wins; when it leaves a bond
    `_cramped`, that fit is run too and wins when `_judge` weighs it better."""
    return _fitted(initial)[0]


def _fitted(initial):
    """`(plane, judged)`: `fit`'s plane and its `_judge`."""
    flips, left = _fit(initial, True, False)
    judged = _judge(initial, flips, left)
    if judged == ((0, 0), 0, 0, 0, 0, False, 0.):       # nothing a stretch could better
        return flips, judged
    plane, rest = _fit(initial, True)
    stretched = _judge(initial, plane, rest)
    if judged <= stretched:
        plane, rest = flips, left
    else:
        judged = stretched
    if rest > (0, 0):
        other, more = _fit(initial, False)
        if more < rest:
            return other, _judge(initial, other, more)
    elif judged[2]:                                     # a bond cramped onto its ring: the fit off even may free it
        other, more = _fit(initial, False)
        weighed = _judge(initial, other, more)
        if weighed < judged:
            return other, weighed
    return plane, judged


def _judge(initial, plane, left):
    """`(defects and broken cis/trans, atoms inside rings, atoms `_cramped`, atoms off even, ring atoms `_squeezed`, an
    unbonded pair nearer than `SPACE`, stretch in `L`s)` of a fitted `plane`: how `fit` weighs a drawing by flips
    against one by stretches."""
    scope = initial.scope
    rings = [r for r in scope.rings if r[0] in plane]
    grid = Grid()
    for x in scope.atoms:
        grid.add(x, plane[x])
    close = any(y not in scope.within2[x] and hypot(plane[x][0] - plane[y][0], plane[x][1] - plane[y][1]) < SPACE
                for x in scope.atoms for y in grid.atoms(plane[x], SPACE) if y != x)
    stretch = sum(max(hypot(plane[p][0] - plane[x][0], plane[p][1] - plane[x][1]) - L, 0.)
                  for p, x, _ in initial.edges)
    every = set(scope.atoms)
    return (left, len(_inside_rings(plane, rings)), _cramped(scope, plane), _uneven(scope, plane, every),
            _squeezed(scope, plane, every), close, round(stretch / L, 2))


def _fit(initial, even, stretch=True):
    """`(plane, (defects, broken cis/trans))` after the fit; `even` forbids a move leaving an atom off even, no
    `stretch` any stretch of the repair."""
    env = initial.env()
    scope, mol = initial.scope, initial.mol
    orient, scope.orient = scope.orient, False          # the fit reads defects; the pose orients afterwards
    rings = [r for r in scope.rings if r[0] in env.plane]   # this component's own
    _repair(env, scope, mol, rings, even, stretch=stretch, gem=stretch)
    _unstick(env, scope, mol, rings, even, stretch)
    if even:
        _settle(env, initial, rings)
    _nudge(env, scope, mol)
    if even and env.defects <= 0 and not env.ct:
        _space(env, scope, mol)
        _unload(env, scope, mol, rings)
        _separate_hubs(env, scope)
    scope.orient = orient
    return dict(env.plane), (max(env.defects, 0), env.ct)


def _repair(env, scope, mol, rings, even, held=frozenset(), banned=frozenset(), budget=FIT, stretch=True, gem=False):
    """The fit's moves, up to `budget`, while a defect, a broken stated cis/trans or an atom inside a ring is left; no
    move shifts an atom of `held` or turns a bond of `banned`, nor, unless `stretch`, stretches one, nor, with `gem`,
    turns a ring atom's two substituents off even: the fit that stretches lengthens their bonds instead."""
    from .relax import _ct_broken, defect_atoms
    for _ in range(budget):
        inside = _inside_rings(env.plane, rings)
        if env.defects <= 0 and not env.ct and not inside:
            break
        trouble = defect_atoms(env.plane, scope.atoms, scope.bonds) | inside
        if env.ct:                                      # a broken stated cis/trans: its unit's atoms are trouble too
            trouble |= {x for f in scope.frames if _ct_broken(mol, env.plane, [f], set(f[2])) for x in f[2]}
        best = _best(env, scope, mol, rings, even, held, trouble,
                     (m for m in env._moves() if (m.pivot, m.other) not in banned and (stretch or m.kind != 'stretch')),
                     bool(inside), gem)
        if best is None:
            break
        _, moved, d, ct = best
        env.plane.update(moved)
        env.terms = tuple(a + b for a, b in zip(env.terms, d))
        env.ct += ct
        env._legal = None


def _bridges(initial):
    """The tree bonds on no ring joining two fragments of `MASSIVE` or more atoms each, and the tree bonds beside them:
    where a flip or stretch moves a whole fragment clear of another."""
    scope, n = initial.scope, len(initial.scope.atoms)
    core = {(p, x) for p, x, part in initial.edges if frozenset((p, x)) not in scope.ring_bonds and
            min(len(part), n - len(part)) >= MASSIVE}
    ends = {y for e in core for y in e}
    return {(p, x) for p, x, _ in initial.edges if (p, x) in core or p in ends or x in ends}


def _unstick(env, scope, mol, rings, even, stretch=True):
    """While the drawing leaves a defect, an atom off even or a long bond, up to `FIT` times: of the flips, anchored
    rotations and, when `stretch`, lengthening stretches up to `REACH` steps of a tree bond, none putting an atom off
    even when `even`, the `WIDE` at `_bridges` adding fewest defects, and while a defect is left the `UNSTICK` adding
    fewest of the flips and rotations whose subtree holds some atoms of the trouble but not all, each taken and up to
    `AFTER` repair moves run after it with that bond fixed; the one best by `_scene`, kept when better than now, at
    most `POLISH` times once no defect is left: a fragment moved clear only once the rest is repaired round it."""
    from .edits import masked
    from .primitive import LONGEST
    from .relax import defect_atoms
    from .score import delta_terms
    every = set(scope.atoms)
    bridges = _bridges(env.initial)
    for step in range(FIT):
        now = _scene(env, scope, every, rings)
        if now[:5] == (0, 0, 0, 0, 0.) or not now[0] and step >= POLISH:
            return
        trouble = defect_atoms(env.plane, scope.atoms, scope.bonds) if env.defects > 0 else set()
        cheap, wide = [], []
        for m in env._moves():
            at = (m.pivot, m.other) in bridges
            if m.kind == 'stretch':
                if not stretch or not at or m.arg <= 0:
                    continue
                kicks = [m._replace(arg=k * m.arg) for k in range(1, REACH + 1)]
            elif m.kind in ('flip', 'rotate') and (at or m.part & trouble and not trouble <= m.part):
                kicks = [m]
            else:
                continue
            for k in kicks:
                moved = env._moved(k)
                cut = {k.pivot, k.other}
                if masked(scope, env.plane, moved, LONGEST) or even and \
                        _uneven(scope, {**env.plane, **moved}, cut, stretch) > _uneven(scope, env.plane, cut, stretch):
                    continue
                d = delta_terms(scope, env.plane, moved)
                (wide if at else cheap).append(((d[0], KIND[k.kind], len(k.part), env.tie(k)), k, moved, d))
        tries = sorted(cheap, key=lambda o: o[0])[:UNSTICK] + sorted(wide, key=lambda o: o[0])[:WIDE]
        best = None
        saved = (dict(env.plane), env.terms, env.ct)
        for _, m, moved, d in tries:
            env.plane.update(moved)
            env.terms = tuple(a + b for a, b in zip(env.terms, d))
            env._legal = None
            _repair(env, scope, mol, rings, even, banned=frozenset({(m.pivot, m.other)}), budget=AFTER,
                    stretch=stretch, gem=stretch)
            got = _scene(env, scope, every, rings)
            if got < now and (best is None or got < best[0]):
                best = (got, dict(env.plane), env.terms, env.ct)
            env.plane, env.terms, env.ct = dict(saved[0]), saved[1], saved[2]
            env._legal = None
        if best is None:
            return
        _, env.plane, env.terms, env.ct = best
        env._legal = None


def _scene(env, scope, every, rings):
    """`(defects, broken cis/trans, atoms inside rings, atoms off even, stretch, -nearest unbonded pair)` of `env`'s
    drawing, distances in `L`s to 2 decimals: the order `_unstick` compares results by."""
    plane = env.plane
    grid = Grid()
    for x in scope.atoms:
        grid.add(x, plane[x])
    near = min((hypot(plane[x][0] - plane[y][0], plane[x][1] - plane[y][1]) for x in scope.atoms
                for y in grid.atoms(plane[x], L) if x < y and y not in scope.within2[x]), default=L)
    stretch = sum(max(hypot(plane[p][0] - plane[x][0], plane[p][1] - plane[x][1]) - L, 0.)
                  for p, x, _ in env.initial.edges)
    return (max(env.defects, 0), env.ct, len(_inside_rings(plane, rings)), _uneven(scope, plane, every),
            round(stretch / L, 2), -round(min(near, L) / L, 2))


def _best(env, scope, mol, rings, even, held, trouble, moves, inside=True, gem=False):
    """`(key, moved, delta terms, delta cis/trans)` of the fit's best of `moves` on `trouble`, or None."""
    from .edits import masked
    from .primitive import LONGEST
    from .relax import _ct_broken, _inr
    from .score import delta_terms
    best = None
    for m in moves:
        if m.kind == 'turn' or not m.part & trouble or trouble <= m.part:
            continue
        if not m.part & held:
            moved = env._moved(m)
            if m.kind == 'stretch':
                moved = _even_line(env, scope, mol, m, moved)
        elif held < m.part:                             # the same picture: the rest moved back
            moved = _inverse(env, m)
        else:
            continue
        if m.kind == 'stretch':
            (px, py), (qx, qy) = moved.get(m.pivot, env.plane[m.pivot]), moved.get(m.other, env.plane[m.other])
            if ((px - qx) ** 2 + (py - qy) ** 2) ** .5 > STRETCHED + 1e-9:
                continue
        if masked(scope, env.plane, moved, LONGEST):
            continue
        part = set(moved)
        d = delta_terms(scope, env.plane, moved)
        ct = _ct_broken(mol, {**env.plane, **moved}, scope.frames, set(moved)) - \
            _ct_broken(mol, env.plane, scope.frames, set(moved))
        if ct > 0 or (not ct and d[0] > 0) or (ct, d[0]) == (0, 0) and not inside:
            continue                                    # nothing inside a ring: a move must repair to count
        inr = _inr({**env.plane, **moved}, rings, part) - _inr(env.plane, rings, part)
        if inr > 0 or (ct, d[0], inr) >= (0, 0, 0):
            continue                                    # never an atom into a ring
        if _pinched(scope, {**env.plane, **moved}, part, even) > _pinched(scope, env.plane, part, even):
            continue                                    # never two bonds of an atom squeezed together
        bent = _bent_exits(scope, {**env.plane, **moved}, part) - _bent_exits(scope, env.plane, part)
        if bent > 0 and (ct, d[0]) >= (0, 0):
            continue                                    # a substituent bent onto its ring only to clear a defect
        if _cramped(scope, {**env.plane, **moved}, part) > _cramped(scope, env.plane, part):
            continue                                    # never a substituent folded onto its ring bond
        squeezed = _squeezed(scope, {**env.plane, **moved}, part) - _squeezed(scope, env.plane, part)
        if squeezed > 0 and (ct, d[0]) >= (0, 0):
            continue
        shaped = env.initial.shaped
        if _inward(scope, {**env.plane, **moved}, part, shaped) > _inward(scope, env.plane, part, shaped):
            continue                                    # never a substituent across its own ring
        uneven = _uneven(scope, {**env.plane, **moved}, part, gem) - _uneven(scope, env.plane, part, gem) if even else 0
        if uneven > 0:
            continue                                    # the even fit never bends: it stretches or flips instead
        sp3 = m.kind == 'stretch' and mol.hybridization_of(m.pivot) == 1 and mol.hybridization_of(m.other) == 1
        end = m.kind == 'stretch' and len(scope.adj[m.other]) == 1         # a terminal bond keeps its length
        line = m.kind == 'stretch' and not end and (m.pivot in scope.linear or m.other in scope.linear) and \
            not mol.atom(m.pivot).is_metal and not mol.atom(m.other).is_metal
        key = (ct, not line, d[0], bent, squeezed, uneven, inr, end, KIND[m.kind], len(moved), not sp3, env.tie(m))
        if best is None or key < best[0]:
            best = (key, moved, d, ct)
    return best


def _even_line(env, scope, mol, m, moved):
    """`moved` of the stretch `m` with its linear end, of two non-terminal neighbours, no metal among the three, moved
    half as far: the stretch shared by both bonds of the line, Si-Si-Si kept symmetric."""
    for x in (m.pivot, m.other):
        if x in scope.linear and not mol.atom(x).is_metal and all(len(scope.adj[y]) > 1 and not mol.atom(y).is_metal
                                                                  for y in scope.adj[x]):
            (px, py), (qx, qy) = env.plane[m.pivot], env.plane[m.other]
            d = hypot(qx - px, qy - py) or 1.
            dx, dy = (qx - px) / d * m.arg / 2, (qy - py) / d * m.arg / 2
            return {**moved, x: (env.plane[x][0] + dx, env.plane[x][1] + dy)}
    return moved


def _inverse(env, m):
    """`{atom: point}` of the atoms of `env`'s plane outside `m.part` moved by the inverse of `m`: the drawing `m`
    makes, up to a rigid motion, with `m.part` left in place."""
    from .primitive import _axis
    plane = env.plane
    (px, py), (qx, qy) = plane[m.pivot], plane[m.other]
    rest = [x for x in plane if x not in m.part]
    if m.kind == 'flip':
        dx, dy = _axis(px, py, qx, qy, m.arg)
        d = dx * dx + dy * dy or 1.
        out = {}
        for x in rest:
            ux, uy = plane[x][0] - px, plane[x][1] - py
            k = 2 * (ux * dx + uy * dy) / d
            out[x] = (px + k * dx - ux, py + k * dy - uy)
        return out
    if m.kind == 'rotate':
        t = -env._turn(m)
        c, s = cos(t), sin(t)
        return {x: (px + c * (plane[x][0] - px) - s * (plane[x][1] - py),
                    py + s * (plane[x][0] - px) + c * (plane[x][1] - py)) for x in rest}
    d = hypot(qx - px, qy - py) or 1.                   # stretch
    dx, dy = (px - qx) / d * m.arg, (py - qy) / d * m.arg
    return {x: (plane[x][0] + dx, plane[x][1] + dy) for x in rest}


def _settle(env, initial, rings):
    """Each ring substituent of up to `SMALL_SETTLE` atoms, not of a shape's projection, inside a ring, bent onto its
    ring or off its bisector, in rank order, up to `SETTLE`: the flip or anchored rotation of its tree bond putting it
    on the bisector outside every ring, then the repair with that bond never turned again; kept when that leaves no more
    defects or broken cis/trans and fewer atoms inside rings, bent or off even, the first such move of the fewest
    defects added."""
    from .relax import _ct_broken, _inr
    from .score import delta_terms
    scope, mol = initial.scope, initial.mol
    every = set(scope.atoms)

    def worse(plane):
        return len(_inside_rings(plane, rings)) + _bent_exits(scope, plane, every) + _uneven(scope, plane, every)
    targets = [(p, x, part) for p, x, part in initial.edges if len(part) <= SMALL_SETTLE and len(scope.adj[p]) == 3
               and p not in initial.projected
               and sum(frozenset((p, y)) in scope.ring_bonds for y in scope.adj[p]) == 2]
    tries = 0
    for p, x, part in sorted(targets, key=lambda e: scope.rank[e[1]]):
        if tries >= SETTLE:
            break
        if not (_off(scope, env.plane, p) or _bent_exits(scope, env.plane, part) or
                part & _inside_rings(env.plane, rings)):
            continue
        tries += 1
        now = (max(env.defects, 0), env.ct)
        bad = worse(env.plane)
        options = []
        for m in env._moves():
            if m.pivot != p or m.other != x or m.kind not in ('flip', 'rotate'):
                continue
            moved = env._moved(m)
            new = {**env.plane, **moved}
            if _off(scope, new, p) or _bent_exits(scope, new, part) or \
                    _inr(new, rings, set(moved)) > _inr(env.plane, rings, set(moved)):
                continue
            d = delta_terms(scope, env.plane, moved)
            options.append(((d[0], env.tie(m)), moved, d))
        for _, moved, d in sorted(options, key=lambda o: o[0]):
            saved = (dict(env.plane), env.terms, env.ct)
            env.ct += _ct_broken(mol, {**env.plane, **moved}, scope.frames, set(moved)) - \
                _ct_broken(mol, env.plane, scope.frames, set(moved))
            env.plane.update(moved)
            env.terms = tuple(a + b for a, b in zip(env.terms, d))
            env._legal = None
            _repair(env, scope, mol, rings, True, banned=frozenset({(p, x)}))
            if (max(env.defects, 0), env.ct) <= now and worse(env.plane) < bad:
                break
            env.plane, env.terms, env.ct = saved
            env._legal = None


def _overload(scope, plane, moved, grid):
    """`(tight, loose)` local overload between the atoms of `moved` and the rest, `grid` holding every atom where
    `plane` has it: over each such pair, neither bonded nor geminal, the squared shortfall below `CROWDED` and below
    `LOOSE`, in `L`s."""
    tight = loose = 0.
    for x, (px, py) in moved.items():
        for y in grid.atoms((px, py), LOOSE):
            if y in moved or y in scope.within2[x]:
                continue
            d = hypot(px - plane[y][0], py - plane[y][1])
            if d < LOOSE:
                loose += ((LOOSE - d) / L) ** 2
                if d < CROWDED:
                    tight += ((CROWDED - d) / L) ** 2
    return tight, loose


def _unload(env, scope, mol, rings):
    """Up to `FIT` times: the flip of a tree bond lowering most the tight `_overload` of its subtree against the rest,
    by `UNLOAD` or more, then the loose, adding no defect, broken cis/trans, atom off even, substituent
    `in_ring_angle` or atom inside a ring: a crowded corner opened by a flip where nothing is wrong."""
    from .edits import masked
    from .primitive import LONGEST
    from .relax import _ct_broken, _inr
    from .score import delta_terms
    shaped = env.initial.shaped
    for _ in range(FIT):
        plane = env.plane
        grid = Grid()
        for x in scope.atoms:
            grid.add(x, plane[x])
        if not any(y not in scope.within2[x] and hypot(plane[x][0] - plane[y][0], plane[x][1] - plane[y][1]) < CROWDED
                   for x in scope.atoms for y in grid.atoms(plane[x], CROWDED) if y != x):
            return                                      # no corner overloaded
        best = None
        for m in env._moves():
            if m.kind != 'flip':
                continue
            moved = env._moved(m)
            (t1, l1), (t0, l0) = _overload(scope, plane, moved, grid), \
                _overload(scope, plane, {x: plane[x] for x in moved}, grid)
            key = (round(t1 - t0, 6), round(l1 - l0, 6), len(m.part), env.tie(m))
            if t1 - t0 > -UNLOAD or best is not None and key >= best[0]:
                continue
            new = {**plane, **moved}
            part, cut = set(moved), {m.pivot, m.other}
            if masked(scope, plane, moved, LONGEST) or \
                    _uneven(scope, new, cut) > _uneven(scope, plane, cut) or \
                    _inward(scope, new, cut, shaped) > _inward(scope, plane, cut, shaped) or \
                    delta_terms(scope, plane, moved)[0] > 0 or \
                    _ct_broken(mol, new, scope.frames, part) > _ct_broken(mol, plane, scope.frames, part) or \
                    _inr(new, rings, part) > _inr(plane, rings, part):
                continue
            best = (key, moved)
        if best is None:
            return
        env.plane.update(best[1])
        env._legal = None


def _separate_hubs(env, scope):
    """Move two heavily branched crosses apart by one stretch when their arms crowd each other."""
    from .edits import STEP, Move, masked
    from .score import delta_terms

    adj, plane = scope.adj, env.plane
    hubs = {x for x in scope.atoms if len(adj[x]) == 4 and sum(len(adj[y]) > 1 for y in adj[x]) >= 3
            and all(frozenset((x, y)) not in scope.ring_bonds for y in adj[x])}
    for a, b, part in env.initial.edges:
        if a not in hubs or b not in hubs:
            continue
        rest = plane.keys() - part
        if not any(dist(plane[x], plane[y]) <= L + 1e-9 for x in part for y in rest if y not in scope.within2[x]):
            continue
        moved = env._moved(Move('stretch', a, b, STEP, part))
        if masked(scope, plane, moved, STRETCHED) or delta_terms(scope, plane, moved)[0] > 0:
            continue
        if all(dist(moved[x], plane[y]) > L + 1e-9 for x in part for y in rest if y not in scope.within2[x]):
            plane.update(moved)
            env._legal = None


def _space(env, scope, mol):
    """While two atoms, neither bonded nor geminal, are nearer than `SPACE`, up to `FIT` times: the flip or stretch
    parting most such pairs that adds no defect, breaks no stated cis/trans and leaves no atom off even.
    When labelled ring exits crowd each other, give labels extra room and allow a 15 degree turn at a cross."""
    from .edits import masked
    from .primitive import LONGEST
    from .relax import _ct_broken, _moved
    from .score import delta_terms

    rigid = frozenset().union(*env.initial.rigid) - env.initial.projected
    labels = {x for x in scope.atoms if mol.atom(x).atomic_symbol != 'C'}
    exits = {b for a, b, _ in env.initial.edges if b in labels and a in rigid and b not in rigid
             and (a, b) not in env.initial.faced}
    crowded_exits = any(y not in scope.within2[x] and dist(env.plane[x], env.plane[y]) < LABEL_SPACE
                        for x in exits for y in exits if x < y)
    radius = LABEL_SPACE if crowded_exits else SPACE

    def crowded(plane):
        g = Grid()
        for x in scope.atoms:
            g.add(x, plane[x])
        return {(x, y) for x in scope.atoms for y in g.atoms(plane[x], radius) if x < y and y not in scope.within2[x]
                and dist(plane[x], plane[y]) < (radius if x in labels and y in labels else SPACE)}
    for _ in range(FIT):
        pairs = crowded(env.plane)
        if not pairs:
            return
        trouble = {x for p in pairs for x in p}
        best = None
        for m in env._moves():
            if m.kind not in ('flip', 'stretch') or not m.part & trouble or trouble <= m.part:
                continue
            moved = env._moved(m)
            (px, py), (qx, qy) = env.plane[m.pivot], moved[m.other]
            if m.kind == 'stretch' and hypot(px - qx, py - qy) > STRETCHED + 1e-9 or \
                    masked(scope, env.plane, moved, LONGEST):
                continue
            new = {**env.plane, **moved}
            part = set(moved)
            if delta_terms(scope, env.plane, moved)[0] > 0 or \
                    _uneven(scope, new, part) > _uneven(scope, env.plane, part) or \
                    _ct_broken(mol, new, scope.frames, part) > _ct_broken(mol, env.plane, scope.frames, part):
                continue
            n = len(crowded(new))
            key = (n, KIND[m.kind], len(m.part), env.tie(m))
            if n < len(pairs) and (best is None or key < best[0]):
                best = (key, moved)
        if crowded_exits:
            for a, b, part in env.initial.edges:
                if b not in exits or b not in trouble or len(scope.adj[a]) != 4:
                    continue
                for angle in (-pi / 12, pi / 12):
                    moved = _moved(env.plane, part, a, b, (angle, 1))
                    new = {**env.plane, **moved}
                    if masked(scope, env.plane, moved, LONGEST) or delta_terms(scope, env.plane, moved)[0] > 0 or \
                            any(f(scope, new, {a}) > f(scope, env.plane, {a}) for f in (_cramped, _pinched, _uneven)):
                        continue
                    n = len(crowded(new))
                    key = (n, KIND['rotate'], len(part), (scope.rank[b], angle))
                    if n < len(pairs) and (best is None or key < best[0]):
                        best = (key, moved)
        if best is None:
            return
        env.plane.update(best[1])
        env._legal = None


def _nudge(env, scope, mol):
    """While a defect is left, up to `FIT` times: move the atom of the trouble, with its terminal neighbours, by
    whichever of `NUDGES`, or an end atom round its neighbour by whichever of 24 directions, removes most defects and
    breaks no stated cis/trans: a crowded cage atom pulled clear, but never an atom of a cage whose depth places a
    stereocentre's substituent, nor that substituent."""
    from .edits import masked
    from .primitive import LONGEST
    from .relax import _ct_broken, defect_atoms
    from .score import delta_terms
    for _ in range(FIT):
        if env.defects <= 0:
            return
        best = None
        faced = {v for bond in env.initial.faced for v in bond}
        faced |= {x for b in env.initial.rigid if b & faced for x in b}
        for x in sorted(defect_atoms(env.plane, scope.atoms, scope.bonds), key=scope.rank.__getitem__):
            if x in faced:                              # a cage its depth reads, and its faced substituents, stay
                continue
            part = [x] + [y for y in scope.adj[x] if len(scope.adj[y]) == 1]
            tries = [(hypot(dx, dy), {y: (env.plane[y][0] + dx, env.plane[y][1] + dy) for y in part})
                     for dx, dy in NUDGES]
            if len(scope.adj[x]) == 1:                  # an end atom also swings round its neighbour
                (ax, ay), = [env.plane[y] for y in scope.adj[x]]
                tries += [(L, {x: (ax + L * cos(k * pi / 12), ay + L * sin(k * pi / 12))}) for k in range(24)]
            for k, (far, moved) in enumerate(tries):
                if masked(scope, env.plane, moved, LONGEST):
                    continue
                d = delta_terms(scope, env.plane, moved)
                if d[0] >= 0 or _ct_broken(mol, {**env.plane, **moved}, scope.frames, set(moved)) > \
                        _ct_broken(mol, env.plane, scope.frames, set(moved)):
                    continue
                key = (d[0], far, scope.rank[x], k)
                if best is None or key < best[0]:
                    best = (key, moved, d)
        if best is None:
            return
        _, moved, d = best
        env.plane.update(moved)
        env.terms = tuple(a + b for a, b in zip(env.terms, d))
        env._legal = None


def _bent_exits(scope, plane, part):
    """Bonds from a ring atom of two ring bonds and one substituent to that substituent, an end in `part`, nearer
    than `EXIT` to one of the atom's ring bonds."""
    n = 0
    for x, y in scope.bonds:
        if frozenset((x, y)) in scope.ring_bonds or x not in part and y not in part:
            continue
        for r, s in ((x, y), (y, x)):
            ring = [z for z in scope.adj[r] if frozenset((r, z)) in scope.ring_bonds]
            if len(ring) != 2 or len(scope.adj[r]) != 3:       # a ring atom of one substituent
                continue
            u = atan2(plane[s][1] - plane[r][1], plane[s][0] - plane[r][0])
            n += sum(abs((u - atan2(plane[z][1] - plane[r][1], plane[z][0] - plane[r][0]) + pi) % (2 * pi) - pi) <
                     EXIT for z in ring)
    return n


def _squeezed(scope, plane, part):
    """Ring atoms of two ring bonds and two substituents, in `part` or bonded to it, whose substituents are nearer
    than a third of the exterior angle less `EVEN`: off the even slots, which split it in three."""
    n = 0
    for x in {z for y in part for z in (y, *scope.adj[y])}:
        ring = [y for y in scope.adj[x] if frozenset((x, y)) in scope.ring_bonds]
        exo = [y for y in scope.adj[x] if frozenset((x, y)) not in scope.ring_bonds]
        if len(ring) != 2 or len(exo) != 2:
            continue
        px, py = plane[x]
        u, v = (atan2(plane[y][1] - py, plane[y][0] - px) for y in ring)
        a, b = (atan2(plane[y][1] - py, plane[y][0] - px) for y in exo)
        inner = abs((u - v + pi) % (2 * pi) - pi)
        n += abs((a - b + pi) % (2 * pi) - pi) < (2 * pi - inner) / 3 - EVEN
    return n


def _inward(scope, plane, part, shaped):
    """Bonds from a ring atom, not in `shaped`, to a substituent, an end in `part`, `in_ring_angle` of the atom."""
    n = 0
    for x, y in scope.bonds:
        if frozenset((x, y)) in scope.ring_bonds or x not in part and y not in part:
            continue
        for r, s in ((x, y), (y, x)):
            if r not in shaped and in_ring_angle(scope, plane, r, atan2(plane[s][1] - plane[r][1],
                                                                        plane[s][0] - plane[r][0])):
                n += 1
    return n


def in_ring_angle(scope, plane, a, t):
    """True when the direction `t` from `a` lies inside the angle, below 180 degrees, of `a`'s two bonds in a ring
    of up to `TEMPLATE` atoms."""
    px, py = plane[a]
    for r in scope.rings:
        if a not in r or len(r) > TEMPLATE:
            continue
        i = r.index(a)
        u, v = (atan2(plane[z][1] - py, plane[z][0] - px) for z in (r[i - 1], r[(i + 1) % len(r)]))
        inner = (v - u) % (2 * pi)
        if inner > pi:                                  # the smaller angle, from u anticlockwise
            u, inner = v, 2 * pi - inner
        if 1e-6 < (t - u) % (2 * pi) < inner - 1e-6:
            return True
    return False


def _pinched(scope, plane, part, ring=True):
    """Atoms, in `part` or bonded to it, two of whose bonds are nearer than `PINCH`: of an acyclic atom of three or
    more bonds any two, of a ring atom, when `ring`, two substituents."""
    n = 0
    for x in {z for y in part for z in (y, *scope.adj[y])}:
        if len(scope.adj[x]) < 3:
            continue
        exo = [y for y in scope.adj[x] if frozenset((x, y)) not in scope.ring_bonds]
        if len(exo) < 2 or not ring and len(exo) < len(scope.adj[x]):
            continue
        px, py = plane[x]
        t = sorted(atan2(plane[y][1] - py, plane[y][0] - px) for y in exo)
        if len(exo) < len(scope.adj[x]):                # a ring atom: the gaps between its substituents alone
            gap = min(v - u for u, v in zip(t, t[1:]))
            gap = min(gap, 2 * pi - t[-1] + t[0]) if len(exo) > 2 else min(gap, 2 * pi - gap)
        else:
            gap = min(min(v - u for u, v in zip(t, t[1:])), 2 * pi - t[-1] + t[0])
        n += gap < PINCH
    return n


def _cramped(scope, plane, part=None):
    """Ring atoms, in `part` or bonded to it, or of the whole drawing, with a substituent's bond folded onto a ring
    bond, which neither `_pinched` nor `_squeezed`, both between substituents, counts: nearer than `PINCH` at an atom
    of two ring bonds and two substituents, whose exterior angle has a slot for each, nearer than `CRAMP` elsewhere."""
    n = 0
    for x in scope.atoms if part is None else {z for y in part for z in (y, *scope.adj[y])}:
        if len(scope.adj[x]) < 3:
            continue
        px, py = plane[x]
        t = sorted((atan2(plane[y][1] - py, plane[y][0] - px), frozenset((x, y)) in scope.ring_bonds)
                   for y in scope.adj[x])
        least = PINCH if len(t) == 4 and sum(r for _, r in t) == 2 else CRAMP
        n += any((v - u) % (2 * pi) < least and r != q for (u, r), (v, q) in zip(t, t[1:] + t[:1]))
    return n


def _uneven(scope, plane, part, gem=False):
    """Atoms, in `part` or bonded to it, `_off` even."""
    return sum(_off(scope, plane, x, gem) for x in {z for y in part for z in (y, *scope.adj[y])})


def _off(scope, plane, x, gem=False):
    """True when `x` is off even: an acyclic atom of two bonds, not linear, `EVEN` or more off 120 degrees; of n >= 3
    bonds a gap of which is `EVEN` or more below `360 / n`; a ring atom of one substituent that substituent `EVEN` or
    more off its bisector, and with `gem` of two a gap of its exterior angle twice `EVEN` off a third of it; never a
    metal, nor an atom of a shape's projection."""
    if x in scope.projected:                            # a 3D view's angles are the view's, not off even
        return False
    k = len(scope.adj[x])
    ring = sum(frozenset((x, y)) in scope.ring_bonds for y in scope.adj[x])
    if k < 2 or ring and (ring, k) not in ((2, 3), (2, 4) if gem else ((2, 3),)) or scope.mol.atom(x).is_metal:
        return False                                    # a metal keeps its own geometry
    px, py = plane[x]
    t = sorted(atan2(plane[y][1] - py, plane[y][0] - px) for y in scope.adj[x])
    gaps = [v - u for u, v in zip(t, t[1:])] + [2 * pi - t[-1] + t[0]]
    if ring and k == 4:                                 # two substituents: the exterior angle in three equal gaps
        bonds = sorted((atan2(plane[y][1] - py, plane[y][0] - px), frozenset((x, y)) in scope.ring_bonds)
                       for y in scope.adj[x])
        split = [((v - u) % (2 * pi), r and q) for (u, r), (v, q) in zip(bonds, bonds[1:] + bonds[:1])]
        inner = [g for g, both in split if both]
        if len(inner) != 1:                             # a substituent between the ring bonds: inside its ring
            return False
        third = (2 * pi - inner[0]) / 3
        return any(abs(g - third) > 2 * EVEN for g, both in split if not both)
    if ring:                                            # the two gaps beside the substituent equal
        y = next(y for y in scope.adj[x] if frozenset((x, y)) not in scope.ring_bonds)
        u = atan2(plane[y][1] - py, plane[y][0] - px)
        sides = [abs((u - atan2(plane[z][1] - py, plane[z][0] - px) + pi) % (2 * pi) - pi) for z in scope.adj[x]
                 if z != y]
        return abs(sides[0] - sides[1]) > 2 * EVEN
    if k == 2:                                          # a chain atom at 120, linear exempt
        return x not in scope.linear and abs(min(gaps) - 2 * pi / 3) > EVEN
    return min(gaps) < 2 * pi / k - EVEN


def _inside_rings(plane, rings):
    """The atoms inside a ring polygon they are not in, with that ring's atoms."""
    from .relax import _inside
    out = set()
    for r in rings:
        poly = [plane[x] for x in r]
        ring = set(r)
        found = {x for x in plane if x not in ring and _inside(plane[x], poly)}
        if found:
            out |= found | ring
    return out


def cascade_layout(mol, log=None):
    """`{atom: (x, y)}` for every atom of `mol`, mean bond near `L`."""
    from ...core import AutomorphismBudgetExceeded
    from .pose import GAP, SPAN, SPIRO, horizontal, lean, level, straight, upright
    from .primitive import Initial
    from .rings import ring_blocks
    if not len(mol):
        return {}
    rank = mol.canonical_order()
    blocks = ring_blocks(mol)
    try:
        orbit = mol.automorphism_orbits()
    except AutomorphismBudgetExceeded:
        orbit = None
    plane = {}
    x0 = 0.
    for c in sorted((set(c) for c in mol.connected_components), key=lambda c: min(rank[x] for x in c)):
        large = sum(mol.atom(x).atomic_symbol != 'H' for x in c) > LARGE
        if large:
            pts = _large(mol, c)
        else:
            initial = Initial(mol, c, rank)
            pts, judged = _fitted(initial)
            if initial.bent:                            # an exit turned to the most room: the fit may do without
                unbent = Initial(mol, c, rank, bend=False)
                other, weighed = _fitted(unbent)
                if weighed[:4] < judged[:4] and weighed[6] <= judged[6]:    # fewer atoms off even, no bond longer
                    initial, pts, judged = unbent, other, weighed
            if not initial.shaped and any(len(r) > TEMPLATE and r[0] in c for r in initial.scope.rings):
                if any(judged[0]):
                    pts = _retry_macrocycle(initial, pts, blocks, rank)
            if judged[6] and not initial.inherent and not any(judged[0]):
                _clear_tips(initial.scope, pts)
        if not large and not initial.upright:
            rings = [r for b, rs in blocks if b <= c for r in rs]
            level(pts)
            spiro = any(sum(x in r for r in rings) > 1 and sum(1 for y in mol.neighbors_of(x) if
                                                               any(x in r and y in r for r in rings)) == 4 for x in c)
            horizontal(pts, rings, SPIRO if spiro else SPAN)
            lean(pts, [r for b, rs in blocks if b <= c and all(sum(x in q for q in rs) <= 2 for x in b) for r in rs])
            if not rings:
                straight(mol, pts, rank)
            upright(mol, c, pts, orbit)
        if not large:
            _against(mol, c, pts)
        xs = [p[0] for p in pts.values()]
        ys = [p[1] for p in pts.values()]
        dx, dy = x0 - min(xs), -(min(ys) + max(ys)) / 2
        for a, (x, y) in pts.items():
            plane[a] = (x + dx, y + dy)
        x0 = max(xs) + dx + GAP
    return plane


def _clear_tips(scope, plane):
    """Turn stretched terminal exits clear of their neighbours, including at the final mean bond scale."""
    from .relax import _ct_broken
    tips = []
    for x in scope.atoms:
        if len(scope.adj[x]) == 1:
            a, = scope.adj[x]
            if a not in scope.projected and scope.mol.in_ring_of(a):
                dx, dy = plane[x][0] - plane[a][0], plane[x][1] - plane[a][1]
                if (d := hypot(dx, dy)) >= 1.2 * L:
                    tips.append((x, a, d, atan2(dy, dx)))
    if not tips:
        return
    total = fsum(hypot(plane[x][0] - plane[y][0], plane[x][1] - plane[y][1]) for x, y in scope.bonds)

    def clashes(points, length, x):
        k = min(1., L * len(scope.bonds) / length)
        scaled = {y: (u * k, v * k) for y, (u, v) in points.items()}
        return any(count_defects(scaled, scope.atoms, scope.bonds, {x}))

    for x, a, d, angle in tips:
        if not clashes(plane, total, x) and not any(len(r) > WRAP[1] and a in r for r in scope.rings):
            continue
        px, py = plane[a]
        for length in (L, d):
            for turn in (0, EVEN, -EVEN, 2 * EVEN, -2 * EVEN):
                q = px + length * cos(angle + turn), py + length * sin(angle + turn)
                if any(hypot(q[0] - u, q[1] - v) < SPACE for y, (u, v) in plane.items() if y != x):
                    continue
                trial = {**plane, x: q}
                if not clashes(trial, total + length - d, x) and not _ct_broken(scope.mol, trial, scope.frames, {x}):
                    plane[x] = q
                    total += length - d
                    break
            else:
                continue
            break


def _retry_macrocycle(initial, plane, blocks, rank):
    """Try the controller's stereo-aware ring variants when the fixed skeleton leaves a defect."""
    from .env import Env
    from .greedy import best_step, drive
    from .relax import _ct_broken
    from .search import relax_rings

    mol, scope = initial.mol, initial.scope
    atoms = set(scope.atoms)
    own = [block for block in blocks if block[0] <= atoms]
    env = drive(Env(mol, atoms, rank, own), best_step)
    other = dict(env.plane)
    relax_rings(mol, other, [r for _, rings in own for r in rings], rank)
    if _ct_broken(mol, other, scope.frames, atoms) or any(count_defects(other, scope.atoms, scope.bonds)):
        return plane
    return other


def _against(mol, atoms, pts):
    """Mirror the component's `pts` left to right, in place, when the stereocentres of a cage with a crossing read it
    against `cage.convention`: the mirror read with the depth turned round states the same configurations, its
    one-atom bridge in front."""
    from .cage import _units, cages, convention, sign
    sub = mol.substructure(atoms) if len(atoms) < len(mol) else mol
    found = cages(sub, pts)
    if not found:
        return
    units = _units(sub)
    if any(c.gaps and sign(sub, pts, c.z, units) != convention(sub, pts, c.z) for c in found):
        for a, (x, y) in pts.items():
            pts[a] = (-x, y)


def _large(mol, atoms):
    """`{atom: (x, y)}` of a component over `LARGE` heavy atoms, drawn by smiles-drawer and scaled to a mean bond of
    `L`: the fit's repair scores every move over the whole drawing at each step, so its cost grows with the square of
    the size and a 500-atom oligonucleotide takes many minutes."""
    from .molecule import _engine_layout
    sub = mol.substructure(atoms)
    plane = _engine_layout(sub, 'smilesdrawer')
    bonds = [hypot(plane[b.n][0] - plane[b.m][0], plane[b.n][1] - plane[b.m][1]) for b in sub.bonds()]
    k = L * len(bonds) / (sum(bonds) or 1.)
    return {x: (k * plane[x][0], k * plane[x][1]) for x in atoms}


def covered(mol):
    """True when every ring system of `mol` is in the cascade's frozen domain, a crown among them."""
    from .rings import ring_blocks
    for atoms, rings in ring_blocks(mol):
        if max(map(len, rings)) > TEMPLATE and _circle(mol, atoms, rings, mol.canonical_order()) is not None:
            continue                                    # a crown
        if len(rings) == 1:
            if len(rings[0]) > TEMPLATE:
                return False
        elif shape(mol, atoms) is None and (max(map(len, rings)) > TEMPLATE or any(
                len(set(a) & set(b)) not in (0, 2) for i, a in enumerate(rings) for b in rings[:i])):
            return False
    return True
