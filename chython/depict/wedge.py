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
"""Stereo-bond geometry: solid wedge, hashed wedge, either-bond, and the function that draws
whichever ones the arena stores.

``bond.wedges='stored'`` (the default) honours a stored wedge, but only in the plane it describes;
a centre with no stored wedge is chosen for by ``core.wedge.wedges_for_write``, and
``'recompute'`` discards the stored wedges and chooses for every centre.
"""
from math import ceil, floor, hypot

from ..core import (WEDGE_DOWN, WEDGE_EITHER, WEDGE_NONE, WEDGE_UP, LogRecord,
                    SU_ALLENE, SU_CIS_TRANS, SU_TETRA)
# `_Planar` is `core.wedge`'s proxy for asking a parity function about a layout the molecule does not
# store, which is exactly what a renderer needs; deriving the sign here would be a second copy of the
# convention `core/wedge.py` owns.
from ..core.wedge import _Planar, allene_parity, cis_trans_frame, cis_trans_parity, \
    tetrahedral_parity, wedges_for_write
from .bonds import has_ink, junction_lines, trim_ink, trim_per_end
from .scene import Box, Path, close, curve, line, move, polyline
from .style import DepictStyle


__all__ = ['either_bond', 'hashed_wedge', 'solid_wedge', 'wedge_outline', 'wedge_paths']


Point = tuple[float, float]
Segment = tuple

# Below this a bond has no derivable direction, in molecule units.  Same threshold as bonds.py.
_MIN_LENGTH = 1e-9


def wedge_outline(narrow: Point, wide: Point, width: float, bonds: tuple[Segment, ...] = (),
                  stroke: float = 0.) -> tuple[Point, ...]:
    """A wedge's outline: point at ``narrow``, base of ``width`` centred at ``wide``.

    ``bonds`` are the strokes the wide atom's other bonds draw from the junction, each a ``(start, end)``
    pair, given only where that atom carries no ink (`bonds.junction_lines`).  Each side edge runs on past
    ``wide`` to the first stroke it meets, and the base folds back through ``wide``: an arrow tail that
    closes on the junction instead of a flat base standing proud of it.  A side meeting no stroke within
    ``_JOIN_REACH`` half-widths is cut parallel to the stroke the other side met, ``stroke / 2`` beyond that
    stroke's start, so the cut is tangent to its round cap.  Neither side meeting one leaves the triangle.

    ``(narrow, left, right)`` for the triangle; ``(narrow, left, base, right)`` for a joined base.  Where a
    joined stroke is one line of a straddled bond, the base runs from that line's start across to its
    partner's instead of through ``wide``, squaring off the end of the bond's gap.
    """
    dx, dy = wide[0] - narrow[0], wide[1] - narrow[1]
    length = hypot(dx, dy)
    ux, uy = dx / length, dy / length
    # perpendicular unit vector (90° counter-clockwise)
    px, py = -uy, ux
    hw = width / 2.
    left_corner = wide[0] + px * hw, wide[1] + py * hw
    right_corner = wide[0] - px * hw, wide[1] - py * hw
    left = _join_corner(narrow, left_corner, bonds, hw)
    right = _join_corner(narrow, right_corner, bonds, hw)
    if left is None and right is None:
        return narrow, left_corner, right_corner
    # one side met a stroke and the other none: the bare side is cut along that stroke's bond, so the base is
    # one straight miter rather than a corner left standing beside the joined one.  A straddled bond is cut
    # along its outermost line, so the miter closes that line's end too.
    if left is None or right is None:
        joined, bare_corner = (right, left_corner) if left is None else (left, right_corner)
        partner = _partner(joined[1], bonds, width)
        cut, base = _miter_corner(narrow, wide, bare_corner, partner or joined[1], stroke)
        near = _back_to(joined[1][0], wide) if partner else ()
        if left is None:
            return narrow, cut[0], base, *near, right[0]
        return narrow, left[0], *near, base, cut[0]
    # a stroke starting off `wide` is a straddled bond's line: the base follows it back to its start and runs
    # straight across to its partner's, which squares off the end of that bond's gap
    left_partner, right_partner = _partner(left[1], bonds, width), _partner(right[1], bonds, width)
    left_run = _gap_end(left[1], left_partner, wide, stroke)[::-1] if left_partner else _back_to(left[1][0], wide)
    right_run = _gap_end(right[1], right_partner, wide, stroke) if right_partner else _back_to(right[1][0], wide)
    middle = () if left_partner or right_partner else (wide,)
    return (narrow, left[0], *left_run, *middle, *right_run, right[0])


def _gap_end(near: Segment, far: Segment, wide: Point, stroke: float) -> tuple[Point, ...]:
    """The end of a straddled bond's gap, walked from the ``far`` line's start to the ``near`` line.

    Square across the bond, ``stroke / 2`` beyond ``wide``, so the round cap a neighbour bond ends with at
    ``wide`` lies inside the wedge rather than in the gap.  The far line's start is kept where it lies
    behind that, the corner where it meets the bond on the other side.
    """
    (sx, sy), (qx, qy) = near
    span = hypot(qx - sx, qy - sy)
    dx, dy = (qx - sx) / span, (qy - sy) / span
    reach = stroke / 2.

    def across(start):
        ahead = (start[0] - wide[0]) * dx + (start[1] - wide[1]) * dy
        return start[0] + (reach - ahead) * dx, start[1] + (reach - ahead) * dy

    far_start = far[0]
    behind = (far_start[0] - wide[0]) * dx + (far_start[1] - wide[1]) * dy < reach
    return (*((far_start,) if behind else ()), across(far_start), across(near[0]))


def _partner(bond: Segment, bonds, width: float) -> Segment | None:
    """The line of ``bond``'s own bond farthest from it: parallel, at most ``2 width`` off it, overlapping it.

    A partner's start may have moved along its line to meet a neighbour (`bonds.junction_lines`), so the
    test is the distance between the lines, not between their starts.
    """
    (sx, sy), (qx, qy) = bond
    span = hypot(qx - sx, qy - sy)
    dx, dy = (qx - sx) / span, (qy - sy) / span
    best, far = None, 0.
    for other in bonds:
        if other is bond:
            continue
        (ax, ay), (bx, by) = other
        other_span = hypot(bx - ax, by - ay)
        if other_span < _MIN_LENGTH:
            continue
        parallel = (dx * (by - ay) - dy * (bx - ax)) / other_span      # rounded coordinates: not exactly 0
        offset = abs(dx * (ay - sy) - dy * (ax - sx))
        along = dx * (ax - sx) + dy * (ay - sy)
        if abs(parallel) < 1e-3 and _MIN_LENGTH < offset <= 2. * width and abs(along) < span and offset > far:
            best, far = other, offset
    return best


def _back_to(start: Point, wide: Point) -> tuple[Point, ...]:
    """``(start,)`` for a stroke starting off ``wide``, ``()`` for one starting on it."""
    return (start,) if hypot(start[0] - wide[0], start[1] - wide[1]) > _MIN_LENGTH else ()


def solid_wedge(narrow: Point, wide: Point, width: float, bonds: tuple[Segment, ...] = (),
                stroke: float = 0.) -> tuple[Segment, ...]:
    """`wedge_outline` filled: M (the point), L per further outline vertex, Z.  Filled, not stroked."""
    first, *rest = wedge_outline(narrow, wide, width, bonds, stroke)
    return move(*first), *(line(*v) for v in rest), close()


# How far along a neighbour stroke a wedge's corner may move, in half-widths of the wedge.  Past it the
# stroke is near-collinear with the wedge and the corner would become a spike.
_JOIN_REACH = 3.


def _edge_meets(narrow: Point, origin: Point, corner: Point, direction: Point) -> tuple[float, float] | None:
    """``(t, u)`` where the edge line ``narrow + t (corner - narrow)`` meets ``origin + u direction``."""
    dx, dy = corner[0] - narrow[0], corner[1] - narrow[1]
    rx, ry = origin[0] - narrow[0], origin[1] - narrow[1]
    ex, ey = direction
    denominator = dx * ey - dy * ex
    if abs(denominator) < _MIN_LENGTH:
        return None
    return (rx * ey - ry * ex) / denominator, (rx * dy - ry * dx) / denominator


def _edge_point(narrow: Point, corner: Point, t: float) -> Point:
    return narrow[0] + t * (corner[0] - narrow[0]), narrow[1] + t * (corner[1] - narrow[1])


def _join_corner(narrow: Point, corner: Point, bonds, hw: float) -> tuple[Point, Segment] | None:
    """The edge ``narrow``-``corner``, run on or cut back to the first stroke it meets.

    ``(point, stroke)``, or ``None`` where none is met within reach.  1 on the edge is the plain corner; a
    stroke met before it -- a bond leaning back toward the wedge, a straddled double bond's near line --
    cuts the edge short rather than letting it pass over that stroke.  ``u`` runs along the stroke from its
    start.
    """
    best_t, best = None, None
    for start, end in bonds:
        ex, ey = end[0] - start[0], end[1] - start[1]
        span = hypot(ex, ey)
        if span < _MIN_LENGTH:
            continue
        meet = _edge_meets(narrow, start, corner, (ex / span, ey / span))
        if meet is None:
            continue
        t, u = meet
        if t <= 0. or u < 0. or u > min(_JOIN_REACH * hw, span / 2.):
            continue
        if best_t is None or t < best_t:
            best_t, best = t, (_edge_point(narrow, corner, t), (start, end))
    return best


def _miter_corner(narrow: Point, wide: Point, corner: Point, bond: Segment,
                  stroke: float) -> tuple[tuple[Point, Segment], Point]:
    """The edge ``narrow``-``corner`` cut parallel to ``bond``, ``stroke / 2`` beyond its start.

    ``((cut corner, bond), base vertex)``.  The joined side's stroke is met past the base, so the edge always
    crosses the parallel line; ``corner`` is kept should rounding say otherwise.
    """
    (sx, sy), (qx, qy) = bond
    span = hypot(qx - sx, qy - sy)
    ex, ey = (qx - sx) / span, (qy - sy) / span
    nx, ny = -ey, ex                      # the normal pointing away from the narrow end
    if nx * (wide[0] - narrow[0]) + ny * (wide[1] - narrow[1]) < 0.:
        nx, ny = -nx, -ny
    shift = stroke / 2.
    base = sx + nx * shift, sy + ny * shift
    meet = _edge_meets(narrow, base, corner, (ex, ey))
    cut = corner if meet is None or meet[0] <= 0. else _edge_point(narrow, corner, meet[0])
    return (cut, bond), base


def hashed_wedge(narrow: Point, wide: Point, width: float, step: float, bonds: tuple[Segment, ...] = (),
                 stroke: float = 0.) -> list[tuple[Segment, ...]]:
    """Rungs that widen from ``narrow`` toward ``wide``, spaced ``step`` apart.

    Rungs sit at ``i * step`` for i = 1 .. floor(length/step), so no rung falls at the point.
    A rung of zero width at the narrow end is an invisible line and leaves an ugly gap there.
    Each rung is a two-segment tuple: (M point_a, L point_b).  With ``bonds`` a rung is clipped to
    `wedge_outline`, so the rungs at a mitred or cut-short end stop at the cut; no rung is added past
    ``wide``, where an arrow tail's notch would leave only stubs.
    """
    dx, dy = wide[0] - narrow[0], wide[1] - narrow[1]
    length = hypot(dx, dy)
    ux, uy = dx / length, dy / length
    px, py = -uy, ux
    outline = wedge_outline(narrow, wide, width, bonds, stroke) if bonds else None
    if outline is not None and len(outline) == 3:
        outline = None                       # the plain triangle: every rung already lies inside it
    n = int(floor(length / step))
    rungs = []
    for i in range(1, n + 1):
        t = i * step
        cx = narrow[0] + t * ux
        cy = narrow[1] + t * uy
        hw = (t / length) * (width / 2.)
        a, b = (cx + px * hw, cy + py * hw), (cx - px * hw, cy - py * hw)
        if outline is not None:
            a, b = _clip_rung((cx, cy), a, outline), _clip_rung((cx, cy), b, outline)
            if hypot(a[0] - b[0], a[1] - b[1]) < _MIN_LENGTH:
                continue                     # a zero-length rung is a dot, which reads as a radical
        rungs.append((move(*a), line(*b)))
    return rungs


def _clip_rung(centre: Point, end: Point, outline: tuple[Point, ...]) -> Point:
    """The half-rung ``centre``-``end`` clipped to the polygon ``outline``, from ``centre`` outward.

    The last rung's centre can sit on the outline itself (at ``wide``), so a crossing at the centre is no
    clip; the stretch up to the first crossing past it is kept if it lies inside, and is empty otherwise.
    """
    rx, ry = end[0] - centre[0], end[1] - centre[1]
    first = 1.
    for (ax, ay), (bx, by) in zip(outline, outline[1:] + outline[:1]):
        sx, sy = bx - ax, by - ay
        denominator = rx * sy - ry * sx
        if abs(denominator) < _MIN_LENGTH:
            continue
        qx, qy = ax - centre[0], ay - centre[1]
        t = (qx * sy - qy * sx) / denominator
        u = (qx * ry - qy * rx) / denominator
        if 1e-9 < t < first and 0. <= u <= 1.:
            first = t
    mid = centre[0] + first / 2. * rx, centre[1] + first / 2. * ry
    if not _inside(mid, outline):
        return centre
    return centre[0] + first * rx, centre[1] + first * ry


def _inside(point: Point, polygon: tuple[Point, ...]) -> bool:
    """Even-odd point-in-polygon."""
    x, y = point
    inside = False
    for (ax, ay), (bx, by) in zip(polygon, polygon[1:] + polygon[:1]):
        if (ay > y) != (by > y) and x < ax + (y - ay) * (bx - ax) / (by - ay):
            inside = not inside
    return inside


def either_bond(p: Point, q: Point, amplitude: float,
                period: float) -> tuple[Segment, ...]:
    """A smooth wavy bond: ``ceil(length/period)`` cubic Bezier segments of alternating sign.

    Each cubic covers ``length/n`` along the bond axis, with handles at ``period/6`` from each
    end -- the handle ratio that makes a sine-like wave.  Starts and ends on the bond axis.
    """
    dx, dy = q[0] - p[0], q[1] - p[1]
    length = hypot(dx, dy)
    ux, uy = dx / length, dy / length
    px, py = -uy, ux
    n = ceil(length / period)
    seg_len = length / n
    handle = period / 6.
    segs: list[Segment] = [move(*p)]
    for i in range(n):
        sign = 1. if i % 2 == 0 else -1.
        t0 = i * seg_len
        t1 = (i + 1) * seg_len
        # start and end on the bond axis; handles offset perpendicular
        x0, y0 = p[0] + t0 * ux, p[1] + t0 * uy
        x1, y1 = p[0] + t1 * ux, p[1] + t1 * uy
        # control points: offset by amplitude in the perpendicular direction
        h1x = x0 + handle * ux + sign * amplitude * px
        h1y = y0 + handle * uy + sign * amplitude * py
        h2x = x1 - handle * ux + sign * amplitude * px
        h2y = y1 - handle * uy + sign * amplitude * py
        segs.append(curve(h1x, h1y, h2x, h2y, x1, y1))
    # ensure the last point is exactly q (floating-point safety)
    last = list(segs[-1])
    last[-2], last[-1] = q[0], q[1]
    segs[-1] = tuple(last)
    return tuple(segs)


def _wedge_trim(p_narrow: Point, p_wide: Point, box_narrow: Box, box_wide: Box,
                trim_clearance: float) -> tuple[Point, Point] | None:
    """Trim a wedge's segment: narrow end to the label edge (clearance 0), wide end with clearance.

    The narrow end is the atom the configuration belongs to, so its point must touch that atom -- or its
    label box edge -- with no extra clearance; a floating tip leaves the reader guessing which atom the
    wedge belongs to.  The wide end follows the ink-conditional rule.
    """
    return trim_per_end(p_narrow, p_wide, box_narrow, box_wide,
                        0., trim_clearance if has_ink(box_wide) else 0.)


def _bond_key(n: int, m: int) -> tuple[int, int]:
    """Low-first bond key -- the same convention as ``bonds.py`` so ``skip=`` works."""
    return (n, m) if n < m else (m, n)


def _covers(unit, drawn) -> bool:
    """Does any wedge in `drawn` state this unit's configuration?  `drawn` is ``[(narrow, wide), ...]``.

    Coverage is per kind, and an allene is not covered through its anchor.

    * **Tetrahedral.**  ``narrow == anchor``, and nothing looser: a wedge whose narrow end is elsewhere
      says nothing about this centre, however close it lies.
    * **Allene.**  The anchor is the centre of the cumulene chain, every bond on it is double, and no
      notation wedges a double bond -- so the chooser puts the wedge on a bond from a chain terminal to
      one of the unit's own ``refs``, where the end the unit names is the *wide* one.
    """
    if unit['kind'] == SU_TETRA:
        return any(narrow == unit['anchor'] for narrow, _ in drawn)
    refs = {r for r in unit['refs'] if r is not None}
    return any(wide in refs and narrow not in refs for narrow, wide in drawn)


def _stored_for_plane(mol, plane, stored, units, log):
    """`stored` minus the wedges of every centre whose stored codes state the wrong configuration here.

    A wedge code renders a configuration in one plane, so a stored wedge drawn into a plane it does not
    describe is a picture of the enantiomer.  This only drops; `new_for_unchosen` then covers the freed
    centre with the chooser's answer, correct for this plane by construction.

    Parity 0 and ``WEDGE_EITHER`` are left alone -- neither states a configuration a plane could
    contradict.  The drop is keyed by ``(narrow, wide)`` pairs and not by narrow alone: an allene's
    narrow end may legitimately carry another centre's wedge on a different bond.
    """
    if not stored:
        return stored
    probe_table = {(n, w): c for n, w, c in stored}

    def probe(a, b):
        return probe_table.get((a, b), WEDGE_NONE)

    planar = _Planar(mol, plane)
    dropped: set[tuple[int, int]] = set()
    for unit in sorted(units, key=lambda u: u['anchor']):
        anchor = unit['anchor']
        if unit['kind'] == SU_TETRA:
            codes = [c for (n, _), c in probe_table.items() if n == anchor]
            if not codes or WEDGE_EITHER in codes:
                continue
            target = mol.parity_of(anchor)
            if not target:
                continue
            read = tetrahedral_parity(planar, unit, None, probe)
            if read == target:
                continue
            dropped.update((n, w) for (n, w) in probe_table if n == anchor)
            if log is not None:
                log.append(LogRecord(
                    'depict:rewedged', (anchor,),
                    f'atom {anchor}: the stored wedge states parity {read} in this layout where the '
                    f'arena holds {target}; redrawn from the chosen wedge rather than asserting the '
                    f'opposite configuration. The wedge was drawn for another layout, not the molecule'))
        elif unit['kind'] == SU_ALLENE:
            refs = {r for r in unit['refs'] if r is not None}
            own = [(n, w, c) for n, w, c in stored if w in refs and n not in refs]
            if not own or WEDGE_EITHER in (c for _, _, c in own):
                continue
            target = mol.parity_of(anchor)
            if not target:
                continue
            read = allene_parity(planar, unit, None, probe)
            if read == target:
                continue
            dropped.update((n, w) for n, w, _ in own)
            if log is not None:
                log.append(LogRecord(
                    'depict:rewedged', (anchor,),
                    f'atom {anchor}: the stored wedge states parity {read} in this layout where the '
                    f'arena holds {target}; redrawn from the chosen wedge rather than asserting the '
                    f'opposite configuration. The wedge was drawn for another layout, not the molecule'))
    if not dropped:
        return stored
    return [(n, w, c) for n, w, c in stored if (n, w) not in dropped]


def _stroke_path(subpaths, width: float, colour: str, bond_style) -> Path:
    """A stroked path with cap/join from the style."""
    return Path(subpaths, stroke=colour, width=width, cap=bond_style.cap,
                join=bond_style.join, miter_limit=bond_style.miter_limit)


def wedge_paths(mol, plane, boxes, style: DepictStyle, *, shown=frozenset(), avoid=frozenset(),
                log=None) -> tuple[list[Path], set[tuple[int, int]]]:
    """All stereo-bond paths for ``mol`` at ``plane``, and the bond keys they claimed.

    Returns ``(paths, claimed)``, ``claimed`` being ``(low_id, high_id)`` pairs.  The caller passes it as
    ``bond_paths(skip=...)`` so a wedge bond is not also drawn as a plain line underneath.

    Under ``'stored'``, a stored wedge is kept only where its centre reads back as the parity the arena
    holds in this plane (``depict:rewedged`` otherwise), and ``wedges_for_write`` fills the rest; under
    ``'recompute'`` the stored wedges are discarded.  A configured unit left uncovered logs
    ``depict:unwedged``; a cis/trans unit the plane disagrees with is drawn crossed and logged
    ``depict:crossed``, or ``depict:crossed-contradiction`` where the layout states the opposite, which
    is the actionable one.  ``plane`` reaches ``wedges_for_write`` explicitly, so the chooser answers for
    this layout and not for whatever coordinates the molecule stores.  ``shown`` names stereocentres the
    drawing's geometry already states -- a perspective cage's, read in depth -- which take no wedge; ``avoid``
    bonds no wedge may sit on, a routed cross-link's.
    """
    bond_style = style.bond
    claimed: set[tuple[int, int]] = set()
    paths: list[Path] = []

    # the whole units are kept, not just their anchors: which atom a wedge has to touch to cover a unit
    # depends on the unit's kind -- see `_covers`
    all_units = mol.stereo_units()
    wedged_units = [u for u in all_units
                    if u['kind'] in (SU_TETRA, SU_ALLENE) and mol.parity_of(u['anchor']) != 0]
    cistrans_units = [u for u in all_units
                      if u['kind'] == SU_CIS_TRANS and mol.parity_of(u['anchor']) != 0]

    if bond_style.wedges == 'recompute':
        chosen, _ = wedges_for_write(mol, plane=plane, avoid=avoid)
        wedge_list = chosen
    else:  # 'stored'
        stored = [w for w in _stored_for_plane(mol, plane, list(mol.wedges()), wedged_units, log)
                  if _bond_key(w[0], w[1]) not in avoid]
        stored_centres = {narrow for narrow, wide, code in stored}
        # "a bond carries at most one wedge" holds only within one `wedges_for_write` call -- the chooser
        # is never told what is already stored -- so a chosen wedge whose narrow atom is unstored can
        # still land on a bond a stored wedge occupies from the other end.  Exclude by bond as well as by
        # centre; the centre then reports `depict:unwedged`, which is true of the resulting picture.
        stored_bonds = {_bond_key(n, w) for n, w, _ in stored}
        # wedges_for_write always chooses when plane= is given: the stored shortcut is bypassed
        chosen, _ = wedges_for_write(mol, plane=plane, avoid=avoid)
        new_for_unchosen = [(n, w, c) for n, w, c in chosen
                            if n not in stored_centres and _bond_key(n, w) not in stored_bonds]
        wedge_list = stored + new_for_unchosen

    drawn: list[tuple[int, int]] = []
    # every bond a wedge may claim: `bond_paths` leaves them to the wedge, so a junction must too
    wedge_bonds = frozenset(_bond_key(n, w) for n, w, _ in wedge_list if n not in shown)
    for narrow, wide, code in wedge_list:
        if narrow in shown:
            continue
        p_narrow = plane[narrow]
        p_wide = plane[wide]
        box_narrow = boxes[narrow].box
        box_wide = boxes[wide].box

        segment = _wedge_trim(p_narrow, p_wide, box_narrow, box_wide, bond_style.trim)
        if segment is None:
            continue
        p_n, p_w = segment
        key = _bond_key(narrow, wide)

        # a labelled wide end is trimmed clear of its label and has no junction to close on
        joins = () if code == WEDGE_EITHER or has_ink(box_wide) else \
            junction_lines(mol, plane, boxes, wide, narrow, style, skip=wedge_bonds)
        if code == WEDGE_UP:
            segs = solid_wedge(p_n, p_w, bond_style.wedge_width, joins, bond_style.width)
            path = Path([segs], fill=bond_style.colour)
        elif code == WEDGE_DOWN:
            # a rung carries the bonds' own cap, which already reaches the stroke's edge: no shift
            rungs = hashed_wedge(p_n, p_w, bond_style.wedge_width, bond_style.hash_step, joins)
            if not rungs:
                continue
            path = _stroke_path(rungs, bond_style.width, bond_style.colour, bond_style)
        elif code == WEDGE_EITHER:
            wave = either_bond(p_n, p_w, bond_style.either_amplitude, bond_style.either_period)
            path = _stroke_path([wave], bond_style.width, bond_style.colour, bond_style)
        else:
            continue

        paths.append(path)
        claimed.add(key)
        drawn.append((narrow, wide))

    # configured units no drawn wedge covers
    for unit in sorted(wedged_units, key=lambda u: u['anchor']):
        if unit['anchor'] not in shown and not _covers(unit, drawn):
            if log is not None:
                log.append(LogRecord('depict:unwedged', (unit['anchor'],),
                                     f'atom {unit["anchor"]}: no wedge could be drawn for this '
                                     f'stereocentre'))

    # crossed double bonds for cis/trans units the plane does not agree with
    if cistrans_units:
        for unit in cistrans_units:
            anchor = unit['anchor']
            # the test is agreement, not readability: a plain double bond asserts whatever geometry the
            # plane draws, so a layout reading back as cis for a trans molecule draws the wrong compound.
            # Parity 0 never equals a configured parity, so this subsumes the unrepresentable case.  The
            # crossed bond commits to neither, which is the least a picture can assert.
            read = cis_trans_parity(mol, unit, plane=plane)
            stored = mol.parity_of(anchor)
            if read == stored:
                continue
            # the partner is `cis_trans_frame`'s third slot -- the same expression the parity was measured
            # over, so the bond drawn crossed cannot differ from the bond the parity was read on
            frame = cis_trans_frame(mol, unit)
            if frame is None:
                continue   # no frame is also what `cis_trans_parity` returned 0 for
            partner = frame[2]
            if log is not None:
                # two rule ids: an unrepresentable layout is a property of the molecule and the caller can
                # do nothing about it, while a contradicted one means somebody's layout is wrong
                if read == 0:
                    log.append(LogRecord(
                        'depict:crossed', (anchor, partner),
                        f'bond {anchor}-{partner}: this layout cannot represent the stored cis/trans '
                        f'configuration (collinear or degenerate); drawn crossed'))
                else:
                    log.append(LogRecord(
                        'depict:crossed-contradiction', (anchor, partner),
                        f'bond {anchor}-{partner}: this layout draws parity {read} where the arena '
                        f'holds {stored}; drawn crossed rather than asserting the opposite geometry. '
                        f'The layout is wrong, not the molecule'))
            p0, p1 = plane[anchor], plane[partner]
            box_p, box_q = boxes[anchor].box, boxes[partner].box
            # trimmed the same way a plain double bond would be
            axis = trim_ink(p0, p1, box_p, box_q, bond_style.trim, log=log,
                            atoms=(anchor, partner) if anchor < partner else (partner, anchor))
            if axis is None:
                continue
            (ax, ay), (bx, by) = axis
            ldx, ldy = bx - ax, by - ay
            axis_len = hypot(ldx, ldy)
            if axis_len < _MIN_LENGTH:
                continue
            ux, uy = ldx / axis_len, ldy / axis_len
            px_v, py_v = -uy, ux
            half_space = bond_style.spacing / 2.
            # same geometry as an acyclic double bond
            straddle = [
                polyline([(ax + px_v * half_space, ay + py_v * half_space),
                          (bx + px_v * half_space, by + py_v * half_space)]),
                polyline([(ax - px_v * half_space, ay - py_v * half_space),
                          (bx - px_v * half_space, by - py_v * half_space)]),
            ]
            paths.append(_stroke_path(straddle, bond_style.width, bond_style.colour, bond_style))
            # X at the midpoint, arms at 45° to the bond axis, each tip wedge_width/2 from the centre in
            # both the unit and perpendicular directions
            mx, my = (ax + bx) / 2., (ay + by) / 2.
            hw = bond_style.wedge_width / 2.
            x_arms = [
                polyline([(mx - ux * hw - px_v * hw, my - uy * hw - py_v * hw),
                          (mx + ux * hw + px_v * hw, my + uy * hw + py_v * hw)]),
                polyline([(mx + ux * hw - px_v * hw, my + uy * hw - py_v * hw),
                          (mx - ux * hw + px_v * hw, my - uy * hw + py_v * hw)]),
            ]
            paths.append(_stroke_path(x_arms, bond_style.width, bond_style.colour, bond_style))
            claimed.add(_bond_key(anchor, partner))

    return paths, claimed
