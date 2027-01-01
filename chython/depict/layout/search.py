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
"""Greedy molecule layout and beam search over peptide backbone pins."""
from ...core import AutomorphismBudgetExceeded, LogRecord
from .env import Env
from .greedy import drive
from .pose import GAP, horizontal, level, straight, upright
from .relax import fair, regularize, seat, wheels
from .rings import ring_blocks
from .score import open_closures


__all__ = ['controller_layout', 'peptide_search']

BEAM = 4
STEPS = 16


def relax_rings(mol, pts, rings, rank):
    """Apply the controller's ring repairs to a component in place."""
    regularize(mol, pts, rings, rank)
    wheels(mol, pts, rings, rank)
    fair(mol, pts, rings, rank)
    seat(mol, pts, rings, rank)


def controller_layout(mol, log=None, stats=None, *, choose):
    """`{atom: (x, y)}` for every atom of `mol`, mean bond near `L`; `stats`, a list, gets one dict per component.
    The callback `choose(env, steps)` drives each component through an `Env`. Set `choose.everywhere` to offer edits
    on every atom or `choose.primitive` to use `PrimitiveEnv` without relaxation or reorientation."""
    if not len(mol):
        return {}
    rank = mol.canonical_order()
    blocks = ring_blocks(mol)
    comps = sorted((set(c) for c in mol.connected_components), key=lambda c: min(rank[x] for x in c))
    try:
        orbit = mol.automorphism_orbits()
    except AutomorphismBudgetExceeded:
        orbit = None
    plane = {}
    x0 = 0.
    for c in comps:
        own = [b for b in blocks if b[0] <= c]
        st = {}
        if getattr(choose, 'primitive', False):         # the tree start and primitive steps, no post-step
            from .primitive import Initial
            env = drive(Initial(mol, c, rank).env(), choose)
            st.update(atoms=len(c), systems=len(own), moves=env.steps, budget=env.steps >= env.cap, candidates=[],
                      undrawn=0)
            pts = dict(env.plane)
            xs = [p[0] for p in pts.values()]
            ys = [p[1] for p in pts.values()]
            dx = x0 - min(xs)
            dy = -(min(ys) + max(ys)) / 2
            for a, (x, y) in pts.items():
                plane[a] = (x + dx, y + dy)
            x0 = max(xs) + dx + GAP
            if stats is not None:
                stats.append(st)
            continue
        env = drive(Env(mol, c, rank, own, everywhere=getattr(choose, 'everywhere', False)), choose)
        scope, pts = env.scope, dict(env.plane)
        st.update(atoms=len(c), systems=len(own), moves=env.steps, budget=env.steps >= env.cap,
                  candidates=[], undrawn=sum(d == -2 for d in env.drawn))
        rings = [r for _, rs in own for r in rs]
        relax_rings(mol, pts, rings, rank)
        level(pts)
        horizontal(pts, rings)
        if not own:
            straight(mol, pts, rank)
        upright(mol, c, pts, orbit)
        order = tuple(sorted(c, key=rank.__getitem__))
        if log is not None:
            if st['budget']:
                log.append(LogRecord('depict:budget', order, 'the controller stopped at its move budget'))
            if gone := open_closures(scope, pts):
                atoms = tuple(sorted({x for b in gone for x in b}, key=rank.__getitem__))
                log.append(LogRecord('depict:open-ring', atoms, 'a ring closure bond is drawn off L'))
        if stats is not None:
            stats.append(st)
        xs = [p[0] for p in pts.values()]
        ys = [p[1] for p in pts.values()]
        dx = x0 - min(xs)
        dy = -(min(ys) + max(ys)) / 2
        for a, (x, y) in pts.items():
            plane[a] = (x + dx, y + dy)
        x0 = max(xs) + dx + GAP
    return plane


def _peptide_score(ctx, inv):
    """`(plane, rank key)` of the backbone with the inverted vertices `inv`, or `(None, None)` when it fits no slot:
    collisions and broken backbone rings, then lost links (teleports), then stretch, then height in half-bonds, then
    inverted vertices and vertices off their ring's side."""
    from .peptide import L as PL, draw, frame
    plane, (bad, lost, stretch) = draw(ctx, inv)
    if plane is None:
        return None, None
    differ, same = frame(ctx)[:2]
    ys = [plane[x][1] for x in ctx.peptide.backbone]
    height = round((max(ys) - min(ys)) / (PL / 2))
    broken = sum((a in inv) == (b in inv) for a, b in differ)
    off = sum((a in inv) != (b in inv) for a, b in same)
    return plane, (bad + broken, lost, round(stretch, 9), height, len(inv) + off)


def _pin_moves(ctx, pins, relax, inv, near):
    """The search's moves from `(pins, relax)`: a step or a kept vertex near each stretched anchor in `near`, each
    cross-link's two hosts pinned to one side, then the other, each `same` pair the solve holds let go, and all of
    them at once."""
    from .peptide import frame, hosts, side
    n = len(ctx.peptide.backbone)
    out = []
    for v in sorted(near):
        for j in sorted(range(max(1, v - 3), min(n - 2, v + 3) + 1), key=lambda j: (abs(j - v), j)):
            if j + 1 <= n - 2:
                out.append(({**pins, j: True, j + 1: True}, relax))
            out.append(({**pins, j: False}, relax))
            if j == n - 2:
                out.append(({**pins, j: True}, relax))
    for _, _, ka, kb in hosts(ctx):
        for s in (1, -1):
            new = dict(pins)
            for k in (ka, kb):
                if 1 <= k <= n - 2:
                    new[k] = side(k, False) != s
            out.append((new, relax))
    held = frame(ctx)[1] - set(relax)
    for p in sorted(held):
        out.append((pins, relax | {p}))
    if len(held) > 1:
        out.append((pins, relax | held))
    return out


def peptide_search(ctx):
    """The inverted backbone vertices of a peptide: a beam of `BEAM` over pins and let-go `same` pairs, each state
    completed by `peptide.solve`, from no pin; ranked by `_peptide_score`, ties by the sorted vertices; None when no
    drawing fits."""
    from .peptide import draw, solve
    def state(pins, relax):
        inv = solve(ctx, pins, relax)
        plane, score = _peptide_score(ctx, inv)
        return None if plane is None else (score, sorted(inv), inv, pins, relax)
    best = state({}, frozenset())
    if best is None:
        return None
    beam, seen = [best], {best[2]}
    for _ in range(len(ctx.peptide.backbone) // 2 + STEPS):
        succ = []
        for _, _, inv, pins, relax in beam:
            near = ctx.done[inv][2]
            for p, r in _pin_moves(ctx, pins, relax, inv, near):
                t = state(p, frozenset(r))
                if t is not None and t[2] not in seen:
                    seen.add(t[2])
                    succ.append(t)
        if not succ:
            break
        succ.sort(key=lambda t: (t[0], t[1]))
        if (succ[0][0], succ[0][1]) >= (best[0], best[1]):
            break
        beam, best = succ[:BEAM], succ[0]
    draw(ctx, best[2])
    return best[2]
