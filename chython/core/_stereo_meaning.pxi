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
# THE MEANING OF A STEREO LABELLING, AND ITS LEAST SPELLING.  `_meaning_canonical` is the one entry.
#
# A labelling gives each unit of the searched components one label:
#
# | code       | label                                                                              |
# | ---------- | ---------------------------------------------------------------------------------- |
# | 0          | cleared: the unit is unconfigured, both configurations are open                    |
# | 1          | unlabelled sign: configured as drawn, which of ABS, OR or AND applies is not known |
# | 2          | ABS                                                                                |
# | 3 + 2g     | AND group g                                                                        |
# | 4 + 2g     | OR group g                                                                         |
#
# MEANING.  A world is one choice of every OR group and cleared unit, as the set of pure molecules over
# the AND phases; a reading's meaning is `(drawn worlds, every world)`, the drawn ones having no OR group
# inverted, since an OR group keeps its sign.  The unlabelled signs of one component are read together as
# ABS, as one OR group or as one AND group, and the meaning of a labelling is the set of its readings'.
# Before reading, an unlabelled or ABS sign whose inversion leaves the ABS reading unchanged states
# nothing and is cleared, to a fixpoint: the C3 sign of pentane-2,3,4-triol between two open ends.
#
# THE PURE TABLE.  Every meaning is read off `T[mask]`, the class of the molecule with unit i at parity
# 1 + bit i and no label, so a search weighs a candidate without building it.
#
# THE LEAST SPELLING first minimizes incomplete relative ring pairs, then configured units, AND
# and OR members, groups, explicit labels, explicit labels off a central unit, then identity.  A
# unit is central when no other unit of its cluster is further from the rest; a cluster is the units
# whose configurations are coupled in `T`.  So a label sits on the spiro atom of Fecht acid, on the C=C
# of a bi(cyclohexylidene) and on both spiro atoms of a dispiro chain: without it the terminal signs do
# not state a configuration.  The racemate of Fecht acid is its spiro sign alone in an AND group, the
# terminals open.

# Each pure row needs a whole-molecule identity. Each growth step at least doubles the table,
# so all smaller tables together cost less than the final one. Subsequent choices use the table
# and are much cheaper. Exhaustion discards the partial result.
DEF LABELLING_ATOM_VISITS = 262144
DEF LABELLING_WORK = 2097152
DEF READING_GROUP = 100                 # group index of a component's unlabelled signs read as a group


cdef bytes _unit_codes(Structure view, dict cache):
    """Per slot: 1 at a unit stereogenic with every parity cleared, 2 at one some parities may make
    stereogenic, 0 elsewhere; None on a truncated perception.  Constitution alone decides it, so it
    is kept in `cache` under `b'M'`, where b'' stands for None."""
    cdef bytes codes = cache.get(b'M')
    cdef uint32_t n = view.header.atom_count, k, count
    cdef uint8_t unnamed
    cdef stereo_unit_t *units
    cdef unsigned char *fill
    cdef unsigned char best
    cdef tuple members
    cdef object i
    cdef Structure v
    cdef dict sets
    cdef uint32_t *cls = NULL
    cdef object pick
    if codes is not None:
        return codes if codes else None
    v = structure_clone(view)
    memset(structure_parities(v), 0, <size_t> n)
    structure_invalidate_stereo_units(v)
    refresh_parity_features(v)
    ensure_stereo_units(v)
    if structure_stereo_truncated(v):
        cache[b'M'] = b''
        return None
    fill = <unsigned char *> PyMem_Malloc(<size_t> n + 1)
    if fill is NULL:
        raise MemoryError()
    try:
        memset(fill, 0, <size_t> n)
        count = structure_stereo_unit_count(v)
        units = structure_stereo_units(v)
        for k in range(count):
            unnamed = units[k].spare >> SU_UNNAMED_SHIFT
            if units[k].spare & SU_STEREOGENIC:
                fill[units[k].anchor] = 1
            elif units[k].kind != SU_TETRA or not unnamed & (unnamed - 1):
                fill[units[k].anchor] = 2
        # a coupled set is one choice, named on one member: the others are implied by it.  The member is the
        # first in the constitution's canonical order, not the lowest slot -- which member names the set
        # decides the symmetry tests downstream, so a slot would make them follow the atom order
        sets = _coupled_sets(_coupled_bridgeheads(v, cache))
        if sets:
            cls = <uint32_t *> PyMem_Malloc(<size_t> n * sizeof(uint32_t))
            if cls is NULL:
                raise MemoryError()
            if compute_atoms_order(v, cls, NULL) < 0:
                raise MemoryError()
        for members in sets.values():
            best = 0
            for i in members:
                if fill[<uint32_t> i] and (not best or fill[<uint32_t> i] < best):
                    best = fill[<uint32_t> i]
                fill[<uint32_t> i] = 0
            pick = members[0]
            for i in members:
                if cls[<uint32_t> i] < cls[<uint32_t> pick]:
                    pick = i
            fill[<uint32_t> pick] = best
        codes = (<char *> fill)[:n]
    finally:
        PyMem_Free(fill)
        PyMem_Free(cls)
    cache[b'M'] = codes
    return codes


cdef tuple _reading(list T, uint32_t ps, tuple labels, uint32_t k):
    """`(drawn worlds, every world)` of `labels` at parity mask `ps`, an unlabelled sign read as
    drawn."""
    cdef dict members = {}
    cdef list ands = [0], ors = [0], unknown = [0], more
    cdef uint32_t i, fo, m0, x
    cdef set drawn = set(), every = set()
    cdef object label, w
    for i in range(k):
        label = labels[i]
        if label == 0:
            unknown = unknown + [x | (1u << i) for x in unknown]
            ps &= ~(1u << i)
        elif label >= 3:
            members[label] = members.get(label, 0) | (1u << i)
    for label, x in members.items():
        more = ands if label & 1 else ors
        more.extend([m0 ^ x for m0 in more])
    for i, fo in enumerate(ors):
        for x in unknown:
            m0 = (ps ^ fo) | x
            w = frozenset([T[m0 ^ a] for a in ands])
            every.add(w)
            if i == 0:
                drawn.add(w)
    return frozenset(drawn), frozenset(every)


cdef tuple _inert_cleared(list T, uint32_t ps, tuple labels, uint32_t k, list order):
    """Clear redundant fixed signs one at a time. With two substituents up and one down on a
    symmetric cyclopropane, either up sign can go. Clearing both would also admit all-cis.
    Try the signs omitted by the writer first, so a mix of ABS and unlabelled signs resolves
    the same way before and after a round trip."""
    cdef list now = list(labels)
    cdef tuple ref, cur
    cdef uint32_t i
    while True:
        cur = tuple(now)
        ref = _reading(T, ps, cur, k)
        for i in order:
            if (now[i] == 1 or now[i] == 2) and _reading(T, ps ^ (1u << i), cur, k) == ref:
                now[i] = 0
                break
        else:
            return cur


cdef frozenset _readings(list T, uint32_t ps, tuple labels, uint32_t k, list comp, uint64_t *work):
    """The meaning of an inert-free `labels`: its reading with each component's unlabelled signs as
    ABS, as one OR group and as one AND group."""
    cdef list comps = sorted({comp[i] for i in range(k) if labels[i] == 1}), now
    cdef set out = set()
    cdef uint32_t i, j, choice, pick, total = 1
    # Each group and open unit doubles the combinations. Per component the three ways to
    # read unlabelled signs add one, two and two combinations respectively.
    cdef set groups = set()
    cdef uint64_t cost
    cdef object label
    for label in labels:
        if label >= 3:
            groups.add(label)
    cost = 1u << (labels.count(0) + len(groups))
    for j in range(len(comps)):
        total *= 3
        cost *= 5
    work[0] += cost
    if work[0] > LABELLING_WORK:
        return None
    for choice in range(total):
        now = list(labels)
        pick = choice
        for j in range(len(comps)):
            for i in range(k):
                if labels[i] == 1 and comp[i] == comps[j]:
                    now[i] = 2 if pick % 3 == 0 else 2 + pick % 3 + 2 * (READING_GROUP + j)
            pick //= 3
        out.add(_reading(T, ps, tuple(now), k))
    return frozenset(out)


cdef frozenset _stated_clusters(list T, uint32_t ps, tuple labels, uint32_t k, list clusters):
    """The clusters (`_clusters`) whose labels state something: clearing every ABS or group label of the
    cluster moves the reading, unlabelled signs read as drawn.

    Unlabelled is unknown, so a cluster stating a label keeps one -- the canonical form may move it inside
    the cluster or respell its kind, never drop it.  On a configuration that is its own mirror image
    `|a:1,5|` reads as no label does, and cleared it is either diastereomer: the label is what separates the
    drawn one from the other, a cis 1,3-cyclobutane beside an OR centre elsewhere as much as alone.  Labels
    whose signs determine nothing -- beside an open end of Fecht acid -- clear without moving it."""
    cdef tuple ref = _reading(T, ps, labels, k)
    cdef list cleared
    cdef set out = set(), seen = set()
    cdef object c
    cdef uint32_t j
    for j in range(k):
        c = clusters[j]
        if labels[j] >= 2 and c not in seen:
            seen.add(c)
            cleared = [0 if labels[i] >= 2 and i in c else labels[i] for i in range(k)]
            if _reading(T, ps, tuple(cleared), k) != ref:
                out.add(c)
    return frozenset(out)


cdef inline uint32_t _choices_for(uint32_t count) noexcept nogil:
    """Fewest independent binary choices that can state `count` distinct outcomes."""
    return <uint32_t> (_hi_bit64(count - 1) + 1) if count > 1 else 0


cdef list _phase_spans(dict allowed, frozenset goal, uint32_t slots, uint32_t need,
                        uint32_t reserve, bint singles, uint64_t *work):
    """Disjoint group masks whose combinations cover exactly `goal`.

    `allowed` maps each permitted flip mask to its outcomes. A new group doubles the
    combinations already reached. As soon as one combination is forbidden, every extension
    is impossible. Choosing masks in increasing order visits each partition just once.
    An open site is an independent one-bit flip. `reserve` leaves room for later choices.
    """
    cdef list out = [], masks, stack, span, more
    cdef uint32_t i, start, m, x, used, left, width
    cdef tuple groups
    cdef set found, covered
    if 0 not in allowed or need + reserve > _popcount64(slots) or 1u << need > len(allowed):
        return out
    width = _popcount64(slots) - reserve - (need - 1 if need else 0)
    masks = []
    for m in allowed:
        if m and _popcount64(m) <= (1 if singles else width):
            masks.append(m)
    masks.sort()
    stack = [(0, 0, (), [0], set(allowed[0]))]
    while stack:
        start, used, groups, span, covered = stack.pop()
        if len(groups) >= need and covered == goal:
            out.append((used, groups, span))
        if len(span) * 2 > len(allowed):
            continue
        left = _popcount64(slots ^ used)
        if left <= reserve or len(masks) - start + len(groups) < need:
            continue
        width = left - reserve
        if len(groups) + 1 < need:
            width -= need - len(groups) - 1
        work[0] += len(masks) - start
        if work[0] > LABELLING_WORK:
            return None
        for i in range(start, len(masks)):
            m = masks[i]
            # Larger disjoint masks each need a different bit above the high bit of m.
            # This rules out whole families of incomplete partitions when many independent
            # groups are needed to cover the stated mixture.
            if (len(groups) + 1 < need and
                    _popcount64((slots ^ used) >> (_hi_bit64(m) + 1)) < need - len(groups) - 1):
                break
            if m & used or _popcount64(m) > width:
                continue
            work[0] += len(span)
            if work[0] > LABELLING_WORK:
                return None
            more = []
            for x in span:
                if (x | m) not in allowed:
                    break
                more.append(x | m)
            else:
                found = covered.copy()
                for x in more:
                    found.update(allowed[x])
                stack.append((i + 1, used | m, groups + (m,), span + more, found))
    return out


cdef list _relative_ring_pairs(Structure view, list anchor, list clusters, list T):
    """Pairs of ring centres that state only a relative configuration in every completion."""
    cdef list pairs = []
    cdef uint32_t i, j, mask, both
    cdef uint32_t *ptr = csr_ptr(view)
    cdef halfedge_t *edges = csr_edges(view)
    cdef stereo_unit_t *u
    cdef object cluster
    for i, cluster in enumerate(clusters):
        if len(cluster) != 2 or i != min(cluster):
            continue
        j = max(cluster)
        for mask in (i, j):
            u = stereo_unit_of(view, anchor[mask])
            if u is NULL or u.kind != SU_TETRA or _ring_degree(ptr, edges, u.anchor) != 2:
                break
        else:
            both = (1u << i) | (1u << j)
            for mask in range(len(T)):
                if T[mask] != T[mask ^ both] or T[mask] == T[mask ^ (1u << i)]:
                    break
            else:
                pairs.append((i, j))
    return pairs


cdef tuple _labelling_measure_codes(tuple labels, list central, list pairs, list weights):
    """Prefer complete relative pairs, then minimize the signs and collection labels."""
    cdef uint32_t i, j, half = 0, conf = 0, members = 0, explicit = 0, off = 0
    cdef set groups = set()
    # One AND sign beside an open partner can describe the same mixture internally.
    # A reader requiring both ends of a cis/trans pair would lose that information.
    for i, j in pairs:
        if bool(labels[i]) != bool(labels[j]):
            half += 1
    for i in range(len(labels)):
        if labels[i] == 0:
            continue
        # A coupled bridgehead set has one phase, written at each of its members.
        conf += weights[i]
        if labels[i] >= 3:
            members += weights[i]
            groups.add(labels[i])
        if labels[i] >= 2:
            explicit += weights[i]
            if not central[i]:
                off += 1
    return half, conf, members, len(groups), explicit, off


cdef list _clusters(list T, uint32_t k):
    """Per unit, the cluster of signs that can only be reduced together.

    Give each pure isomer its least mask. For independent clusters that minimum is the
    union of the cluster minima, so changing a bit can only change bits of its own
    cluster. Conversely, if no bit can change another cluster's minimum, its choice is
    independent. This includes symmetries inverting three or more signs together.
    """
    cdef list adj = [set() for _ in range(k)], out = [None] * k, stack, reps = []
    cdef dict first = {}
    cdef set members
    cdef frozenset frozen
    cdef uint32_t i, j, m, bit, changed, x, y
    for m in range(len(T)):
        reps.append(first.setdefault(T[m], m))
    for i in range(k):
        bit = 1u << i
        changed = 0
        for m in range(len(T)):
            if not m & bit:
                changed |= (<uint32_t> reps[m]) ^ (<uint32_t> reps[m | bit])
        changed &= ~bit
        while changed:
            j = <uint32_t> _lo_bit64(changed)
            adj[i].add(j)
            adj[j].add(i)
            changed &= changed - 1
    for i in range(k):
        if out[i] is not None:
            continue
        members = {i}
        stack = [i]
        while stack:
            x = stack.pop()
            for y in adj[x]:
                if y not in members:
                    members.add(y)
                    stack.append(y)
        frozen = frozenset(members)
        for x in members:
            out[x] = frozen
    return out


cdef list _central_units(list clusters, list dist):
    """Per unit: is it central in its cluster (`_clusters`)?"""
    cdef list central = [False] * len(clusters)
    cdef dict ecc
    cdef object members
    cdef uint32_t m
    for members in set(clusters):
        ecc = {x: max([dist[x][y] for y in members]) for x in members}
        m = min(ecc.values())
        for x in members:
            central[x] = ecc[x] == m
    return central


cdef list _unit_distances(Structure view, list anchors):
    """Bond distances between units, the least over their owner atoms.  `view` has its unit table."""
    cdef uint32_t n = view.header.atom_count, k = len(anchors), i, j, a = 0, b = 0, x, e
    cdef atom_t *atoms = view.atoms()
    cdef uint32_t *ptr = csr_ptr(view)
    cdef halfedge_t *edges = csr_edges(view)
    cdef stereo_unit_t *u
    cdef list owners = [], dist = [], front, nxt, row
    cdef dict seen
    cdef int nown
    for i in range(k):
        u = stereo_unit_of(view, <uint32_t> anchors[i])
        nown = stereo_unit_owners(atoms, ptr, edges, u, &a, &b)
        if nown == 1:
            owners.append((a,))
        else:
            owners.append((a, b))
    for i in range(k):
        seen = {x: 0 for x in owners[i]}
        front = list(owners[i])
        while front:
            nxt = []
            for x in front:
                for e in range(ptr[x], ptr[x + 1]):
                    if edges[e].to not in seen:
                        seen[edges[e].to] = seen[x] + 1
                        nxt.append(edges[e].to)
            front = nxt
        row = []
        for j in range(k):
            row.append(min([seen.get(x, n) for x in owners[j]]))
        dist.append(row)
    return dist


cdef Structure _labelled_clone(Structure base, list anchors, uint32_t ps, tuple labels, list free_ids, dict implied):
    """`base` with unit j at parity 1 + bit j of `ps` under label j; group g numbered by `free_ids`
    per kind in first-use order."""
    cdef Structure c = structure_clone(base)
    _label_into(c, anchors, ps, labels, free_ids, implied)
    structure_invalidate_stereo_units(c)
    refresh_parity_features(c)
    return c


cdef int _label_into(Structure c, list anchors, uint32_t ps, tuple labels, list free_ids, dict implied) except -1:
    """`_labelled_clone` in place, the stereo units left for the caller to refresh."""
    cdef uint8_t *par = structure_parities(c)
    cdef uint8_t *sg = structure_stereo_groups(c)
    cdef dict number = {}
    cdef uint32_t j, a, kind, partner, flip
    cdef object label
    for j in range(len(anchors)):
        a = anchors[j]
        label = labels[j]
        if label == 0:
            par[a] = 0
            continue
        par[a] = 1 + ((ps >> j) & 1)
        if label == 2:
            sg[a] = sg_pack(SG_KIND_ABS, 0)
        elif label >= 3:
            kind = SG_KIND_AND if label & 1 else SG_KIND_ABS + 1
            if label not in number:
                number[label] = free_ids[kind].pop(0)
            sg[a] = sg_pack(<uint8_t> kind, <uint8_t> number[label])
        for partner, flip in implied.get(a, ()):
            par[partner] = 1 + ((par[a] - 1) ^ flip)
            sg[partner] = sg[a]
    return 0


cdef bint _may_differ(Structure structure, Structure view, list inert=None) except -1:
    """Screen for a labelled sign, an open stereogenic unit or signs kept only jointly. A trans
    pair on a symmetric three-site ring leaves the third centre open. Both drawings of the pair
    have the same completions even though neither sign is individually stereogenic.

    `inert` holds the coupled bridgeheads whose inversion `_bridgeheads_filled` found to restate the molecule."""
    cdef uint32_t n = structure.header.atom_count, i, j, count
    cdef uint8_t *par = structure_parities(structure)
    cdef uint8_t *sg
    cdef stereo_unit_t *units
    cdef stereo_unit_t *u
    cdef bint signed = False
    if structure_has(structure, SEG_STEREO_GROUPS):
        sg = structure_stereo_groups(structure)
        for i in range(n):
            if sg[i] and par[i]:
                return True
    for i in range(n):
        if par[i]:
            signed = True
            break
    if not signed:
        return False
    ensure_stereo_units(view)
    count = structure_stereo_unit_count(view)
    units = structure_stereo_units(view)
    for j in range(count):
        u = &units[j]
        if inert and u.anchor in inert:
            continue
        if bool(structure_parity_at(view, u.anchor)) != bool(u.spare & SU_STEREOGENIC):
            return True
    return False


cdef bint _anchored_swap(Structure v, Structure view, uint32_t *orbits, dict anchors, list rest,
                         set scope) except -1:
    """Add to `scope` each component of `rest` where an automorphism fixing every anchor and owner
    swaps two neighbours of one of them, so inverts units together: the ring C4 and the exocyclic
    C=C of 4-methylcyclohexylideneacetic acid.  `v` is the parity-cleared clone, `orbits` a scratch
    array of its atom count.  True when the search was truncated."""
    cdef uint32_t n = v.header.atom_count, i, x, e, a = 0, b = 0, flags = 0
    cdef Py_ssize_t classes
    cdef atom_t *atoms = view.atoms()
    cdef uint32_t *ptr = csr_ptr(view)
    cdef halfedge_t *edges = csr_edges(view)
    cdef stereo_unit_t *u
    cdef uint32_t *seed = <uint32_t *> PyMem_Malloc(<size_t> n * sizeof(uint32_t))
    cdef dict fixed = {}
    cdef set seen
    cdef object c
    if seed is NULL:
        raise MemoryError()
    try:
        classes = compute_atoms_order(v, seed, NULL)
        if classes < 0:
            raise MemoryError()
        for c in rest:
            fixed[c] = []
            for i in anchors[c]:
                u = stereo_unit_of(view, i)
                fixed[c].append(i)
                if stereo_unit_owners(atoms, ptr, edges, u, &a, &b) == 1:
                    fixed[c].append(a)
                else:
                    fixed[c] += [a, b]
            for x in fixed[c]:
                seed[x] = <uint32_t> (classes + 1 + x)
        mol_automorphisms(v, seed, orbits, &flags)
        if flags & CANON_BUDGET_EXCEEDED:
            return True
        for c in rest:
            for x in fixed[c]:
                seen = set()
                for e in range(ptr[x], ptr[x + 1]):
                    if orbits[edges[e].to] in seen:
                        scope.add(c)
                        break
                    seen.add(orbits[edges[e].to])
                if c in scope:
                    break
    finally:
        PyMem_Free(seed)
    return False


cdef list _coupled_blocks(set scope, uint8_t *sg, uint8_t *par, list cof, uint32_t n):
    """The components of `scope`, each grown by every component a chain of AND or OR groups joins it
    to, as disjoint sets in ascending order of their least component.  An ABS byte joins nothing."""
    cdef dict joined = {}
    cdef list out = [], stack
    cdef set placed = set(), cl, members
    cdef uint32_t i
    cdef object c, x, y
    if sg is not NULL:
        for i in range(n):
            if sg[i] and par[i] and sg_kind(sg[i]) != SG_KIND_ABS:
                joined.setdefault(sg[i], set()).add(cof[i])
    for c in sorted(scope):
        if c in placed:
            continue
        cl = {c}
        stack = [c]
        while stack:
            x = stack.pop()
            for members in joined.values():
                if x in members:
                    for y in members:
                        if y not in cl:
                            cl.add(y)
                            stack.append(y)
        placed |= cl
        out.append(cl)
    return out


cdef list _block_patterns(list T, uint32_t k, frozenset target, bint plain, list free_ids, uint64_t *work):
    """All ways of placing the open sites and the groups of a reading.

    Every spelling has a reading with its unlabelled signs held fixed. In that reading
    pick one drawn mixture and one pure isomer in it. By choosing values for the open
    sites and the AND phases we can start the spelling at that isomer. Thus only its
    preimages in T need to be tried, even when it takes many signs to draw the group.

    Recover the nested sets from inside out. AND flips must give the selected mixture.
    Filling the open sites must give the drawn mixtures. OR flips must then recover every
    mixture. The remaining signs can be ABS or unlabelled, which the caller checks against
    all the readings and the explicit labels on each cluster.
    """
    cdef list rows = [], mixes, openings, alternatives, phases, fills, variants, labels
    cdef dict preimage = {}, allowed, worlds, fixed
    cdef tuple reading, ands, opens, ors
    cdef frozenset drawn, every, mixture, w
    cdef object species, pick, v
    cdef uint32_t full = (1u << k) - 1, q, x, y, i, a, u, o, j, m, base, rest
    cdef uint32_t min_and, min_open, min_free, min_or
    cdef set reached
    for i in range(len(T)):
        preimage.setdefault(T[i], []).append(i)
    for reading in target:
        drawn, every = reading
        # A rare isomer gives the fewest starting points. Its containing world is fixed.
        pick = None
        for w in drawn:
            for species in w:
                if pick is None or len(preimage[species]) < pick[0]:
                    pick = (len(preimage[species]), species, w)
        mixture = pick[2]
        min_and = 0
        for w in every:
            min_and = max(min_and, _choices_for(len(w)))
        min_open = _choices_for(len(drawn))
        min_free = max(_choices_for(len(every)), min_open + (every != drawn))
        if min_and + min_free > k or (plain and (min_and or every != drawn)):
            continue
        for q in preimage[pick[1]]:
            if plain:
                mixes = [(0, (), [0])]
            else:
                allowed = {}
                for species in mixture:
                    for x in preimage[species]:
                        allowed[q ^ x] = (species,)
                mixes = _phase_spans(allowed, mixture, full, min_and, min_free, False, work)
                if mixes is None:
                    return None
            for a, ands, phases in mixes:
                if len(ands) > len(free_ids[SG_KIND_AND]):
                    continue
                rest = full ^ a
                # Each combination on the remaining sites names one mixture.
                work[0] += (<uint64_t> len(phases)) << _popcount64(rest)
                if work[0] > LABELLING_WORK:
                    return None
                worlds = {}
                fixed = {}
                x = rest
                while True:
                    reached = set()
                    for y in phases:
                        reached.add(T[q ^ x ^ y])
                    w = frozenset(reached)
                    if w in every:
                        worlds[x] = w
                        if w in drawn:
                            fixed[x] = (w,)
                    if not x:
                        break
                    x = (x - 1) & rest
                openings = _phase_spans(fixed, drawn, rest, min_open, every != drawn, True, work)
                if openings is None:
                    return None
                for u, opens, fills in openings:
                    if plain:
                        alternatives = [(0, (), [0])]
                    else:
                        allowed = {}
                        work[0] += len(worlds)
                        if work[0] > LABELLING_WORK:
                            return None
                        for x in worlds:
                            if x & u:
                                continue
                            reached = set()
                            for y in fills:
                                v = worlds.get(x | y)
                                if v is None:
                                    break
                                reached.add(v)
                            else:
                                allowed[x] = reached
                        min_or = min_free - len(opens) if min_free > len(opens) else 0
                        alternatives = _phase_spans(allowed, every, rest ^ u, min_or, 0, False, work)
                        if alternatives is None:
                            return None
                    for o, ors, variants in alternatives:
                        if len(ors) > len(free_ids[SG_KIND_ABS + 1]):
                            continue
                        # One representative per AND phase, with its first member at parity 1.
                        base = q & ~u
                        labels = [1] * k
                        for i in range(k):
                            if (u >> i) & 1:
                                labels[i] = 0
                        for j, m in enumerate(ands + ors):
                            if j < len(ands) and base & (m & (~m + 1u)):
                                base ^= m
                            for i in range(k):
                                if (m >> i) & 1:
                                    labels[i] = 3 + 2 * j + (j >= len(ands))
                        work[0] += len(variants) * len(fills) * len(phases)
                        if work[0] > LABELLING_WORK:
                            return None
                        rows.append((base, tuple(labels), rest ^ (u | o), reading))
    return rows


cdef tuple _placement_key(tuple labels, uint32_t q, bint plain):
    """Break an identity tie between symmetry-equivalent placements on the input atom ids.

    For a labelled drawing favour an early group, numbering groups in first-use order.
    For a plain drawing keep the least mask of configured sites. In each case prefer the
    lower parity mask last. This affects the stored slots, never the canonical key.
    """
    cdef dict groups = {}
    cdef list shape = []
    cdef uint32_t i, code, g, kinds = 0, signed = 0
    for i, code in enumerate(labels):
        if plain:
            signed |= code << i
        elif code < 3:
            shape.append(code)
        else:
            g = groups.setdefault(code, len(groups))
            shape.append(3 + g)
            if not code & 1:
                kinds |= 1u << g
    return shape, -<int> signed, -<int> kinds, -<int> q


cdef object _least_pattern(Structure view, Structure base, list anchor, list free_ids,
                           list T, uint32_t ps, tuple original, list unit_comp, dict implied):
    """Minimize the labelling measure, breaking ties by the canonical compound identity."""
    cdef uint32_t k = len(anchor), q, i, undecorated, explicit, best_q = 0
    cdef uint64_t work = 0
    cdef bint plain = max(original) < 2, redundant
    cdef frozenset target = _readings(T, ps, original, k, unit_comp, &work)
    cdef frozenset stated, meaning
    cdef list rows, central, clusters, pairs, weights, now, ids
    cdef tuple lab, partial, measure, bound, ref, best_lab = None
    cdef Structure v, best = None
    cdef bytes identity, best_id = None
    cdef set seen = set()
    if target is None:
        return False
    rows = _block_patterns(T, k, target, plain, free_ids, &work)
    if rows is None:
        return False
    clusters = _clusters(T, k)
    pairs = [] if plain else _relative_ring_pairs(view, anchor, clusters, T)
    weights = []
    for i in range(k):
        weights.append(1 + len(implied.get(anchor[i], ())))
    stated = _stated_clusters(T, ps, original, k, clusters)
    central = _central_units(clusters, _unit_distances(view, anchor))
    bound = _labelling_measure_codes(original, central, pairs, weights)
    for q, partial, undecorated, ref in rows:
        if (q, partial) in seen or _labelling_measure_codes(partial, central, pairs, weights) > bound:
            continue
        seen.add((q, partial))
        # The fixed-sign reading is independent of which of those signs are explicit.
        redundant = False
        for i in range(k):
            if (undecorated >> i) & 1 and _reading(T, q ^ (1u << i), partial, k) == ref:
                redundant = True
                break
        if redundant:
            continue
        explicit = 0 if plain else undecorated
        while True:
            work += 1
            if work > LABELLING_WORK:
                return False
            now = list(partial)
            for i in range(k):
                if (explicit >> i) & 1:
                    now[i] = 2
            lab = tuple(now)
            measure = _labelling_measure_codes(lab, central, pairs, weights)
            if measure <= bound:
                meaning = _readings(T, q, lab, k, unit_comp, &work)
                if meaning is None:
                    return False
                if meaning == target and _stated_clusters(T, q, lab, k, clusters) == stated:
                    ids = [None, None, list(free_ids[2]), list(free_ids[3])]
                    v = _labelled_clone(base, anchor, q, lab, ids, implied)
                    identity = mol_identity_bytes(v)
                    if (best is None or measure < bound or identity < best_id or
                            (identity == best_id and
                             _placement_key(lab, q, plain) > _placement_key(best_lab, best_q, plain))):
                        best = v
                        best_id = identity
                        best_q = q
                        best_lab = lab
                        bound = measure
            if not explicit:
                break
            explicit = (explicit - 1) & undecorated
    if best is None:
        return False
    return anchor, best_q, best_lab, best, best_id


cdef object _block_least(Structure structure, Structure view, Structure base, set cl, list anchor,
                         list cof, list free_ids, dict pcache, const unsigned char *code, dict implied):
    """The least labelling of one block as `(anchors, parity mask, labels, clone, identity)`, the
    clone being `base` with the block labelled; None when no two of its labellings meet, so the view's
    labels stand; False over a limit, MEANING_ATOM_LIMIT included.  `base` has every block cleared.  A
    truncated identity raises `AutomorphismBudgetExceeded`."""
    cdef uint32_t n = view.header.atom_count, i, j, k = 0, mask, count, ps = 0, partner, flip
    cdef uint8_t *par = structure_parities(structure)
    cdef uint8_t *sg = NULL
    cdef uint8_t *bpar
    cdef stereo_unit_t *units
    cdef Structure v
    cdef bytes identity
    cdef dict classes = {}, groups = {}
    cdef set grow
    cdef list T = None, target_labels = [], unit_comp, omitted = [], kept = []
    cdef tuple lab
    cdef object label
    if structure_has(structure, SEG_STEREO_GROUPS):
        sg = structure_stereo_groups(structure)

    if n > MEANING_ATOM_LIMIT:
        return False
    # the pure table, the units grown by each one some combination makes stereogenic
    while True:
        k = len(anchor)
        # Check the shift before forming a mask. The atom budget is tighter even at n == k.
        if k >= 31 or (<uint64_t> n << k) > LABELLING_ATOM_VISITS:
            return False
        T = []
        classes = {}
        grow = set()
        for mask in range(1u << k):
            v = structure_clone(base)
            bpar = structure_parities(v)
            for j in range(k):
                i = anchor[j]
                bpar[i] = 1 + ((mask >> j) & 1)
                for partner, flip in implied.get(i, ()):
                    bpar[partner] = 1 + ((bpar[i] - 1) ^ flip)
            structure_invalidate_stereo_units(v)
            refresh_parity_features(v)
            ensure_stereo_units(v)
            if structure_stereo_truncated(v):
                return False
            count = structure_stereo_unit_count(v)
            units = structure_stereo_units(v)
            for j in range(count):
                i = units[j].anchor
                # An implied partner can become stereogenic but has no independent phase.
                if code[i] and units[j].spare & SU_STEREOGENIC and cof[i] in cl and i not in anchor:
                    grow.add(i)
            if grow:
                break
            identity = mol_identity_bytes(structure_stereogenic_view(v, pcache))
            T.append(classes.setdefault(identity, len(classes)))
        if not grow:
            break
        anchor = sorted(set(anchor) | grow)
    if len(classes) == 1u << k:
        return None                     # every combination is its own compound: no two labellings meet

    for j in range(k):
        i = anchor[j]
        if not par[i]:
            label = 0
        elif sg is NULL or not sg[i]:
            label = 1
        elif sg_kind(sg[i]) == SG_KIND_ABS:
            label = 2
        else:
            label = (3 if sg_kind(sg[i]) == SG_KIND_AND else 4) + 2 * groups.setdefault(sg[i], len(groups))
        target_labels.append(label)
        if not structure_parity_at(view, i):
            omitted.append(j)
        else:
            kept.append(j)
        if par[i] == 2:
            ps |= 1u << j
    unit_comp = [cof[<uint32_t> i] for i in anchor]
    lab = _inert_cleared(T, ps, tuple(target_labels), k, omitted + kept)
    if max(lab) < 2 and 0 not in lab:
        v = _labelled_clone(base, anchor, ps, lab, [None, None, [], []], implied)
        return anchor, ps, lab, v, mol_identity_bytes(v)
    return _least_pattern(view, base, anchor, free_ids, T, ps, lab, unit_comp, implied)


cdef list _free_group_ids(Structure s):
    """Per kind, the OR and AND group ids `s` does not hold, ascending."""
    cdef uint32_t i, n = s.header.atom_count
    cdef uint8_t *sg = structure_stereo_groups(s)
    cdef list out = [None, None, [], []]
    cdef set seen
    cdef object kind
    for kind in (SG_KIND_ABS + 1, SG_KIND_AND):
        seen = {sg_group(sg[i]) for i in range(n) if sg[i] and sg_kind(sg[i]) == kind}
        out[kind] = [g for g in range(1, STEREO_GROUP_MAX + 1) if g not in seen]
    return out


cdef int _take_components(Structure out, Structure src, set comps, list cof) except -1:
    """Copy the parities and group bytes of the atoms of `comps` from `src` into `out`, each OR and
    AND group of `src` under an id `out` does not hold.  The caller refreshes the stereo units."""
    cdef uint32_t i, n = out.header.atom_count
    cdef uint8_t *opar = structure_parities(out)
    cdef uint8_t *osg = structure_stereo_groups(out)
    cdef uint8_t *spar = structure_parities(src)
    cdef uint8_t *ssg = structure_stereo_groups(src) if structure_has(src, SEG_STEREO_GROUPS) else NULL
    cdef list free_ids = _free_group_ids(out)
    cdef dict number = {}
    cdef uint8_t b
    for i in range(n):
        if cof[i] not in comps:
            continue
        opar[i] = spar[i]
        b = ssg[i] if ssg is not NULL else 0
        if b and sg_kind(b) != SG_KIND_ABS:
            if b not in number:
                number[b] = sg_pack(sg_kind(b), <uint8_t> free_ids[sg_kind(b)].pop(0))
            b = number[b]
        osg[i] = b
    return 0


cdef bint _incomplete_labelling(Structure structure, list approximate) except -1:
    """The symmetry search stopped outside any one block. Report the configured anchors."""
    cdef uint32_t i
    if approximate is not None:
        approximate.clear()
        for i in range(structure.header.atom_count):
            if structure_parity_at(structure, i):
                approximate.append(i)
    return False


cdef bint _fixed_configurations(Structure structure, Structure view, const unsigned char *code) except -1:
    """Can the constitution distinguish every signed site and all its directions?

    No automorphism can exchange or invert such a configuration. Every assignment of
    these signs gives a distinct compound, irrespective of how the unsigned sites are
    filled. Symmetric side chains elsewhere then need no table of pure stereoisomers.
    """
    cdef uint32_t n = view.header.atom_count, i
    cdef size_t span = align8((<size_t> n + 1) * sizeof(uint32_t))
    cdef char *block = <char *> PyMem_Malloc(2 * span)
    cdef uint32_t *cls
    cdef uint32_t *sizes
    cdef stereo_unit_t *u
    if block is NULL:
        raise MemoryError()
    try:
        cls = <uint32_t *> block
        sizes = <uint32_t *> (block + span)
        if compute_atoms_order(view, cls, NULL) < 0:
            raise MemoryError()
        memset(sizes, 0, span)
        for i in range(n):
            sizes[cls[i]] += 1
        for i in range(n):
            if not structure_parity_at(structure, i):
                continue
            if code[i] != 1 or sizes[cls[i]] != 1 or not structure_parity_at(view, i):
                return False
            u = stereo_unit_of(view, i)
            if u is NULL or u.kind not in (SU_TETRA, SU_CIS_TRANS) or not _directions_separated(u, cls):
                return False
        return True
    finally:
        PyMem_Free(block)


cdef object _meaning_canonical(Structure structure, Structure view, dict cache, list approximate=None,
                               list inert=None):
    """The least labelling stating what `structure` states: a Structure, `structure` itself when it is
    already least; None when no component needs the search, so `_relabelled` answers; False when no
    searched block is answered and one is over a limit, so `_relabelled` answers too.

    `view` is `structure_stereogenic_view(structure)`, which the components not searched are read
    from.  The searched ones are read from `structure`: a sign the view clears as not stereogenic in
    the drawing can be stereogenic in a reading of an unlabelled sign.  A component is searched when
    it holds a configured unit and two of its labellings may state one thing: a unit some parities
    make stereogenic, two anchors in one constitutional orbit, or a symmetry fixing the anchors that
    inverts units together.

    BLOCKS ARE SEARCHED APART.  A block is a searched component with every component a chain of
    AND or OR groups joins it to (`_coupled_blocks`).  No choice a meaning ranges over reaches across
    two blocks: an OR choice and an AND phase are per group, a reading of unlabelled signs is per
    component, a cleared unit is one unit, and ABS states each member alone.  A block's pure table,
    taken with every other block cleared, partitions its combinations as the whole table would,
    since a mixture's identity is the multiset of its components' and the rest is held fixed.  So the
    meaning of the molecule is the tuple of its blocks' meanings, the measure adds over blocks, and
    the least labelling is each block's least, ties broken by identity against the same cleared rest.
    The limits apply per block.  One over a limit takes `_relabelled`'s labels, which can spell one
    meaning two ways, and its anchors are appended to `approximate`.

    Each block costs one identity per pure combination. The inverse search then checks only
    patterns compatible with a drawn mixture, using identity to break ties in the measure.
    """
    cdef uint32_t n = view.header.atom_count, i, flags = 0
    cdef bytes codes, out_id
    cdef const unsigned char *code
    cdef uint8_t *par
    cdef uint8_t *sg = NULL
    cdef uint8_t *bpar
    cdef uint8_t *bsg
    cdef uint32_t *comp
    cdef uint32_t *orbits = NULL
    cdef Structure v, base, out, fallback
    cdef dict anchors = {}, pcache = {}, implied = {}, signing
    cdef set configured = set(), weak = set(), open_ = set(), scope, seen, searched = set()
    cdef set kept = set(), over = set(), partners
    cdef list cof, rest, blocks, block_anchors = [], results = [], free_ids
    cdef object c, cl, r, anchor, member
    cdef list pairs
    cdef tuple members
    if n == 0 or not structure_has(structure, SEG_PARITY):
        return None
    if not _may_differ(structure, view, inert):
        return None
    codes = _unit_codes(view, cache)
    if codes is None:
        return _incomplete_labelling(structure, approximate)
    ensure_stereo_units(view)
    code = <const unsigned char *> codes
    if _fixed_configurations(structure, view, code):
        return None
    ensure_component_labels(view)
    partners = _open_ring_partners(structure)
    comp = structure_component_labels(view)
    cof = [comp[i] for i in range(n)]
    par = structure_parities(structure)
    if structure_has(structure, SEG_STEREO_GROUPS):
        sg = structure_stereo_groups(structure)
    for i in range(n):
        if not code[i] or inert and i in inert:
            continue
        anchors.setdefault(cof[i], []).append(i)
        if par[i]:
            configured.add(cof[i])
            if (sg is not NULL and sg[i]) or not structure_parity_at(view, i):
                open_.add(cof[i])
        else:
            open_.add(cof[i])
        if code[i] == 2:
            weak.add(cof[i])
    # unlabelled signs and no unit open: the axiom is single-flip stereogenicity, which the view reads
    configured &= open_
    scope = configured & weak
    rest = [c for c in configured if c not in weak and len(anchors[c]) > 1]
    if rest:
        v = structure_clone(view)
        memset(structure_parities(v), 0, <size_t> n)
        structure_invalidate_stereo_units(v)
        refresh_parity_features(v)
        orbits = <uint32_t *> PyMem_Malloc(<size_t> n * sizeof(uint32_t))
        if orbits is NULL:
            raise MemoryError()
        try:
            mol_automorphisms(v, NULL, orbits, &flags)
            if flags & CANON_BUDGET_EXCEEDED:
                return _incomplete_labelling(structure, approximate)
            for c in rest:
                seen = set()
                for i in anchors[c]:
                    if orbits[i] in seen:
                        scope.add(c)
                        break
                    seen.add(orbits[i])
            rest = [c for c in rest if c not in scope]
            if rest and _anchored_swap(v, view, orbits, anchors, rest, scope):
                return _incomplete_labelling(structure, approximate)
        finally:
            PyMem_Free(orbits)
    if not scope:
        return None
    blocks = _coupled_blocks(scope, sg, par, cof, n)
    for cl in blocks:
        searched |= cl
        block_anchors.append(sorted([i for c in cl for i in anchors.get(c, ())
                                     if code[i] == 1 or par[i] or i in partners]))

    # every block unlabelled and its units cleared
    if sg is NULL:
        base = structure_with_stereo_groups(view)
        rebuild_derived(base)
    else:
        base = structure_clone(view)
    bsg = structure_stereo_groups(base)
    bpar = structure_parities(base)
    for i in range(n):
        if cof[i] in searched:
            bsg[i] = 0
    for anchor in block_anchors:
        for i in anchor:
            bpar[i] = 0
    pairs = _coupled_bridgeheads(view, cache)
    for c, members in _coupled_sets(pairs).items():
        if cof[<uint32_t> c] in searched:
            bpar[<uint32_t> c] = 0
            if code[<uint32_t> c]:
                # Use the same representative as `_unit_codes` in every pure isomer
                # and in the result. A trans fusion here would be impossible.
                signing = _set_signing(pairs, members)
                implied[c] = []
                for member in members:
                    if member != c:
                        implied[c].append((member, signing[c] != signing[member]))
    structure_invalidate_stereo_units(base)
    refresh_parity_features(base)
    # group ids free per kind: those the searched components held, and every unused one
    free_ids = _free_group_ids(base)

    for cl, anchor in zip(blocks, block_anchors):
        try:
            r = _block_least(structure, view, base, cl, anchor, cof, free_ids, pcache, code, implied)
        except AutomorphismBudgetExceeded:
            r = False
        results.append(r)
        if r is None:
            kept |= cl
        elif r is False:
            over |= cl
            if approximate is not None:
                approximate.extend(anchor)
    if not any(results):
        return False if over else None
    if len(blocks) == 1:
        out = results[0][3]
        out_id = results[0][4]
    else:
        out = structure_clone(base)
        if kept:
            _take_components(out, view, kept, cof)
        if over:
            fallback = _without_dead_groups(structure, view, None, cache)
            fallback = _relabelled(fallback, cache, True)
            fallback = _without_dead_groups(fallback, structure_stereogenic_view(fallback, cache), None, cache)
            _take_components(out, fallback, over, cof)
        free_ids = _free_group_ids(out)
        for r in results:
            if r:
                _label_into(out, r[0], r[1], r[2], free_ids, implied)
        structure_invalidate_stereo_units(out)
        refresh_parity_features(out)
        try:
            out_id = mol_identity_bytes(out)
        except AutomorphismBudgetExceeded:
            return _incomplete_labelling(structure, approximate)
    # a symmetric molecule states one labelling in several atom placements: the stored one is kept when
    # it is one of them, so a string read back is already least in its written order
    try:
        if mol_identity_bytes(structure) == out_id:
            return structure
    except AutomorphismBudgetExceeded:
        pass
    return out
