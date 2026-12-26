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
# Tetrahedral auxiliary descriptors (IUPAC P-92.5 and P-92.6). A ring-closing duplicate
# terminates a path. The same configured atom on two paths can therefore have opposite
# auxiliary descriptors. Only the descriptor of the root belongs on the molecule.


cdef uint32_t _cip_occ_enter(cip_ctx_t *ctx, uint32_t atom) except? CIP_NO_ID:
    """Record a real atom before its descendants. cip_subtree fills down and end on return."""
    cdef uint32_t index = ctx.n_occ
    cdef uint32_t cap
    cdef cip_occ_t *occ
    if index == ctx.cap_occ:
        cap = 2 * ctx.cap_occ if ctx.cap_occ else CIP_NODE_INIT
        occ = <cip_occ_t *> PyMem_Realloc(ctx.occ, <size_t> cap * sizeof(cip_occ_t))
        if occ is NULL:
            raise MemoryError()
        ctx.occ = occ
        ctx.cap_occ = cap
    occ = &ctx.occ[index]
    occ.atom = atom
    occ.parent = ctx.parent_occ
    ctx.parent_occ = index
    ctx.n_occ += 1
    return index


cdef uint32_t _cip_inward(cip_ctx_t *ctx, cip_occ_t *child) except? CIP_NO_ID:
    """Reroot at a child by retaining its siblings, the inward branch and all duplicates.

    Re-expanding the molecule at the child would close its rings on different atoms.
    Only the directed edge to this occurrence is removed from the parent.
    """
    cdef cip_occ_t *parent = &ctx.occ[child.parent]
    cdef cip_node_t *node = &ctx.node[parent.down]
    cdef uint32_t kids[CIP_KIDS_MAX]
    cdef uint32_t i, k, count = 0
    cdef bint removed = False
    for i in range(node.n_children):
        k = ctx.child[node.first_child + i]
        if k == child.down and not removed:
            removed = True
        else:
            kids[count] = k
            count += 1
    if not removed:
        raise RuntimeError('CIP occurrence missing from its parent')
    if parent.up != CIP_NO_ID:
        kids[count] = parent.up
        count += 1
    _cip_sort_ids_desc(ctx, kids, count)
    return cip_intern(ctx, node.word, 0, kids, count)


DEF CIP_AUX_CLASS = 0
DEF CIP_AUX_PAIR = 1
DEF CIP_AUX_PSEUDO = 2
DEF CIP_AUX_HAND = 3
DEF CIP_AUX_REFERENCE = 4
DEF CIP_AUX_GEOMETRY = 5

# Child orders 1 and 2 use R and S as Rule 4b references. The same references for
# Rule 5 are applied after Rule 4c, so they need their own orders.
DEF CIP_FIFTH_R = 3
DEF CIP_FIFTH_S = 4
DEF CIP_MARKED = 5
DEF CIP_LIGAND = 6


cdef inline int _cip_aux_value(uint8_t code, uint32_t rule, uint32_t ref) noexcept nogil:
    if rule == CIP_AUX_CLASS:                  # 4a
        if not code:
            return 0
        return 2 if code <= CIP_CODE_S else 1
    if rule == CIP_AUX_PAIR:                   # 4b
        return code == ref
    if rule == CIP_AUX_PSEUDO:                 # 4c
        return code == CIP_CODE_PSEUDO_R
    return code == ref - 2                    # 5


cdef int _cip_aux_layer(cip_ctx_t *ctx, uint32_t a, uint32_t b, uint32_t rule,
                        uint32_t ra, uint32_t rb) except -2:
    """One sequence rule, in sphere order with the parent groups intact.

    The real children correspond after rules 1 and 2. Terminal hydrogens (explicit or
    implicit) and duplicates have no auxiliary descriptor. A pair occupies one queue
    entry, so the number of occurrences bounds the queue even for a self-comparison.
    """
    cdef cip_occ_t *occ = ctx.occ
    cdef cip_occ_t *left
    cdef cip_occ_t *right
    cdef cip_occ_t *pair = occ
    cdef uint32_t i, pos = 0, tail = 1
    cdef int x, y
    pair.a = a
    pair.b = b
    while pos < tail:
        _cip_spend(ctx)
        pair = &occ[pos]
        pos += 1
        left = &occ[pair.a]
        right = &occ[pair.b]
        if rule == CIP_AUX_GEOMETRY:
            x = left.geometry
            y = right.geometry
        elif rule == CIP_AUX_REFERENCE:
            x = left.atom == ctx.reference_atom
            y = right.atom == ctx.reference_atom
        else:
            x = _cip_aux_value(left.code, rule, ra)
            y = _cip_aux_value(right.code, rule, rb)
        if x != y:
            return -1 if x > y else 1
        if left.n_children != right.n_children or tail + left.n_children > ctx.n_occ:
            raise OverflowError('CIP auxiliary digraphs could not be aligned')
        for i in range(left.n_children):
            pair = &occ[tail]
            pair.a = left.children[ra][i]
            pair.b = right.children[rb][i]
            tail += 1
    return 0


cdef int _cip_aux_pairs(cip_ctx_t *ctx, uint32_t a, uint32_t b) except -2:
    """P-92.5.2.1. A single reference outranks two. With two, compare the two
    like/unlike sequences in descending order, independent of their names R and S.
    """
    cdef cip_occ_t *left = &ctx.occ[a]
    cdef cip_occ_t *right = &ctx.occ[b]
    cdef uint32_t ra, rb
    cdef int verdict
    if left.ref_depth == CIP_NO_ID:
        return 0
    if left.balance or right.balance:
        if not left.balance:
            return 1
        if not right.balance:
            return -1
        ra = CIP_CODE_R if left.balance > 0 else CIP_CODE_S
        rb = CIP_CODE_R if right.balance > 0 else CIP_CODE_S
        return _cip_aux_layer(ctx, a, b, CIP_AUX_PAIR, ra, rb)
    ra = CIP_CODE_S if _cip_aux_layer(ctx, a, a, CIP_AUX_PAIR, CIP_CODE_R, CIP_CODE_S) > 0 else CIP_CODE_R
    rb = CIP_CODE_S if _cip_aux_layer(ctx, b, b, CIP_AUX_PAIR, CIP_CODE_R, CIP_CODE_S) > 0 else CIP_CODE_R
    verdict = _cip_aux_layer(ctx, a, b, CIP_AUX_PAIR, ra, rb)
    if verdict:
        return verdict
    return _cip_aux_layer(ctx, a, b, CIP_AUX_PAIR, 3 - ra, 3 - rb)


cdef inline int _cip_aux_class(cip_ctx_t *ctx, uint32_t a, uint32_t b) except -2:
    """Geometry precedes the distinction between chiral and pseudo-asymmetric units."""
    cdef int verdict
    if ctx.has_axes:
        verdict = _cip_aux_layer(ctx, a, b, CIP_AUX_GEOMETRY, 0, 0)
        if verdict:
            return verdict
    return _cip_aux_layer(ctx, a, b, CIP_AUX_CLASS, 0, 0)


cdef int _cip_aux_compare(cip_ctx_t *ctx, uint32_t a, uint32_t b, uint32_t ref) except -3:
    """Compare constitutionally tied branches. Only a Rule 5 distinction has magnitude 2.

    A supplied reference orders siblings within a Rule 4b comparison. Outside that
    comparison each ligand selects its own reference from the leading chiral nodes.
    """
    cdef int verdict = _cip_aux_class(ctx, a, b)
    if verdict:
        return verdict
    if ref == CIP_CODE_R or ref == CIP_CODE_S:
        return _cip_aux_layer(ctx, a, b, CIP_AUX_PAIR, ref, ref)
    if ref == CIP_LIGAND:
        verdict = _cip_aux_pairs(ctx, a, b)
        if verdict:
            return verdict
    verdict = _cip_aux_layer(ctx, a, b, CIP_AUX_PSEUDO, 0, 0)
    if verdict or not ref:
        return verdict
    if ref == CIP_FIFTH_R or ref == CIP_FIFTH_S:
        return _cip_aux_layer(ctx, a, b, CIP_AUX_HAND, ref, ref)
    # Only a distinction reversed by exchanging *both* references is enantiomorphic.
    verdict = _cip_aux_layer(ctx, a, b, CIP_AUX_HAND, CIP_FIFTH_R, CIP_FIFTH_R)
    if verdict:
        if _cip_aux_layer(ctx, a, b, CIP_AUX_HAND, CIP_FIFTH_S, CIP_FIFTH_S) == -verdict:
            return 2 * verdict
        return verdict
    if ref == CIP_MARKED:
        return _cip_aux_layer(ctx, a, b, CIP_AUX_REFERENCE, ref, ref)
    return 0


cdef int _cip_aux_order(cip_ctx_t *ctx, uint32_t index, uint32_t first, uint32_t stop) except -1:
    """Order the real children of an occurrence for the given comparisons."""
    cdef cip_occ_t *occ = ctx.occ
    cdef cip_occ_t *root = &occ[index]
    cdef cip_occ_t *child
    cdef uint32_t k = index + 1, n = 0, j, prev, ref
    cdef uint32_t *order
    cdef int verdict
    while k < root.end:
        child = &occ[k]
        if ctx.atoms[child.atom].element != 1 or child.end != k + 1:
            for ref in range(first, stop):
                order = root.children[ref]
                j = n
                while j:
                    prev = order[j - 1]
                    verdict = cip_compare_nodes(ctx, occ[prev].down, child.down)
                    if not verdict:
                        verdict = _cip_aux_compare(ctx, prev, k, ref)
                    if verdict <= 0:
                        break
                    order[j] = prev
                    j -= 1
                order[j] = k
            n += 1
        k = child.end
    root.n_children = n
    return 0


cdef int _cip_aux_children(cip_ctx_t *ctx, uint32_t index) except -1:
    """Children equivalent through 4a contribute jointly to a reference. Among the groups
    in the nearest chiral sphere only the highest-ranking group contributes.
    """
    cdef cip_occ_t *occ = ctx.occ
    cdef cip_occ_t *root = &occ[index]
    cdef cip_occ_t *child
    cdef uint32_t k, i, lead = CIP_NO_ID
    _cip_aux_order(ctx, index, 0, CIP_MARKED)
    root.ref_depth = CIP_NO_ID
    root.balance = 0
    if root.code == CIP_CODE_R or root.code == CIP_CODE_S:
        root.ref_depth = 0
        root.balance = 1 if root.code == CIP_CODE_R else -1
        return 0
    for i in range(root.n_children):
        k = root.children[0][i]
        child = &occ[k]
        if child.ref_depth == CIP_NO_ID:
            continue
        if child.ref_depth + 1 < root.ref_depth:
            lead = k
            root.ref_depth = child.ref_depth + 1
            root.balance = child.balance
        elif child.ref_depth + 1 == root.ref_depth and not cip_compare_nodes(ctx, occ[lead].down, child.down):
            if not _cip_aux_class(ctx, lead, k):
                root.balance += child.balance
    return 0


cdef inline uint8_t _cip_tetra_code(uint8_t parity, uint32_t *order, bint pseudo) noexcept nogil:
    if translate_parity(parity, order) == CIP_R_PARITY:
        return CIP_CODE_PSEUDO_R if pseudo else CIP_CODE_R
    return CIP_CODE_PSEUDO_S if pseudo else CIP_CODE_S


cdef uint8_t _cip_rank_code(uint8_t parity, uint32_t *rank, bint pseudo) noexcept nogil:
    """Each rank counts the directions ahead of it. Require a complete permutation."""
    cdef uint32_t i, mask = 0
    cdef uint32_t order[4]
    for i in range(4):
        if rank[i] >= 4 or mask & (1u << rank[i]):
            return 0
        mask |= 1u << rank[i]
        order[rank[i]] = i
    return _cip_tetra_code(parity, order, pseudo)


cdef uint8_t _cip_reference_code(cip_ctx_t *ctx, uint32_t index, uint32_t *branch, uint32_t *rank,
                                 uint8_t parity, bint pseudo) except? 0:
    """Sequence Rule 6 (Hanson et al., doi:10.1021/acs.jcim.8b00392).

    Mark one atom of the leading tied group. The mark follows it along every ring
    path. Require the same descriptor for every permitted choice of reference, so
    neither atom numbering nor a free interchange can decide the configuration.
    """
    cdef cip_occ_t *occ = ctx.occ
    cdef uint32_t trial[4]
    cdef uint32_t i, j, k, ref, first = 0, top = 0
    cdef uint8_t result = 0, code
    cdef int verdict
    for i in range(4):
        if not rank[i]:
            top += 1
    if top == 1:
        first = 1
    for ref in range(4):
        if rank[ref] != first:
            continue
        if branch[ref] == CIP_NO_ID:
            return 0
        ctx.reference_atom = occ[branch[ref]].atom
        k = occ[index].end
        while k > index + 1:
            k -= 1
            _cip_spend(ctx)
            _cip_aux_order(ctx, k, CIP_MARKED, CIP_AUX_ORDERS)
        for i in range(4):
            trial[i] = rank[i]
            for j in range(i):
                if rank[i] != rank[j]:
                    continue
                if branch[i] == CIP_NO_ID or branch[j] == CIP_NO_ID:
                    return 0
                verdict = _cip_aux_layer(ctx, branch[i], branch[j], CIP_AUX_REFERENCE, CIP_MARKED, CIP_MARKED)
                if not verdict:
                    return 0
                if verdict < 0:
                    trial[j] += 1
                else:
                    trial[i] += 1
        code = _cip_rank_code(parity, trial, pseudo)
        if not code or (result and result != code):
            return 0
        result = code
    return result


cdef inline uint32_t _cip_occ_child(cip_occ_t *occ, uint32_t index, uint32_t atom) noexcept nogil:
    cdef uint32_t k = index + 1, end = occ[index].end
    while k < end:
        if occ[k].atom == atom:
            return k
        k = occ[k].end
    return CIP_NO_ID


cdef uint32_t _cip_occ_branch(cip_ctx_t *ctx, uint32_t index, uint32_t atom, uint32_t *branch) except? CIP_NO_ID:
    """Constitutional node of a direction and its outward real occurrence, if any."""
    cdef cip_occ_t *occ = ctx.occ
    cdef uint32_t parent = occ[index].parent
    cdef uint32_t k, back
    branch[0] = CIP_NO_ID
    if atom == SU_NO_REF:
        return CIP_NO_ID
    if parent != CIP_NO_ID and occ[parent].atom == atom:
        return occ[index].up
    k = _cip_occ_child(occ, index, atom)
    if k != CIP_NO_ID:
        branch[0] = k
        return occ[k].down
    # A ring closure has a duplicate in place of the real atom.
    k = parent
    back = 2
    while k != CIP_NO_ID and occ[k].atom != atom:
        k = occ[k].parent
        back += 1
    if k == CIP_NO_ID:
        raise OverflowError('CIP stereo reference missing from its digraph')
    return cip_intern_dup(ctx, atom, back)


cdef dict _cip_aux_units(Structure structure, cip_ctx_t *ctx, dict tetra):
    """Index tetrahedral sites and both terminals of each double bond or cumulene."""
    cdef stereo_unit_t *units = structure_stereo_units(structure)
    cdef stereo_unit_t *u
    cdef uint32_t i, a = SU_NO_REF, b = SU_NO_REF
    cdef dict axes = {}
    for i in range(structure_stereo_unit_count(structure)):
        u = &units[i]
        if _list_has_two_unnamed(u):
            continue
        if u.kind == SU_TETRA:
            if not _anchor_is_protic(ctx.atoms, u):
                tetra[u.anchor] = i
            continue
        if u.kind != SU_CIS_TRANS and u.kind != SU_ALLENE:
            continue
        if u.spare & SU_SHIFTABLE or _labile_double_bond(ctx.atoms, ctx.ptr, ctx.edges, u):
            continue
        if stereo_unit_owners(ctx.atoms, ctx.ptr, ctx.edges, u, &a, &b) == 2:
            axes[a] = (i, b, 0)
            axes[b] = (i, a, 2)
    return axes


cdef int _cip_aux_end(cip_ctx_t *ctx, uint32_t index, stereo_unit_t *u, uint32_t offset) except -3:
    """Priority of the two substituents at this end, in the occurrence's frame."""
    cdef uint32_t a = CIP_NO_ID, b = CIP_NO_ID
    cdef uint32_t x = _cip_occ_branch(ctx, index, u.refs[offset], &a)
    cdef uint32_t y = _cip_occ_branch(ctx, index, u.refs[offset + 1], &b)
    cdef int verdict = _cip_cmp_direction(ctx, x, y)
    if not verdict and a != CIP_NO_ID and b != CIP_NO_ID:
        return _cip_aux_compare(ctx, a, b, CIP_LIGAND)
    return verdict


cdef int _cip_aux_axis(cip_ctx_t *ctx, uint32_t index, stereo_unit_t *u, tuple axis, uint8_t parity) except -1:
    """Attach the axis to the nearer terminal when the whole chain lies on this path.

    A double bond normally contributes Z/E under Rule 3. If just one end reverses
    priority on reflection it contributes seqCis/seqTrans under Rule 5 (P-93.5.1.4.2.2).
    M/P on an allene enter the same like/unlike comparisons as R/S.
    """
    cdef cip_occ_t *occ = ctx.occ
    cdef cip_occ_t *near = &occ[index]
    cdef uint32_t target = <uint32_t> axis[1], offset = <uint32_t> axis[2]
    cdef uint32_t k = index, atom = near.atom, prev = SU_NO_REF, nxt
    cdef int left, right
    cdef bint reverses
    while atom != target:
        nxt = _chain_next(ctx.ptr, ctx.edges, atom, prev)
        k = _cip_occ_child(occ, k, nxt)
        if k == CIP_NO_ID:
            return 0
        prev = atom
        atom = nxt
    left = _cip_aux_end(ctx, index, u, offset)
    right = _cip_aux_end(ctx, k, u, 2 - offset)
    if not left or not right:
        return 0
    if (left > 0) != (right > 0):
        parity = 3 - parity
    reverses = (left == 2 or left == -2) != (right == 2 or right == -2)
    if u.kind == SU_CIS_TRANS:
        if reverses:
            near.code = CIP_CODE_R if parity == 2 else CIP_CODE_S
        else:
            near.geometry = parity
    else:
        # In priority order (near high, near low, far high, far low), placing
        # near high at twelve o'clock and far high at nine gives M, even parity.
        if reverses:
            near.code = CIP_CODE_PSEUDO_R if parity == 1 else CIP_CODE_PSEUDO_S
        else:
            near.code = CIP_CODE_R if parity == 1 else CIP_CODE_S
    return 0


cdef uint8_t _cip_aux_tetra(cip_ctx_t *ctx, uint32_t index, stereo_unit_t *u, uint8_t parity) except? 0:
    """Rank all six pairs of directions at a configured occurrence.

    A Rule 5 pair reverses on reflection. One such transposition cancels the parity
    inversion (lowercase), while two leave a reflection-sensitive descriptor (uppercase).
    """
    cdef uint32_t ids[4]
    cdef uint32_t branch[4]
    cdef uint32_t rank[4]
    cdef uint32_t i, j, ties = 0
    cdef bint pseudo = False
    cdef int verdict
    for i in range(4):
        rank[i] = 0
        ids[i] = _cip_occ_branch(ctx, index, u.refs[i], &branch[i])
    for i in range(4):
        for j in range(i):
            verdict = _cip_cmp_direction(ctx, ids[i], ids[j])
            if not verdict:
                if branch[i] == CIP_NO_ID or branch[j] == CIP_NO_ID:
                    return 0
                verdict = _cip_aux_compare(ctx, branch[i], branch[j], CIP_LIGAND)
                if not verdict:
                    ties += 1
                    continue
                if verdict == 2 or verdict == -2:
                    pseudo = not pseudo
            if verdict < 0:
                rank[j] += 1
            else:
                rank[i] += 1
    if ties > 1:                          # 2+2, 3+1 or four equivalent directions
        return _cip_reference_code(ctx, index, branch, rank, parity, pseudo)
    if ties:
        return 0
    return _cip_rank_code(parity, rank, pseudo)


cdef uint8_t _cip_aux_sweep(cip_ctx_t *ctx, Structure structure, dict tetra, dict axes, dict choices,
                            uint32_t trial) except? 0:
    """Label descendants before their parents. An open site is one choice across all
    its occurrences, including the opposite approaches to a ring or an axis. Only add
    it if its directions can be ranked in this digraph. Its own parity cannot affect
    that ranking. A later trial can expose more choices higher up the tree.
    """
    cdef uint32_t i = ctx.n_occ, bit
    cdef cip_occ_t *occ
    cdef stereo_unit_t *units = structure_stereo_units(structure)
    cdef stereo_unit_t *u
    cdef uint8_t given, parity
    cdef object slot
    cdef tuple axis
    while i:
        i -= 1
        _cip_spend(ctx)
        occ = &ctx.occ[i]
        occ.code = 0
        occ.geometry = 0
        slot = tetra.get(occ.atom)
        axis = axes.get(occ.atom) if ctx.has_axes else None
        if slot is not None or axis is not None:
            u = &units[<uint32_t> (slot if slot is not None else axis[0])]
            given = structure_parity_at(structure, u.anchor)
            bit = 0 if given else <uint32_t> choices.get(u.anchor, 0)
            parity = given if given else (2 if trial & bit else 1)
            if slot is not None:
                occ.code = _cip_aux_tetra(ctx, i, u, parity)
            else:
                _cip_aux_axis(ctx, i, u, axis, parity)
            if not given and not bit and (occ.code or occ.geometry):
                # Every completion requires at least one visit per occurrence. This
                # check bounds the shift as well as the search (CIP_WORK_MAX < 2**31).
                if (<uint64_t> ctx.n_occ << (len(choices) + 1)) > CIP_WORK_MAX:
                    raise OverflowError('CIP site has too many unspecified configurations')
                choices[u.anchor] = 1u << len(choices)
        if i:
            _cip_aux_children(ctx, i)
    return ctx.occ[0].code


cdef uint8_t _cip_auxiliary(cip_ctx_t *ctx, Structure structure, uint32_t anchor) except? 0:
    """Unfold only for a constitutional tie. An unspecified configuration cannot
    rank as a nonstereogenic unit. Require agreement over all of its completions.
    """
    cdef uint32_t i, node, trial = 0
    cdef cip_occ_t *occ
    cdef uint8_t result = 0, code
    cdef dict tetra = {}, choices = {}
    cdef dict axes = _cip_aux_units(structure, ctx, tetra)
    ctx.has_axes = bool(axes)
    ctx.n_occ = 0
    ctx.parent_occ = CIP_NO_ID
    try:
        node = cip_subtree(ctx, anchor, CIP_NO_ID, 1, 0)
        if ctx.node[node].flags & CIP_NODE_UNDECIDABLE or not ctx.n_occ:
            return 0
        ctx.occ[0].up = CIP_NO_ID
        for i in range(1, ctx.n_occ):
            occ = &ctx.occ[i]
            occ.up = _cip_inward(ctx, occ)
        while trial < 1u << len(choices):
            code = _cip_aux_sweep(ctx, structure, tetra, axes, choices, trial)
            if not code or (result and code != result):
                return 0
            result = code
            trial += 1
        return result
    finally:
        ctx.n_occ = CIP_NO_ID


cdef uint8_t cip_assign_tetra(cip_ctx_t *ctx, Structure structure, stereo_unit_t *u, uint8_t parity) except? 0:
    """Compute a descriptor from this configuration, or 0 for an unresolved ranking."""
    cdef uint32_t order[4]
    cdef int result = cip_rank_directions(ctx, u, order)
    if result == CIP_TIE:
        return _cip_auxiliary(ctx, structure, u.anchor)
    if result == CIP_UNKNOWN:
        return 0
    return _cip_tetra_code(parity, order, False)
