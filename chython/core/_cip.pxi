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
# CIP DESCRIPTOR ASSIGNMENT.  `_stereo.pxi` says which sites can carry a configuration and stores the
# parity; this fragment says which letter the configuration is called.
#
# RULES.md 1.5 governs and is not restated here.  Three of its consequences shape every function below:
# a stored descriptor is never read as an input, the aromatic form is ranked as it stands rather than
# kekulised, and a site this fragment cannot decide is refused rather than guessed.
#
# Rules 1a, 1b and 2 use the shared digraph below. For a constitutional tie, _cip_auxiliary.pxi
# distinguishes occurrences of the same node on different paths.

# A ring system is the connected component of the ring-bond subgraph.  It bounds the visited-mask half
# of a digraph node's key: outside a ring system a branch cannot depend on the path that reached it, so
# a wider mask would be untested width.  Union-find over ring bonds, the same shape as the ring-system
# count in `_descriptors.pxi`.
cdef inline uint32_t _cip_uf_find(uint32_t *parent, uint32_t i) noexcept nogil:
    while parent[i] != i:
        parent[i] = parent[parent[i]]
        i = parent[i]
    return i


cdef int cip_ring_systems(Structure structure, uint32_t *out) except -1:
    """1-based ring-system id per atom slot, 0 for an atom on no ring.  Returns the system count.

    `out` is caller-supplied and atom_count wide.  `HE_IN_RING` is what makes this a scan rather than a
    perception: `mark_bridges` set the bit on seal, so a bridge -- the bond between bicyclohexyl's two
    rings -- fuses nothing.
    """
    cdef uint32_t n = structure.header.atom_count
    cdef uint32_t *ptr = csr_ptr(structure)
    cdef halfedge_t *edges = csr_edges(structure)
    cdef uint32_t i, k, ra, rb, systems = 0
    cdef uint32_t *parent = <uint32_t *> malloc(<size_t> (n if n else 1) * sizeof(uint32_t))
    if parent is NULL:
        raise MemoryError()
    try:
        for i in range(n):
            parent[i] = i
            out[i] = 0
        for i in range(n):
            for k in range(ptr[i], ptr[i + 1]):
                if edges[k].flags & HE_IN_RING:
                    ra = _cip_uf_find(parent, i)
                    rb = _cip_uf_find(parent, edges[k].to)
                    if ra != rb:
                        parent[ra] = rb
        # dense 1-based ids, assigned in first-appearance order of each root
        for i in range(n):
            for k in range(ptr[i], ptr[i + 1]):
                if edges[k].flags & HE_IN_RING:
                    ra = _cip_uf_find(parent, i)
                    if out[ra] == 0:
                        systems += 1
                        out[ra] = systems
                    out[i] = out[ra]
                    break
    finally:
        free(parent)
    return <int> systems


# THE RANK WORD.  One uint64_t per digraph node, compared as an integer so a rule-1 step is a word
# compare rather than a struct compare.  Higher word ranks higher.  The field widths are the domain and
# are stated once, here (RULES.md 6.1).
DEF CIP_Z_SHIFT     = 48     # bits 63-48: atomic number x CIP_Z_SCALE
DEF CIP_Z_SCALE     = 6      # a mancude duplicate carries the MEAN over at most 3 partners, and x6
                             # makes every such mean an integer in the same field
DEF CIP_REAL_BIT    = 47     # bit 47: 1 real atom, 0 duplicate -- rule 1b, above the back count
DEF CIP_BACK_SHIFT  = 32     # bits 46-32: spheres from the duplicate UP TO the atom it duplicates
DEF CIP_BACK_MAX    = 0x7fff
DEF CIP_MASS_SCALE  = 1000   # bits 31-0: mass in millidaltons -- rule 2
DEF CIP_RULES       = 3      # 1a, 1b, 2: each is exhausted over the whole digraph before the next is read


cdef inline uint64_t cip_word_of(uint32_t z, uint32_t isotope, bint duplicate,
                                 uint32_t back) noexcept nogil:
    """The rule-1a/1b/2 key of one digraph node.  See the DEF block above for the layout.

    RULE 1B IS ENCODED RELATIVE, NOT ABSOLUTE, and that choice is what keeps the digraph shared.  A
    duplicate ranks by the root distance of the atom it duplicates -- nearer the root ranks higher -- and
    `back` is how many spheres UP the path that atom sits from the duplicate itself: 0 for the duplicate
    a double bond adds (it duplicates its own neighbour), 2 for the duplicate of the parent across a
    multiple bond, and the length of the jump for a ring closure.  Two nodes are only ever compared at
    equal sphere (the comparator advances both frontiers in lockstep), where a larger `back` is exactly a
    smaller absolute distance, so the ordering is the absolute one.  Storing the absolute distance
    instead would make one cyclohexyl branch intern differently at every depth it hangs from.

    A REAL atom passes back 0, and its bit 47 puts it above every duplicate of the same element
    regardless of the field.  `word == 0` is reserved for the phantom the comparator pads a short child
    group with, which is why z 0 never reaches here.

    `element_mass` takes isotope 0 to mean the abundance-weighted average, which is what an atom with no
    stated isotope carries, so rule 2 needs no special case for it.  It answers 0 for an element with no
    measured mass in `isotopes.tsv`; rule 2 is then blind between two such atoms of one element, which
    is the correct outcome -- there is no mass to rank them by -- and the rule 1a/1b fields above are
    unaffected.
    """
    cdef uint32_t b = back if back < CIP_BACK_MAX else CIP_BACK_MAX
    cdef uint64_t w = (<uint64_t> z * CIP_Z_SCALE) << CIP_Z_SHIFT
    if not duplicate:
        w |= (<uint64_t> 1) << CIP_REAL_BIT
    w |= (<uint64_t> b) << CIP_BACK_SHIFT
    w |= <uint64_t> <uint32_t> round(element_mass(z, isotope) * CIP_MASS_SCALE)
    return w


cdef inline uint64_t cip_rank_word(atom_t *a, bint duplicate, uint32_t back) noexcept nogil:
    return cip_word_of(a.element, a.isotope, duplicate, back)


cdef inline uint64_t cip_rule_word(uint64_t word, uint32_t rule) noexcept nogil:
    """The part of `word` rule `rule` reads: 0 the atomic number (1a), 1 that and the duplicate fields (1b),
    2 all of it, mass included (2).  A rule reaches past the whole digraph only on a tie of the one before."""
    if rule == 0:
        return word & ((<uint64_t> 0xffff) << CIP_Z_SHIFT)
    if rule == 1:
        return word & ((<uint64_t> 0xffffffff) << CIP_BACK_SHIFT)
    return word


# THE SHARED DIGRAPH.  CIP's hierarchical digraph is a tree over simple paths, which is what makes it
# exponential and per-centre.  Three things make it one DAG per molecule instead: nodes are hash-consed on
# their FULL key, so identical branches are one node; the key is depth-invariant (see `cip_word_of`), so a
# branch hanging further out is still the same node; and a branch entered across a bridge is built once
# (`ctx.bridge`), since no path can reach back across a bridge.  Without the last, every ring on the way
# out doubles the walk beyond it: two laps per ring, 2^k for k rings in series.
DEF CIP_NO_ID = 0xffffffff
DEF CIP_NODE_INIT = 256      # node pool, child pool and intern table all start from this and double
DEF CIP_DEPTH_MAX = 1024     # a branch deeper than this refuses rather than recursing on.  Depth is
                             # bounded by the longest simple path, so this is a stack guard and not a
                             # chemistry bound: no shipped corpus reaches it
DEF CIP_KIDS_MAX = 8         # children of one node: real neighbours, the duplicates their orders add,
                             # the parent's duplicates and the implicit hydrogens.  A sulfate sulfur
                             # entered from a double-bonded oxygen reaches 5; above 8 the site refuses
DEF CIP_NODE_UNDECIDABLE = 1 # order 4 or 8 in this node's bonds, an unknown hydrogen count, or the
                             # same anywhere below it
DEF CIP_MEMO_INIT = 1024     # comparison verdicts; a steroid's centres re-ask the same pairs
DEF CIP_MEMO_ABSENT = 2      # not a verdict: the three verdicts are -1, 0 and 1
DEF CIP_WORK_MAX = 100000    # node expansions plus comparator pairs one site may spend before it refuses.
                             # A guard against fused systems whose simple paths are exponential in their
                             # cyclomatic number (perhydro-circumcoronene); the worst site of 115k chiral
                             # drug-like records spends 4562.  The count is what the site did after what
                             # earlier sites cached, so near the bound which site refuses can follow unit
                             # order -- a refusal, never another letter

# All bits set, and a `cdef` rather than a `DEF` because a 64-bit literal of this width is a Python int
# to Cython, which cannot be compared under nogil.  No node pair can spell it: both ids would have to be
# CIP_NO_ID, and CIP_NO_ID is never a node.
cdef uint64_t CIP_MEMO_EMPTY = <uint64_t> -1


cdef struct cip_node_t:
    uint64_t word            # cip_word_of: rules 1a, 1b, 2
    uint32_t first_child     # index into ctx.child; equals ctx.n_child when n_children is 0
    uint32_t n_children
    uint8_t flags            # CIP_NODE_UNDECIDABLE.  PART OF THE INTERN KEY
    uint8_t ordered          # bit r: ctx.corder[r][first_child ...] holds the priority order through rule r


# Real occurrences in a single rooted digraph, in preorder. The subtree of i occupies [i, end).
# The order of equivalent siblings depends on the reference used for pairing.
DEF CIP_AUX_ORDERS = 6       # ordinary, 4b with R/S, 5 with R/S, 6 with a marked atom


cdef struct cip_occ_t:
    uint32_t atom
    uint32_t parent
    uint32_t end
    uint32_t down            # interned constitutional node in the outward direction
    uint32_t up              # the same digraph viewed back towards the root
    uint32_t children[CIP_AUX_ORDERS][CIP_KIDS_MAX]
    uint32_t n_children
    uint32_t a               # paired breadth-first queue, reused at each comparison
    uint32_t b
    uint32_t ref_depth       # first chiral sphere, or CIP_NO_ID
    int32_t balance          # R count minus S count in the leading equivalence class there
    uint8_t code             # auxiliary descriptor in this digraph
    uint8_t geometry         # Rule 3 at a proximal terminal, 2 for Z and 1 for E


# The context is C pointers only, never the `Structure` object: a struct holding an extension type would
# need refcounting this fragment has no way to do, and `pinned_search_t` next door is the precedent.  One
# context per molecule, shared by every unit in it -- that sharing is the whole point.
cdef struct cip_ctx_t:
    uint32_t n               # atom count
    uint32_t *ptr            # csr_ptr
    halfedge_t *edges        # csr_edges
    atom_t *atoms
    uint32_t *ring_system    # per atom, cip_ring_systems
    uint8_t *on_path         # per atom: 1 while the walk holds it, for expansion clause 4
    uint32_t *path_depth     # per atom: the sphere it sits at on the current path, for rule 1b's back
    uint32_t *bridge         # per half-edge: the branch across a non-ring bond, CIP_NO_ID until built
    uint64_t work            # this site's spend against CIP_WORK_MAX; `cip_rank_directions` zeroes it
    cip_node_t *node         # the interned node pool
    uint32_t *child          # child-id runs in the canonical intern order, indexed by node.first_child
    uint32_t *corder[CIP_RULES]  # the same runs in priority order through rule r, filled lazily
    uint32_t *bucket         # open-addressed intern table, CIP_NO_ID for empty
    uint32_t mask            # bucket count - 1; always a power of two minus one
    uint32_t n_nodes
    uint32_t cap_nodes
    uint32_t n_child
    uint32_t cap_child
    uint64_t *memo_key       # comparison verdicts, keyed (rule << 62) | (a << 32) | b
    int8_t *memo_val
    uint32_t memo_mask
    uint32_t n_memo
    uint64_t *mancude        # per atom, NULL until `cip_ctx_mancude`: see CIP_MANCUDE_NONE below
    uint32_t *mancude_sole   # per atom: the one partner every Kekule structure gives it, or CIP_NO_ID
    cip_occ_t *occ           # scratch for one tied site, reused across sites
    uint32_t n_occ           # CIP_NO_ID disables occurrence recording
    uint32_t cap_occ
    uint32_t parent_occ
    uint32_t reference_atom   # Rule 6, local to a comparison
    bint has_axes             # Rule 3 needs a configured double bond in this digraph


cdef void cip_ctx_free(cip_ctx_t *ctx) noexcept:
    """Safe on a partly built context, so `cip_ctx_init` has one failure path rather than six."""
    cdef uint32_t r
    free(ctx.ring_system)
    free(ctx.on_path)
    free(ctx.path_depth)
    free(ctx.bridge)
    free(ctx.node)
    free(ctx.child)
    for r in range(CIP_RULES):
        free(ctx.corder[r])
        ctx.corder[r] = NULL
    free(ctx.bucket)
    free(ctx.memo_key)
    free(ctx.memo_val)
    free(ctx.mancude)
    free(ctx.mancude_sole)
    PyMem_Free(ctx.occ)
    ctx.occ = NULL
    ctx.memo_key = NULL
    ctx.memo_val = NULL
    ctx.mancude = NULL
    ctx.mancude_sole = NULL
    ctx.ring_system = NULL
    ctx.on_path = NULL
    ctx.path_depth = NULL
    ctx.bridge = NULL
    ctx.node = NULL
    ctx.child = NULL
    ctx.bucket = NULL


cdef int cip_ctx_init(cip_ctx_t *ctx, Structure structure) except -1:
    """One context per molecule: the pointers the walk reads, and the pools it fills."""
    cdef uint32_t i, r
    cdef bint missing = False
    cdef uint32_t n = structure.header.atom_count
    cdef size_t span = <size_t> (n if n else 1)
    cdef uint32_t n_half = csr_ptr(structure)[n]
    ctx.n = n
    ctx.work = 0
    ctx.occ = NULL
    ctx.n_occ = CIP_NO_ID
    ctx.cap_occ = 0
    ctx.parent_occ = CIP_NO_ID
    ctx.mancude = NULL
    ctx.mancude_sole = NULL
    ctx.ptr = csr_ptr(structure)
    ctx.edges = csr_edges(structure)
    ctx.atoms = structure.atoms()
    ctx.n_nodes = 0
    ctx.n_child = 0
    ctx.cap_nodes = CIP_NODE_INIT
    ctx.cap_child = CIP_NODE_INIT * 4
    ctx.mask = CIP_NODE_INIT * 2 - 1
    ctx.ring_system = <uint32_t *> malloc(span * sizeof(uint32_t))
    ctx.on_path = <uint8_t *> calloc(span, sizeof(uint8_t))
    ctx.path_depth = <uint32_t *> calloc(span, sizeof(uint32_t))
    ctx.bridge = <uint32_t *> malloc(<size_t> (n_half if n_half else 1) * sizeof(uint32_t))
    ctx.node = <cip_node_t *> malloc(<size_t> ctx.cap_nodes * sizeof(cip_node_t))
    ctx.child = <uint32_t *> malloc(<size_t> ctx.cap_child * sizeof(uint32_t))
    for r in range(CIP_RULES):
        ctx.corder[r] = <uint32_t *> malloc(<size_t> ctx.cap_child * sizeof(uint32_t))
        missing = missing or ctx.corder[r] is NULL
    ctx.bucket = <uint32_t *> malloc(<size_t> (ctx.mask + 1) * sizeof(uint32_t))
    ctx.n_memo = 0
    ctx.memo_mask = CIP_MEMO_INIT - 1
    ctx.memo_key = <uint64_t *> malloc(<size_t> CIP_MEMO_INIT * sizeof(uint64_t))
    ctx.memo_val = <int8_t *> malloc(<size_t> CIP_MEMO_INIT * sizeof(int8_t))
    if (ctx.ring_system is NULL or ctx.on_path is NULL or ctx.path_depth is NULL or ctx.bridge is NULL
            or ctx.node is NULL or ctx.child is NULL or missing or ctx.bucket is NULL
            or ctx.memo_key is NULL or ctx.memo_val is NULL):
        cip_ctx_free(ctx)
        raise MemoryError()
    for i in range(ctx.mask + 1):
        ctx.bucket[i] = CIP_NO_ID
    for i in range(CIP_MEMO_INIT):
        ctx.memo_key[i] = CIP_MEMO_EMPTY
    for i in range(n_half):
        ctx.bridge[i] = CIP_NO_ID
    cip_ring_systems(structure, ctx.ring_system)
    return 0


# THE MANCUDE DUPLICATE (P-92.1.4.4).  An aromatic bond is ranked as it stands (RULES.md 1.5): every bond
# of a ring system counts once, and an atom some Kekule structure gives a ring double bond gets ONE
# duplicate, whose atomic number and mass are the plain mean over the DISTINCT partners those structures
# give it -- not weighted by how many structures pick each.  Naphthalene C1 duplicates (C2 + C8a) / 2,
# isoquinoline C1 (N2 + C8a) / 2.  `ctx.mancude[n]`, filled by `cip_ctx_mancude`:
#
#   CIP_MANCUDE_NONE      no mancude duplicate: off every aromatic system, or a lone-pair donor in one
#   CIP_MANCUDE_UNKNOWN   the system has no Kekule structure this fragment can trust: the site refuses
#   anything else         the duplicate's word without its back count: the mean z and mean mass
#
# NULL refuses every aromatic bond; every caller fills it (`assign_cip`, `canonicalize_stereo_groups`, the
# probes), so the two passes that read a ranking agree on it.
DEF CIP_MANCUDE_NONE = 0
cdef uint64_t CIP_MANCUDE_UNKNOWN = <uint64_t> -1


cdef int cip_ctx_mancude(cip_ctx_t *ctx, dict partners) except -1:
    """Fill `ctx.mancude` from `arom_kekule_partners`: `{slot: set of partner slots}`, None refused."""
    cdef uint32_t i, p, total
    cdef double z, mass
    cdef object slot, tally, partner
    cdef size_t span = <size_t> (ctx.n if ctx.n else 1)
    ctx.mancude = <uint64_t *> calloc(span, sizeof(uint64_t))
    ctx.mancude_sole = <uint32_t *> malloc(span * sizeof(uint32_t))
    if ctx.mancude is NULL or ctx.mancude_sole is NULL:
        raise MemoryError()
    for i in range(ctx.n):
        ctx.mancude_sole[i] = CIP_NO_ID
    for slot, tally in partners.items():
        i = <uint32_t> slot
        if tally is None:
            ctx.mancude[i] = CIP_MANCUDE_UNKNOWN
            continue
        if not tally:
            continue
        z = 0.
        mass = 0.
        p = CIP_NO_ID
        for partner in tally:
            p = <uint32_t> partner
            z += ctx.atoms[p].element
            mass += element_mass(ctx.atoms[p].element, ctx.atoms[p].isotope)
        total = <uint32_t> len(tally)
        if total == 1:
            ctx.mancude_sole[i] = p
        ctx.mancude[i] = ((<uint64_t> round(z * CIP_Z_SCALE / total)) << CIP_Z_SHIFT) | \
            <uint64_t> <uint32_t> round(mass * CIP_MASS_SCALE / total)
    return 0


# A hash only picks a bucket; every candidate is compared on the FULL key, so a collision costs one probe
# and can never hand back a wrong id.  That is what lets the comparator treat `id_a == id_b` as a proof of
# structural identity rather than as a gamble on a digest.
cdef inline uint64_t _cip_hash(uint64_t word, uint8_t flags, uint32_t *kids,
                               uint32_t n_kids) noexcept nogil:
    """FNV-1a over the whole key."""
    cdef uint64_t h = <uint64_t> 0xcbf29ce484222325
    cdef uint64_t prime = <uint64_t> 0x100000001b3
    cdef uint32_t i, b
    for b in range(8):
        h = (h ^ ((word >> (8 * b)) & 0xff)) * prime
    h = (h ^ <uint64_t> flags) * prime
    for i in range(n_kids):
        h = (h ^ <uint64_t> kids[i]) * prime
    return h


cdef int _cip_reserve(cip_ctx_t *ctx, uint32_t n_kids) except -1:
    """Room for one more node and its children, and a bucket table under 70% load.

    CALLED BEFORE THE PROBE, not after it: a rehash moves every bucket, so a slot computed first and
    used after a growth would write the new node into the wrong place.
    """
    cdef uint32_t i, id_, slot, cap, r
    cdef cip_node_t *node
    cdef uint32_t *child
    cdef uint32_t *bucket
    if ctx.n_nodes + 1 > ctx.cap_nodes:
        cap = ctx.cap_nodes * 2
        node = <cip_node_t *> realloc(ctx.node, <size_t> cap * sizeof(cip_node_t))
        if node is NULL:
            raise MemoryError()
        ctx.node = node
        ctx.cap_nodes = cap
    if ctx.n_child + n_kids > ctx.cap_child:
        cap = ctx.cap_child * 2
        while cap < ctx.n_child + n_kids:
            cap *= 2
        child = <uint32_t *> realloc(ctx.child, <size_t> cap * sizeof(uint32_t))
        if child is NULL:
            raise MemoryError()
        ctx.child = child
        for r in range(CIP_RULES):
            child = <uint32_t *> realloc(ctx.corder[r], <size_t> cap * sizeof(uint32_t))
            if child is NULL:
                raise MemoryError()
            ctx.corder[r] = child
        ctx.cap_child = cap
    if (ctx.n_nodes + 1) * 10 > (ctx.mask + 1) * 7:
        cap = (ctx.mask + 1) * 2
        bucket = <uint32_t *> malloc(<size_t> cap * sizeof(uint32_t))
        if bucket is NULL:
            raise MemoryError()
        for i in range(cap):
            bucket[i] = CIP_NO_ID
        free(ctx.bucket)
        ctx.bucket = bucket
        ctx.mask = cap - 1
        for id_ in range(ctx.n_nodes):
            slot = <uint32_t> (_cip_hash(ctx.node[id_].word, ctx.node[id_].flags,
                                         &ctx.child[ctx.node[id_].first_child],
                                         ctx.node[id_].n_children) & ctx.mask)
            while ctx.bucket[slot] != CIP_NO_ID:
                slot = (slot + 1) & ctx.mask
            ctx.bucket[slot] = id_
    return 0


cdef uint32_t cip_intern(cip_ctx_t *ctx, uint64_t word, uint8_t flags, uint32_t *kids,
                         uint32_t n_kids) except? CIP_NO_ID:
    """The id of the node `(word, flags, kids)`, created once and returned to every later request.

    `kids` must already be in the canonical order `_cip_sort_ids_desc` fixes, or two spellings of one
    node would intern twice.
    """
    cdef uint64_t h
    cdef uint32_t slot, id_, i
    cdef bint same
    _cip_reserve(ctx, n_kids)
    h = _cip_hash(word, flags, kids, n_kids)
    slot = <uint32_t> (h & ctx.mask)
    while True:
        id_ = ctx.bucket[slot]
        if id_ == CIP_NO_ID:
            break
        if (ctx.node[id_].word == word and ctx.node[id_].flags == flags and
                ctx.node[id_].n_children == n_kids):
            same = True
            for i in range(n_kids):
                if ctx.child[ctx.node[id_].first_child + i] != kids[i]:
                    same = False
                    break
            if same:
                return id_
        slot = (slot + 1) & ctx.mask
    id_ = ctx.n_nodes
    if id_ >= (1u << 30):
        raise OverflowError('CIP digraph past 2^30 nodes')     # the memo key packs the rule above 30-bit ids
    ctx.node[id_].word = word
    ctx.node[id_].flags = flags
    ctx.node[id_].ordered = 0
    ctx.node[id_].first_child = ctx.n_child
    ctx.node[id_].n_children = n_kids
    for i in range(n_kids):
        ctx.child[ctx.n_child + i] = kids[i]
    ctx.n_child += n_kids
    ctx.n_nodes += 1
    ctx.bucket[slot] = id_
    return id_


cdef inline uint32_t cip_intern_dup(cip_ctx_t *ctx, uint32_t atom,
                                    uint32_t back) except? CIP_NO_ID:
    """A duplicate of `atom`, childless, `back` spheres below the atom it stands for -- see
    `cip_word_of` for why that count and not an absolute distance."""
    return cip_intern(ctx, cip_word_of(ctx.atoms[atom].element, ctx.atoms[atom].isotope, True, back),
                      0, NULL, 0)


cdef inline uint32_t cip_intern_hydrogen(cip_ctx_t *ctx) except? CIP_NO_ID:
    """An implicit hydrogen: a REAL childless atom, since the count in the arena stands for atoms the
    molecule has and not for phantoms."""
    return cip_intern(ctx, cip_word_of(1, 0, False, 0), 0, NULL, 0)


cdef inline int _cip_spend(cip_ctx_t *ctx) except -1:
    """One unit of the site's CIP_WORK_MAX.  Raises OverflowError, the refusal the other caps take."""
    ctx.work += 1
    if ctx.work > CIP_WORK_MAX:
        raise OverflowError('CIP site spent more than %d steps' % CIP_WORK_MAX)
    return 0


cdef uint32_t cip_across(cip_ctx_t *ctx, uint32_t atom, uint32_t k, uint32_t depth) except? CIP_NO_ID:
    """The branch across half-edge `k` of `atom`, entered at sphere `depth`: `ctx.bridge` across a bridge.

    A bridge's far side holds no atom of the path that reached it, so clause 4 never fires there and the
    branch is the same node whichever path asks; inside a ring system it is path-dependent and rebuilt.
    """
    cdef uint32_t kid
    if ctx.n_occ != CIP_NO_ID or ctx.edges[k].flags & HE_IN_RING:
        return cip_subtree(ctx, ctx.edges[k].to, atom, ctx.edges[k].order, depth)
    kid = ctx.bridge[k]
    if kid == CIP_NO_ID:
        kid = cip_subtree(ctx, ctx.edges[k].to, atom, ctx.edges[k].order, depth)
        ctx.bridge[k] = kid
    return kid


cdef inline void _cip_sort_ids_desc(cip_ctx_t *ctx, uint32_t *ids, uint32_t n) noexcept nogil:
    """Insertion sort of `ids` by node word descending, then by id ascending.  n <= CIP_KIDS_MAX.

    THIS IS THE INTERN ORDER, NOT THE CIP ORDER.  Its only job is to make the key canonical, so that two
    spellings of one child multiset hash the same; because an id is itself a function of the subtree,
    `(word, id)` is a function of the multiset and nothing else.  The CIP priority order is computed
    separately, into `ctx.corder[rule]` -- reordering `ctx.child` in place would invalidate every bucket
    already written.
    """
    cdef uint32_t i, j, v
    for i in range(1, n):
        v = ids[i]
        j = i
        while j > 0 and (ctx.node[ids[j - 1]].word < ctx.node[v].word or
                         (ctx.node[ids[j - 1]].word == ctx.node[v].word and ids[j - 1] > v)):
            ids[j] = ids[j - 1]
            j -= 1
        ids[j] = v


cdef inline bint _cip_hypervalent(cip_ctx_t *ctx, uint32_t atom) noexcept nogil:
    """A hypervalent pnictogen or chalcogen. A trigonal pyramidal sulfinate has a
    fourth phantom ligand (P-93.3.4.1), so -OR outranks =O as in the sulfate."""
    cdef uint32_t k, total = 0
    cdef uint8_t z = ctx.atoms[atom].element
    if z != 15 and z != 33 and z != 51 and z != 16 and z != 34 and z != 52:
        return False
    for k in range(ctx.ptr[atom], ctx.ptr[atom + 1]):
        if ctx.edges[k].order == 4 and ctx.mancude is not NULL:
            total += 1                  # an aromatic bond is single plus clause 6's duplicate, added below
        else:
            total += ctx.edges[k].order
    if ctx.mancude is not NULL and ctx.mancude[atom] != CIP_MANCUDE_NONE and \
            ctx.mancude[atom] != CIP_MANCUDE_UNKNOWN:
        total += 1
    if not at_implicit_h_unknown(&ctx.atoms[atom]):
        total += at_implicit_h(&ctx.atoms[atom])
    return total > 3


cdef inline uint32_t _cip_order(cip_ctx_t *ctx, uint32_t atom, uint32_t target, uint32_t order) noexcept nogil:
    """The order the digraph duplicates by: a double bond at a four-coordinate hypervalent end counts as single.

    IUPAC 2013 P-93.2.4: the P=O of a phosphate or phosphonate "is considered as a single bond, as there are
    already four atoms or groups in the tetrahedral configuration".  The same reason holds for P=S, P=N and an
    S(VI) S=O or S=N, so neither end gains a duplicate: a phosphonate's =O ranks below its -OR.
    """
    if order == 2:
        if ctx.mancude is not NULL and ctx.mancude[atom] and ctx.mancude[target]:
            return 1                     # clause 6 supplies the single averaged duplicate
        if _cip_hypervalent(ctx, atom) or _cip_hypervalent(ctx, target):
            return 1
    return order


cdef uint32_t cip_subtree(cip_ctx_t *ctx, uint32_t atom, uint32_t parent, uint32_t in_order,
                          uint32_t depth) except? CIP_NO_ID:
    """The interned id of the branch rooted at `atom`, entered from `parent` across `in_order`.

    Equal id means identical truncated digraph.  `depth` is the sphere `atom` sits at, 1 for a direction
    of an anchor.  Six expansion clauses, and the node's children are all of them together:

    1. every incident bond except the one back to `parent`: one REAL child, plus `order - 1` duplicates
       of the far atom, the order `_cip_order` gives (a hypervalent double bond counts as single, an
       aromatic bond as single and clause 6 adds its duplicate).  That is how rule 1a sees a double bond;
    2. the bond back to `parent`: `in_order - 1` duplicates OF THE PARENT and no real child.  A carbonyl
       oxygen entered from its carbon has a duplicate carbon among its children; omitting this is the
       classic way to rank an aldehyde below an alcohol;
    3. `at_implicit_h` childless real hydrogens.  They are a count in the arena and atoms nowhere, so
       nothing else would ever put them in the digraph -- and a CH3 / CH2R comparison needs them;
    4. a neighbour already on the walk's path within the same ring system: a childless duplicate, which
       is what terminates a ring.  THE ANCHOR IS ON THE PATH (see `cip_branch`), so a ring closing back
       onto it closes here rather than walking a second lap;
    5. CIP_NODE_UNDECIDABLE when a bond this node expands has order 8, or order 4 with `ctx.mancude`
       NULL, when the atom's ring system is CIP_MANCUDE_UNKNOWN, when the implicit hydrogen count is
       H_UNKNOWN, or when any child carries the bit.  Order 8 has no CIP precedence and an unknown count
       is not a count.  The bit is part of the intern key, so a node carrying it never shares an id with
       one that does not;
    6. an atom with a mancude duplicate (see CIP_MANCUDE_NONE): one childless duplicate carrying the mean
       of its Kekule partners.  Its back count is the one clauses 2 and 4 give when every structure
       names a single partner that is on the path, and 0 otherwise.

    A NODE THE BIT REACHES IS CHILDLESS: the flag is decided from this node's own bonds and hydrogen
    count BEFORE any child is expanded, and a node carrying it returns at once.  That is not a shortcut
    with a cost -- the bit propagates to the root of the direction, `cip_rank_directions` refuses the
    whole site the moment a direction's root carries it, and no comparison whose answer is used can
    therefore contain one.  What it buys is the pathological case: without it, a stereocentre hanging off
    a large fused arene expands that arene's whole path-tree to learn what its first aromatic bond
    already said (2002 us on the worst record of `test/stereo.sdf`, 20 us with it).
    """
    if depth > CIP_DEPTH_MAX:
        raise OverflowError('CIP digraph deeper than %d spheres' % CIP_DEPTH_MAX)
    # the duplicate and hydrogen counts below are counted DOWN in a `while` rather than walked by a
    # `for ... in range`, because a range variable a loop body never reads is an unused entry, and this
    # tree treats a Cython warning as a build failure
    cdef uint32_t k, target, order, kid, back, reps, node
    cdef uint32_t occurrence = CIP_NO_ID
    cdef cip_occ_t *record
    cdef uint32_t kids[CIP_KIDS_MAX]
    cdef uint32_t n_kids = 0
    cdef uint8_t flags = 0
    cdef atom_t *a = &ctx.atoms[atom]
    if at_implicit_h_unknown(a):
        flags |= CIP_NODE_UNDECIDABLE
    if in_order == 8 or (in_order == 4 and ctx.mancude is NULL):
        flags |= CIP_NODE_UNDECIDABLE
    for k in range(ctx.ptr[atom], ctx.ptr[atom + 1]):
        if ctx.edges[k].order == 8 or (ctx.edges[k].order == 4 and ctx.mancude is NULL):
            flags |= CIP_NODE_UNDECIDABLE
            break
    if ctx.mancude is not NULL and ctx.mancude[atom] == CIP_MANCUDE_UNKNOWN:
        flags |= CIP_NODE_UNDECIDABLE
    if flags & CIP_NODE_UNDECIDABLE:
        return cip_intern(ctx, cip_rank_word(a, False, 0), flags, kids, 0)
    _cip_spend(ctx)
    if ctx.n_occ != CIP_NO_ID:
        occurrence = _cip_occ_enter(ctx, atom)
    ctx.on_path[atom] = 1
    ctx.path_depth[atom] = depth
    try:
        for k in range(ctx.ptr[atom], ctx.ptr[atom + 1]):
            target = ctx.edges[k].to
            order = ctx.edges[k].order      # 1, 2, 3 or a mancude 4 here: 8 returned above
            if order == 4:
                order = 1                   # clause 6 adds the one duplicate an aromatic atom takes
            if ctx.on_path[target] and (target == parent or
                                        ctx.ring_system[target] == ctx.ring_system[atom]):
                # clauses 2 and 4.  Every duplicate here stands for an atom the path already holds, so
                # they all carry the same jump back up to it; the parent alone contributes no closure
                # duplicate, because it is this node's parent rather than a ring closure.
                back = depth + 1 - ctx.path_depth[target]
                reps = _cip_order(ctx, atom, target, order)        # 1, 2 or 3
                if target == parent:
                    reps -= 1
                while reps:
                    if n_kids >= CIP_KIDS_MAX:
                        raise OverflowError('CIP node with more than %d children' % CIP_KIDS_MAX)
                    kids[n_kids] = cip_intern_dup(ctx, target, back)
                    n_kids += 1
                    reps -= 1
                continue
            kid = cip_across(ctx, atom, k, depth + 1)                                   # clause 1
            flags |= ctx.node[kid].flags & CIP_NODE_UNDECIDABLE                         # clause 5
            if n_kids >= CIP_KIDS_MAX:
                raise OverflowError('CIP node with more than %d children' % CIP_KIDS_MAX)
            kids[n_kids] = kid
            n_kids += 1
            reps = _cip_order(ctx, atom, target, order) - 1                             # clause 1
            while reps:
                if n_kids >= CIP_KIDS_MAX:
                    raise OverflowError('CIP node with more than %d children' % CIP_KIDS_MAX)
                kids[n_kids] = cip_intern_dup(ctx, target, 0)
                n_kids += 1
                reps -= 1
        if ctx.mancude is not NULL and ctx.mancude[atom] != CIP_MANCUDE_NONE:          # clause 6
            back = 0
            target = ctx.mancude_sole[atom]
            if target != CIP_NO_ID and ctx.on_path[target]:
                back = depth + 1 - ctx.path_depth[target]
            if n_kids >= CIP_KIDS_MAX:
                raise OverflowError('CIP node with more than %d children' % CIP_KIDS_MAX)
            kids[n_kids] = cip_intern(ctx, ctx.mancude[atom] | ((<uint64_t> (back if back < CIP_BACK_MAX
                                                                                 else CIP_BACK_MAX))
                                                                 << CIP_BACK_SHIFT), 0, NULL, 0)
            n_kids += 1
        if not at_implicit_h_unknown(a):
            reps = at_implicit_h(a)                                                     # clause 3
            while reps:
                if n_kids >= CIP_KIDS_MAX:
                    raise OverflowError('CIP node with more than %d children' % CIP_KIDS_MAX)
                kids[n_kids] = cip_intern_hydrogen(ctx)
                n_kids += 1
                reps -= 1
        _cip_sort_ids_desc(ctx, kids, n_kids)
        node = cip_intern(ctx, cip_rank_word(a, False, 0), flags, kids, n_kids)
        if occurrence != CIP_NO_ID:
            # The child walks may have grown the pool.
            record = &ctx.occ[occurrence]
            record.down = node
            record.end = ctx.n_occ
            ctx.parent_occ = record.parent
        return node
    finally:
        ctx.on_path[atom] = 0


cdef uint32_t cip_branch(cip_ctx_t *ctx, uint32_t parent, halfedge_t *e) except? CIP_NO_ID:
    """One direction of a stereo unit, sphere 1: the branch across `e`, a half-edge of the anchor `parent`.
    The ANCHOR goes on the path first: a ring closing back onto it has to close on a duplicate, and left
    off the path the anchor would be expanded again and the branch would carry a whole extra lap of real
    atoms."""
    ctx.on_path[parent] = 1
    ctx.path_depth[parent] = 0
    try:
        return cip_across(ctx, parent, <uint32_t> (e - ctx.edges), 1)
    finally:
        ctx.on_path[parent] = 0


cdef inline int _cip_memo_get(cip_ctx_t *ctx, uint64_t key) noexcept nogil:
    """The recorded verdict for one node pair, or CIP_MEMO_ABSENT."""
    cdef uint32_t slot = <uint32_t> (((key * <uint64_t> 0x9e3779b97f4a7c15) >> 32) & ctx.memo_mask)
    while ctx.memo_key[slot] != CIP_MEMO_EMPTY:
        if ctx.memo_key[slot] == key:
            return ctx.memo_val[slot]
        slot = (slot + 1) & ctx.memo_mask
    return CIP_MEMO_ABSENT


cdef int _cip_memo_put(cip_ctx_t *ctx, uint64_t key, int verdict) except -1:
    """Record one verdict, growing the table past 70% load.  `n_memo` counts occupancy."""
    cdef uint32_t slot, i, cap
    cdef uint64_t *keys
    cdef int8_t *vals
    if (ctx.n_memo + 1) * 10 > (ctx.memo_mask + 1) * 7:
        cap = (ctx.memo_mask + 1) * 2
        keys = <uint64_t *> malloc(<size_t> cap * sizeof(uint64_t))
        vals = <int8_t *> malloc(<size_t> cap * sizeof(int8_t))
        if keys is NULL or vals is NULL:
            free(keys)
            free(vals)
            raise MemoryError()
        for i in range(cap):
            keys[i] = CIP_MEMO_EMPTY
        for i in range(ctx.memo_mask + 1):
            if ctx.memo_key[i] != CIP_MEMO_EMPTY:
                slot = <uint32_t> (((ctx.memo_key[i] * <uint64_t> 0x9e3779b97f4a7c15) >> 32)
                                   & (cap - 1))
                while keys[slot] != CIP_MEMO_EMPTY:
                    slot = (slot + 1) & (cap - 1)
                keys[slot] = ctx.memo_key[i]
                vals[slot] = ctx.memo_val[i]
        free(ctx.memo_key)
        free(ctx.memo_val)
        ctx.memo_key = keys
        ctx.memo_val = vals
        ctx.memo_mask = cap - 1
    slot = <uint32_t> (((key * <uint64_t> 0x9e3779b97f4a7c15) >> 32) & ctx.memo_mask)
    while ctx.memo_key[slot] != CIP_MEMO_EMPTY:
        if ctx.memo_key[slot] == key:
            return 0
        slot = (slot + 1) & ctx.memo_mask
    ctx.memo_key[slot] = key
    ctx.memo_val[slot] = <int8_t> verdict
    ctx.n_memo += 1
    return 0


cdef int _cip_frontier_grow(uint32_t **fa, uint32_t **fb, uint32_t **ga, uint32_t **gb,
                            uint32_t *cap, uint32_t want) except -1:
    """Grow ALL FOUR frontier buffers together, so one capacity describes every one of them.

    Growing only the next-sphere pair would be an overflow one swap later: after a swap that pair is the
    current frontier and the smaller pair is the one being filled.
    """
    cdef uint32_t c = cap[0]
    cdef uint32_t i
    cdef uint32_t *p
    cdef uint32_t **buffers[4]
    while c < want:
        c *= 2
    buffers[0] = fa
    buffers[1] = fb
    buffers[2] = ga
    buffers[3] = gb
    for i in range(4):
        p = <uint32_t *> realloc(buffers[i][0], <size_t> c * sizeof(uint32_t))
        if p is NULL:
            raise MemoryError()
        buffers[i][0] = p
    cap[0] = c
    return 0


DEF CIP_DEDUP_FROM = 32      # a sphere this long drops its repeated pairs before it is walked


cdef uint32_t _cip_frontier_dedup(uint32_t *ga, uint32_t *gb, uint32_t n) except? 0:
    """Drop every repeat of a `(ga[i], gb[i])` pair, keeping first occurrences in order; the new length.

    EXACT, not a heuristic.  A repeat sits later in the sphere and its children land later in the next
    one, as the same pairs the first occurrence already contributes; it can never be where the first
    difference is.  Behind a ring the unfolded digraph repeats every branch once per lap, which without
    this doubles the frontier per ring.
    """
    cdef uint32_t cap = 64
    cdef uint32_t i, kept = 0, slot
    cdef uint64_t key
    cdef uint64_t *seen
    while cap < 2 * n:
        cap *= 2
    seen = <uint64_t *> malloc(<size_t> cap * sizeof(uint64_t))
    if seen is NULL:
        raise MemoryError()
    for i in range(cap):
        seen[i] = CIP_MEMO_EMPTY
    for i in range(n):
        key = (<uint64_t> ga[i] << 32) | <uint64_t> gb[i]
        slot = <uint32_t> (((key * <uint64_t> 0x9e3779b97f4a7c15) >> 32) & (cap - 1))
        while seen[slot] != CIP_MEMO_EMPTY and seen[slot] != key:
            slot = (slot + 1) & (cap - 1)
        if seen[slot] == key:
            continue
        seen[slot] = key
        ga[kept] = ga[i]
        gb[kept] = gb[i]
        kept += 1
    free(seen)
    return kept


cdef inline void _cip_frontier_swap(uint32_t **fa, uint32_t **fb,
                                    uint32_t **ga, uint32_t **gb) noexcept nogil:
    """The next sphere becomes the current one; the old current buffers are reused for the next."""
    cdef uint32_t *t = fa[0]
    fa[0] = ga[0]
    ga[0] = t
    t = fb[0]
    fb[0] = gb[0]
    gb[0] = t


cdef object _cip_node_key(cip_ctx_t *ctx, uint32_t id_):
    """The node unfolded into nested tuples: `(word, flags, children)`.  A TEST DOOR ONLY.

    An interned id is a counter in its own pool, so ids from two contexts say nothing about each other,
    while this unfolding is a function of the branch alone and compares across molecules.  It is
    exponential in the sharing it undoes, which is why nothing but a test calls it.
    """
    cdef uint32_t i
    cdef list kids = []
    for i in range(ctx.node[id_].n_children):
        kids.append(_cip_node_key(ctx, ctx.child[ctx.node[id_].first_child + i]))
    return (ctx.node[id_].word, ctx.node[id_].flags, tuple(kids))


# THE COMPARATOR.  Rule 1 is compared SPHERE BY SPHERE, not depth first, and the two genuinely differ: a
# difference at sphere 2 of a low-priority branch outranks a difference at sphere 3 of a high-priority
# one, so a lexicographic walk over the same digraph would answer a different question.  Three properties
# make the sphere-wise form affordable:
#
#   a == b -> 0 at once       interning is on the full key, so one id is one truncated digraph.  This is
#                             an exact tie certificate rather than a digest gamble
#   every verdict memoized    a steroid's centres re-ask the same pairs
#   a short child group       pads with word 0, which IS CIP's phantom of atomic number 0, so no padding
#                             node is materialised and phantoms cannot multiply down the spheres
#
# `cip_children_ordered` and `cip_compare_nodes` are mutually recursive and it terminates: ordering a
# node's children compares subtrees one sphere shallower than the node itself.
#
# NOTHING MAY INTERN WHILE A COMPARISON IS IN FLIGHT.  `cip_children_ordered` hands back a pointer into
# `ctx.corder[rule]`, and `_cip_reserve` can move those arrays; `cip_rank_directions` therefore interns all
# four directions before it sorts any of them.
#
# THE RULES ARE PASSES, NOT FIELDS OF ONE KEY.  Rule 1a is read over every sphere before rule 1b is read at
# any: vinyl outranks isopropyl because sphere 3 holds a carbon against a hydrogen (1a), although at sphere
# 2 isopropyl's second carbon is real and vinyl's is a duplicate (1b).  Each pass explores branches in the
# order the rules up to its own establish.
cdef uint32_t *cip_children_ordered(cip_ctx_t *ctx, uint32_t id_, uint32_t rule) except NULL:
    """The node's children in descending priority through rule `rule`, cached on the node.

    The cache is `ctx.corder[rule]`, parallel to `ctx.child` and never a reordering of it: `ctx.child` is
    the intern key and every bucket already written depends on its order.  Ties fall back to the id, so the
    order is total and deterministic even where CIP is silent.
    """
    cdef uint32_t n = ctx.node[id_].n_children
    cdef uint32_t base = ctx.node[id_].first_child
    cdef uint32_t *order = ctx.corder[rule]
    cdef uint32_t i, j, v
    cdef int cmp_
    if ctx.node[id_].ordered & (1 << rule):
        return &order[base]
    for i in range(n):
        order[base + i] = ctx.child[base + i]
    for i in range(1, n):
        v = order[base + i]
        j = i
        while j > 0:
            cmp_ = cip_compare_through(ctx, order[base + j - 1], v, rule)
            if cmp_ < 0 or (cmp_ == 0 and order[base + j - 1] < v):
                break
            order[base + j] = order[base + j - 1]
            j -= 1
        order[base + j] = v
    ctx.node[id_].ordered |= <uint8_t> (1 << rule)
    return &ctx.corder[rule][base]


cdef int cip_compare_through(cip_ctx_t *ctx, uint32_t a, uint32_t b, uint32_t rule) except -2:
    """Rules 1a .. `rule` in turn, each over the whole digraph; the first that separates `a` and `b` decides."""
    cdef uint32_t r
    cdef int verdict
    for r in range(rule + 1):
        verdict = cip_compare_rule(ctx, a, b, r)
        if verdict:
            return verdict
    return 0


cdef inline int cip_compare_nodes(cip_ctx_t *ctx, uint32_t a, uint32_t b) except -2:
    """-1 when subtree `a` outranks `b`, 1 when `b` outranks `a`, 0 when rules 1a/1b/2 tie."""
    return cip_compare_through(ctx, a, b, CIP_RULES - 1)


cdef int cip_compare_rule(cip_ctx_t *ctx, uint32_t a, uint32_t b, uint32_t rule) except -2:
    """Rule `rule` alone over the whole digraph, sphere by sphere: -1, 1, or 0 on a tie.

    `fa[i]` and `fb[i]` are the paired nodes of the current sphere.  They are paired because the previous
    sphere compared EQUAL at every position -- the only way this loop continues -- so the two frontiers
    have equal length and their entries correspond one to one.  Children are walked in the order rules
    1a .. `rule` give them.
    """
    cdef uint64_t key
    cdef uint32_t *fa = NULL
    cdef uint32_t *fb = NULL
    cdef uint32_t *ga = NULL
    cdef uint32_t *gb = NULL
    cdef uint32_t *ka
    cdef uint32_t *kb
    cdef uint32_t cap = CIP_KIDS_MAX
    cdef uint32_t la = 1
    cdef uint32_t lb = 0
    cdef uint32_t i, j, ca, cb, kmax
    cdef uint64_t wa, wb
    cdef int verdict = 0
    cdef bint settled = False
    if a == b:
        return 0
    key = (<uint64_t> rule << 62) | (<uint64_t> a << 32) | <uint64_t> b
    verdict = _cip_memo_get(ctx, key)
    if verdict != CIP_MEMO_ABSENT:
        return verdict
    verdict = 0
    wa = cip_rule_word(ctx.node[a].word, rule)
    wb = cip_rule_word(ctx.node[b].word, rule)
    if wa != wb:
        verdict = -1 if wa > wb else 1
        _cip_memo_put(ctx, key, verdict)
        return verdict
    fa = <uint32_t *> malloc(<size_t> cap * sizeof(uint32_t))
    fb = <uint32_t *> malloc(<size_t> cap * sizeof(uint32_t))
    ga = <uint32_t *> malloc(<size_t> cap * sizeof(uint32_t))
    gb = <uint32_t *> malloc(<size_t> cap * sizeof(uint32_t))
    if fa is NULL or fb is NULL or ga is NULL or gb is NULL:
        free(fa)
        free(fb)
        free(ga)
        free(gb)
        raise MemoryError()
    try:
        fa[0] = a
        fb[0] = b
        while la:
            lb = 0
            for i in range(la):
                if fa[i] == fb[i]:          # one node, one subtree: nothing below it can differ
                    continue
                _cip_spend(ctx)
                ka = cip_children_ordered(ctx, fa[i], rule)
                kb = cip_children_ordered(ctx, fb[i], rule)
                ca = ctx.node[fa[i]].n_children
                cb = ctx.node[fb[i]].n_children
                kmax = ca if ca > cb else cb
                for j in range(kmax):
                    # a child group shorter than its partner pads with word 0: CIP's phantom
                    wa = cip_rule_word(ctx.node[ka[j]].word, rule) if j < ca else 0
                    wb = cip_rule_word(ctx.node[kb[j]].word, rule) if j < cb else 0
                    if wa != wb:
                        verdict = -1 if wa > wb else 1
                        settled = True
                        break
                if settled:
                    break
                # the groups tied, so ca == cb and the next sphere stays paired
                if lb + ca > cap:
                    _cip_frontier_grow(&fa, &fb, &ga, &gb, &cap, lb + ca)
                    ka = cip_children_ordered(ctx, fa[i], rule)
                    kb = cip_children_ordered(ctx, fb[i], rule)
                for j in range(ca):
                    ga[lb + j] = ka[j]
                    gb[lb + j] = kb[j]
                lb += ca
            if settled:
                break
            if lb > CIP_DEDUP_FROM:
                lb = _cip_frontier_dedup(ga, gb, lb)
            _cip_frontier_swap(&fa, &fb, &ga, &gb)
            la = lb
        _cip_memo_put(ctx, key, verdict)
        return verdict
    finally:
        free(fa)
        free(fb)
        free(ga)
        free(gb)


cdef inline int _cip_cmp_direction(cip_ctx_t *ctx, uint32_t x, uint32_t y) except -2:
    """As `cip_compare_nodes`, with CIP_NO_ID -- a direction with no atom of its own -- lowest.

    An SU_NO_REF direction is the site's implicit hydrogen or its lone pair.  Both rank below every named
    ligand: the lone pair is CIP's phantom, and hydrogen is the lightest element there is, so one branch
    serves both.
    """
    if x == y:
        return 0
    if x == CIP_NO_ID:
        return 1
    if y == CIP_NO_ID:
        return -1
    return cip_compare_nodes(ctx, x, y)


DEF CIP_TIE = 1
DEF CIP_UNKNOWN = 2


cdef int cip_rank_directions(cip_ctx_t *ctx, stereo_unit_t *u, uint32_t *order_out) except -1:
    """`order_out[0:4]`: the unit's refs POSITIONS in descending CIP priority.

    Returns 0 on a full ranking, CIP_TIE for a constitutional tie and CIP_UNKNOWN for an
    undecidable ligand. Only the tie admits an auxiliary comparison. The work limit applies
    to both stages together.
    """
    cdef uint32_t ids[4]
    cdef uint32_t i, j, v
    cdef int cmp_
    cdef halfedge_t *e
    ctx.work = 0
    # EVERY SUBTREE FIRST: interning may move ctx.corder[rule], and the sort below holds pointers into it
    for i in range(4):
        order_out[i] = i
        ids[i] = CIP_NO_ID
        if u.refs[i] != SU_NO_REF:
            e = csr_find_at(ctx.ptr, ctx.edges, u.anchor, u.refs[i])
            if e is NULL:
                raise KeyError('a stereo unit names a direction that is not a bond')
            ids[i] = cip_branch(ctx, u.anchor, e)
            if ctx.node[ids[i]].flags & CIP_NODE_UNDECIDABLE:
                return CIP_UNKNOWN
    for i in range(1, 4):
        v = order_out[i]
        j = i
        while j > 0:
            cmp_ = _cip_cmp_direction(ctx, ids[order_out[j - 1]], ids[v])
            if cmp_ <= 0:
                break
            order_out[j] = order_out[j - 1]
            j -= 1
        order_out[j] = v
    for i in range(3):
        if _cip_cmp_direction(ctx, ids[order_out[i]], ids[order_out[i + 1]]) == 0:
            return CIP_TIE
    return 0


# --- the letter a ranking implies ------------------------------------------------------------------
# The codes are ATOM_CIP_CODES' indices, which _molecule_container.pxi defines as
# (None, 'R', 'S', 'r', 's', 'M', 'P', 'm', 'p').  Named here rather than spelled as 1 and 2 at the one
# call site, because the pair that matters is (code, parity) and the derivation below ties them.
DEF CIP_CODE_R = 1
DEF CIP_CODE_S = 2
DEF CIP_CODE_PSEUDO_R = 3
DEF CIP_CODE_PSEUDO_S = 4

# WHICH LETTER AN EVEN PARITY MEANS, in `translate_parity`'s three-state encoding (1 even, 2 odd) and in
# DESCENDING PRIORITY order.  Derived, not chosen, and derived twice:
#
#   * the SMILES reader takes `@` to be parity 2, odd, in the SMILES neighbour order; OpenSMILES says `@`
#     means the last three neighbours run anticlockwise viewed FROM the first, while CIP views a centre
#     with its LOWEST-priority ligand pointing away and calls 1->2->3 clockwise R -- the opposite
#     viewpoint, which reverses the sense.  So for a neighbour order (lowest, r1, r2, r3) `@` is R, and
#     re-expressing (lowest, r1, r2, r3) as (r1, r2, r3, lowest) is a 4-cycle, which is odd: odd becomes
#     even, so R is even;
#   * `[C@H](F)(Cl)Br` is (S)-bromochlorofluoromethane, and
#     `test_assign_labels_bromochlorofluoromethane_as_written` is that calibration.
#
# If the calibration fails, re-derive.  Do not flip this constant without writing down the derivation
# that flips with it.
DEF CIP_R_PARITY = 1
