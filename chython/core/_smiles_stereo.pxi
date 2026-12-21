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
# ==================================================================================================

# The chythonStereo property belongs to the first written atom of a molecule. Its
# hex value contains version, three u16 counts (parities, groups, wedges), then
# a u16 SMILES index and implicit-H byte per source slot. Stereo records follow
# in the pach format, then slot/group-byte and directed slot/slot/wedge-byte
# rows. Source atom order and implicit H both affect stereo ownership, so the
# decoder uses them to reconstruct the original perception. Integers are little-endian.
DEF SMI_STEREO_HEADER = 7
DEF SMI_STEREO_WEDGE = 5
DEF SMI_STEREO_MAX = 0xffff


cdef str smw_stored_stereo(MoleculeContainer mol, uint32_t *out_idx, bint enhanced):
    cdef Structure structure = mol._structure
    cdef uint32_t n = structure.header.atom_count
    cdef bint parities = structure_has(structure, SEG_PARITY)
    cdef bint groups = enhanced and structure_has(structure, SEG_STEREO_GROUPS)
    if n > SMI_STEREO_MAX:
        raise ValueError('stored stereo can write at most 65535 atoms per molecule')
    if parities:
        ensure_stereo_units_unmarked(structure)
    cdef atom_t *atoms = structure.atoms()
    cdef uint32_t *ptr = csr_ptr(structure)
    cdef halfedge_t *edges = csr_edges(structure)
    cdef stereo_unit_t *units = structure_stereo_units(structure)
    cdef stereo_unit_t *unit
    cdef uint8_t *sg = structure_stereo_groups(structure)
    cdef uint32_t i, k
    cdef list signs = [], collections = [], wedges = []
    cdef unsigned char row[PACH3_STEREO_LEN]
    if parities:
        for i in range(structure_stereo_unit_count(structure)):
            unit = &units[i]
            if _pach3_stereo_record(mol, structure, unit, structure_parity_at(structure, unit.anchor),
                                    row, True):
                signs.append((<char *> row)[:PACH3_STEREO_LEN])
    for i in range(n):
        if groups and sg[i]:
            _p3_put_u16(row, i)
            row[2] = sg[i]
            collections.append((<char *> row)[:PACH3_SGROUP_LEN])
        for k in range(ptr[i], ptr[i + 1]):
            if edges[k].wedge:
                _p3_put_u16(row, i)
                _p3_put_u16(row + 2, edges[k].to)
                row[4] = edges[k].wedge
                wedges.append((<char *> row)[:SMI_STEREO_WEDGE])
    if not (signs or collections or wedges):
        return ''
    if len(wedges) > SMI_STEREO_MAX:
        raise ValueError('stored stereo can write at most 65535 drawing wedges')
    cdef bytearray header = bytearray(SMI_STEREO_HEADER + SMI_STEREO_ATOM_LEN * n)
    cdef unsigned char *data = <unsigned char *> header
    data[0] = 1
    _p3_put_u16(data + 1, <uint32_t> len(signs))
    _p3_put_u16(data + 3, <uint32_t> len(collections))
    _p3_put_u16(data + 5, <uint32_t> len(wedges))
    data += SMI_STEREO_HEADER
    for i in range(n):
        _p3_put_u16(data, out_idx[i])
        data[2] = at_implicit_h(&atoms[i])
        data += SMI_STEREO_ATOM_LEN
    return b''.join([header, *signs, *collections, *wedges]).hex()


cdef MoleculeContainer smi_restore_stereo(smi_parse_t *p, bytes encoded, object log):
    """Rebuild in the source order, falling back to ordinary SMILES on an invalid property."""
    cdef bytes raw
    cdef const unsigned char *data
    cdef const unsigned char *atom
    cdef Structure fresh
    cdef MoleculeContainer mol
    cdef halfedge_t *edges
    cdef halfedge_t *edge
    cdef halfedge_t *reverse
    cdef uint32_t *ptr
    cdef uint8_t *groups
    cdef uint32_t signs, collections, wedges, i, a, b, n = p.n_atoms
    cdef uint8_t value, kind, number
    cdef Py_ssize_t at = SMI_STEREO_HEADER + <Py_ssize_t> SMI_STEREO_ATOM_LEN * n
    cdef list problems = []
    cdef dict numbers = {}
    cdef object error
    try:
        raw = bytes.fromhex(encoded.decode('ascii'))
        data = <const unsigned char *> raw
        if len(raw) < SMI_STEREO_HEADER or data[0] != 1:
            raise ValueError('missing or unsupported version')
        signs = _p3_u16(data + 1)
        collections = _p3_u16(data + 3)
        wedges = _p3_u16(data + 5)
        if (len(raw) != at + signs * PACH3_STEREO_LEN + collections * PACH3_SGROUP_LEN
                + wedges * SMI_STEREO_WEDGE or n > SMI_STEREO_MAX
                or signs > n or collections > n or wedges > p.n_bonds):
            raise ValueError('inconsistent record counts')
        atom = data + SMI_STEREO_HEADER
        for i in range(n):
            a = _p3_u16(atom)
            if a >= n or atom[2] > H_UNKNOWN:
                raise ValueError('invalid atom index or implicit hydrogen count')
            numbers[i + 1] = a + 1
            atom += SMI_STEREO_ATOM_LEN
        if len(set(numbers.values())) != n:
            raise ValueError('repeated atom index')
        try:
            mol = smi_build(p, data + SMI_STEREO_HEADER)
        finally:
            # The parse graph also serves the ordinary reader. Its stable ids name SMILES tokens.
            for i in range(n):
                p.atoms[i].sid = i + 1
        fresh = mol._structure
        if collections:
            fresh = structure_with_stereo_groups(fresh)
            rebuild_derived(fresh)
            mol._structure = fresh
        _pach3_apply_stereo(mol, data, at, signs, n, problems)
        if problems:
            raise ValueError(problems[0])
        if mol._log:
            raise ValueError('a configuration does not resolve on this graph')
        at += signs * PACH3_STEREO_LEN
        groups = structure_stereo_groups(fresh)
        ptr = csr_ptr(fresh)
        edges = csr_edges(fresh)
        for i in range(collections):
            a = _p3_u16(data + at)
            value = data[at + 2]
            at += PACH3_SGROUP_LEN
            kind = sg_kind(value)
            number = sg_group(value)
            if not kind or (kind == SG_KIND_ABS and number) or (kind > SG_KIND_ABS and not number):
                raise ValueError('invalid stereo group kind or number')
            if a >= n or groups[a]:
                raise ValueError('missing or repeated stereo group owner')
            groups[a] = value
        for i in range(wedges):
            a = _p3_u16(data + at)
            b = _p3_u16(data + at + 2)
            value = data[at + 4]
            at += SMI_STEREO_WEDGE
            if a >= n or b >= n or not 1 <= value <= 3:
                raise ValueError('invalid drawing wedge')
            edge = csr_find_at(ptr, edges, a, b)
            reverse = csr_find_at(ptr, edges, b, a)
            if edge is NULL or reverse is NULL or edge.wedge or reverse.wedge:
                raise ValueError('missing or repeated drawing wedge bond')
            edge.wedge = value
        mol.remap(numbers)
    except ValueError as error:
        log.append(mc_record('smiles:stored-stereo-invalid', (),
                             'the chythonStereo property was ignored (%s)' % error, mc_lost()))
        return None
    return mol
