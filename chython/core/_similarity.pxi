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
from cpython.number cimport PyNumber_Index
from libc.math cimport isfinite, isinf


cdef str _fp_molecule_method(str fingerprint, bint counted, bint pharmacophore, dict options):
    if fingerprint == 'maccs':
        if counted or pharmacophore or options:
            raise ValueError('MACCS similarity uses the fixed binary keys without fingerprint options')
        return 'maccs_bit_set'
    if fingerprint not in ('morgan', 'linear'):
        raise ValueError('fingerprint must be morgan, linear, or maccs')
    if 'invariants' in options:
        raise TypeError('pass custom invariants to each fingerprint builder and use fingerprint_similarity')
    return f'{fingerprint}_count_vector' if counted else f'{fingerprint}_bit_set'


cdef object _fp_molecule_fingerprint(MoleculeContainer molecule, str method, bint pharmacophore, dict options):
    cdef object build = getattr(molecule, method)
    if pharmacophore:
        return build(invariants=molecule.pharmacophore_invariants(), **options)
    return build(**options)


cdef tuple _fp_molecule_pair(MoleculeContainer left, MoleculeContainer right, str fingerprint,
                             bint counted, bint pharmacophore, dict options):
    cdef str method = _fp_molecule_method(fingerprint, counted, pharmacophore, options)
    return (_fp_molecule_fingerprint(left, method, pharmacophore, options),
            _fp_molecule_fingerprint(right, method, pharmacophore, options))


cdef int _fp_check_metric(str metric, double alpha, double beta, double p) except -1:
    if metric == 'tversky':
        if not isfinite(alpha) or not isfinite(beta) or alpha < 0.0 or beta < 0.0 or (alpha == beta == 0.0):
            raise ValueError('Tversky alpha and beta must be finite and nonnegative with at least one positive')
    elif metric == 'minkowski':
        if isnan(p) or p < 1.0:
            raise ValueError('Minkowski p must be at least 1')
    elif metric not in ('tanimoto', 'dot_tanimoto', 'dice', 'cosine'):
        raise ValueError('metric must be tanimoto, dot_tanimoto, dice, cosine, tversky, or minkowski')
    return 0


cdef dict _fp_checked_counts(dict fingerprint):
    cdef dict counts = {}
    cdef object key, value, count
    for key, value in fingerprint.items():
        count = PyNumber_Index(value)
        if count < 0:
            raise ValueError('fingerprint counts must be nonnegative')
        counts[key] = count
    return counts


cdef object _fp_checked_vector(object vector):
    if vector.ndim != 1:
        raise ValueError('fingerprint arrays must be one-dimensional')
    if vector.dtype.kind not in 'biu':
        raise TypeError('fingerprint arrays must have an integer or boolean dtype')
    if vector.dtype.kind == 'i' and (vector < 0).any():
        raise ValueError('fingerprint counts must be nonnegative')
    return vector


cdef tuple _fp_sparse_overlap(dict left, dict right, bint dot):
    cdef object common = 0, left_total = 0, right_total = 0
    cdef object key, value, other_count
    if dot:
        for key, value in left.items():
            common += value * right.get(key, 0)
            left_total += value * value
        for value in right.values():
            right_total += value * value
    else:
        for key, value in left.items():
            other_count = right.get(key, 0)
            common += min(value, other_count)
        left_total = sum(left.values())
        right_total = sum(right.values())
    return common, left_total, right_total


cdef double _fp_sparse_minkowski(dict left, dict right, double p) except -1:
    cdef list deltas = []
    cdef object key, delta, scale, total = 0.0
    for key in left.keys() | right.keys():
        deltas.append(abs(left.get(key, 0) - right.get(key, 0)))
    scale = max(deltas, default=0)
    if scale == 0 or isinf(p):
        return scale
    if p == 1.0:
        return sum(deltas)
    # Scale before taking powers so large p and large counts stay within the float range.
    for delta in deltas:
        total += (delta / scale) ** p
    return scale * total ** (1.0 / p)


cdef double _fp_dense_minkowski(object left, object right, object numpy, double p) except -1:
    # Subtract unsigned counts only after ordering them. Keep uint64 differences exact.
    left = left.astype('uint64', copy=False)
    right = right.astype('uint64', copy=False)
    cdef object deltas = numpy.maximum(left, right) - numpy.minimum(left, right)
    cdef double scale = deltas.max(initial=0)
    if scale == 0.0 or isinf(p):
        return scale
    if p == 1.0:
        return deltas.sum(dtype='float64')
    return scale * ((deltas / scale) ** p).sum() ** (1.0 / p)


cdef double _fp_compare(object left, object right, str metric, double alpha, double beta, double p) except -1:
    cdef bint distance = metric == 'minkowski'
    cdef bint dot = metric in ('cosine', 'dot_tanimoto')
    cdef object common, left_total, right_total, numpy
    cdef double differing
    if isinstance(left, (set, frozenset)) and isinstance(right, (set, frozenset)):
        common = len(left & right)
        left_total, right_total = len(left), len(right)
        if distance:
            differing = left_total + right_total - 2 * common
            if differing == 0.0:
                return 0.0
            return differing ** (1.0 / p)
    elif isinstance(left, dict) and isinstance(right, dict):
        left, right = _fp_checked_counts(left), _fp_checked_counts(right)
        if distance:
            return _fp_sparse_minkowski(left, right, p)
        common, left_total, right_total = _fp_sparse_overlap(left, right, dot)
    else:
        if isinstance(left, (dict, set, frozenset)) or isinstance(right, (dict, set, frozenset)):
            raise TypeError('compare two bit sets, two count dictionaries, or two arrays')
        _numpy_load()
        import numpy
        left, right = _fp_checked_vector(numpy.asarray(left)), _fp_checked_vector(numpy.asarray(right))
        if left.shape != right.shape:
            raise ValueError('fingerprint arrays must have the same length')
        if distance:
            return _fp_dense_minkowski(left, right, numpy, p)
        if dot:
            left, right = left.astype('float64', copy=False), right.astype('float64', copy=False)
            common, left_total, right_total = float(left @ right), float(left @ left), float(right @ right)
        else:
            common = float(numpy.minimum(left, right).sum(dtype='float64'))
            left_total, right_total = float(left.sum(dtype='float64')), float(right.sum(dtype='float64'))

    if not common:
        return 0.0 if left_total or right_total else 1.0
    if metric == 'cosine':
        return min(1.0, sqrt((common * common) / (left_total * right_total)))
    if metric == 'dice':
        return (2 * common) / (left_total + right_total)
    if metric == 'tversky':
        return common / (common + alpha * (left_total - common) + beta * (right_total - common))
    return common / (left_total + right_total - common)


cdef double _fp_similarity(object left, object right, str metric, double alpha, double beta, double p) except -1:
    cdef double score = _fp_compare(left, right, metric, alpha, beta, p)
    if metric == 'minkowski':
        return 1.0 / (1.0 + score)
    return score


def fingerprint_similarity(left, right, *, str metric='tanimoto', double alpha=0.5, double beta=0.5,
                           double p=2.0):
    """Score two matching fingerprint representations on a scale from 0 to 1.

    Accepts bit sets, sparse count dictionaries, or equal-length 1D integer or boolean arrays.
    Compare fingerprints computed with matching settings. Tanimoto uses the sum of minima divided
    by the sum of maxima. `dot_tanimoto` uses the dot product and squared norms. Other choices are
    `dice`, `cosine`, `tversky` (uses `alpha` and `beta`), and `minkowski` (uses `p` and returns
    `1 / (1 + distance)`). Two all-zero fingerprints score 1. For the overlap and dot-product
    scores, a single all-zero fingerprint scores 0.
    """
    _fp_check_metric(metric, alpha, beta, p)
    return _fp_similarity(left, right, metric, alpha, beta, p)


def fingerprint_distance(left, right, *, double p=2.0):
    """Return the Minkowski distance on the inputs accepted by `fingerprint_similarity`.

    Use `p=1` for Manhattan distance, `p=2` for Euclidean distance, or `p=float('inf')`
    for Chebyshev distance.
    """
    _fp_check_metric('minkowski', 0.0, 0.0, p)
    return _fp_compare(left, right, 'minkowski', 0.0, 0.0, p)


def _fp_batch_options(int min_radius=1, int max_radius=4, int length=1024, int number_active_bits=2):
    # Include defaults so explicit and omitted options match when comparing batches.
    _fp_check_radii(min_radius, max_radius)
    _fp_check_folding(length, number_active_bits)
    return dict(min_radius=min_radius, max_radius=max_radius, length=length, number_active_bits=number_active_bits)


cdef class FingerprintBatch:
    """Prepare an ordered collection of molecules for repeated similarity comparisons.

    Fingerprint settings match `MoleculeContainer.similarity`. Each row stores the fingerprint
    at construction time. Prepare a new batch to include edits to the source molecules.
    """
    cdef tuple _fingerprints
    cdef tuple _settings

    def __cinit__(self, molecules, *, str fingerprint='morgan', bint counted=False,
                  bint pharmacophore=False, **fingerprint_options):
        cdef str method = _fp_molecule_method(fingerprint, counted, pharmacophore, fingerprint_options)
        cdef dict options = fingerprint_options
        if fingerprint != 'maccs':
            options = _fp_batch_options(**options)
        _numpy_load()

        cdef list rows = []
        cdef object item, vector
        cdef MoleculeContainer molecule
        for item in molecules:
            if not isinstance(item, MoleculeContainer):
                raise TypeError('FingerprintBatch expects an iterable of molecules')
            molecule = <MoleculeContainer> item
            molecule._require_clean()
            vector = _fp_molecule_fingerprint(molecule, method, pharmacophore, options)
            rows.append(vector.copy() if counted else frozenset(vector))
        self._fingerprints = tuple(rows)
        self._settings = (fingerprint, counted, pharmacophore, options)

    def __len__(self):
        return len(self._fingerprints)

    cdef int _check_comparison(self, FingerprintBatch other, str metric, double alpha, double beta, double p) except -1:
        if self._settings != other._settings:
            raise ValueError('fingerprint batches must use the same fingerprint settings')
        return _fp_check_metric(metric, alpha, beta, p)

    cdef object _similarity_rows(self, FingerprintBatch other, Py_ssize_t start, Py_ssize_t stop,
                                  str metric, double alpha, double beta, double p):
        cdef Py_ssize_t n_columns = len(other._fingerprints)
        cdef object result = _NP_EMPTY((stop - start, n_columns), dtype='float64')
        cdef double[:, ::1] scores = result
        cdef bint mirror = (self is other and start == 0 and stop == n_columns
                            and (metric != 'tversky' or alpha == beta))
        cdef Py_ssize_t i, j
        cdef object left
        cdef double score
        for i in range(stop - start):
            left = self._fingerprints[start + i]
            for j in range(i if mirror else 0, n_columns):
                score = _fp_similarity(left, other._fingerprints[j], metric, alpha, beta, p)
                scores[i, j] = score
                if mirror:
                    scores[j, i] = score
        return result

    def similarity(self, FingerprintBatch other=None, *, str metric='tanimoto', double alpha=0.5,
                   double beta=0.5, double p=2.0):
        """Return a float64 matrix with this batch on rows and `other` on columns.

        Omit `other` for all pairs within this batch. Compare batches with matching fingerprint
        settings. Metric options match `fingerprint_similarity`.
        """
        if other is None:
            other = self
        self._check_comparison(other, metric, alpha, beta, p)
        return self._similarity_rows(other, 0, len(self._fingerprints), metric, alpha, beta, p)

    def similarity_blocks(self, FingerprintBatch other=None, *, Py_ssize_t block_size=256,
                          str metric='tanimoto', double alpha=0.5, double beta=0.5, double p=2.0):
        """Yield `(row_slice, scores)` blocks with up to `block_size` rows and all columns."""
        if other is None:
            other = self
        if block_size < 1:
            raise ValueError('block_size must be at least 1')
        self._check_comparison(other, metric, alpha, beta, p)
        cdef Py_ssize_t start, stop, n_rows = len(self._fingerprints)
        for start in range(0, n_rows, block_size):
            stop = start + min(block_size, n_rows - start)
            yield slice(start, stop), self._similarity_rows(other, start, stop, metric, alpha, beta, p)
