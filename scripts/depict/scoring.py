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
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public License
#  along with this program; if not, see <https://www.gnu.org/licenses/>.
#
"""Corpus rows, layout engines and defect scores for the interactive review."""
from math import isfinite
from pathlib import Path
from time import perf_counter

from chython.core import ReactionContainer, smiles
from chython.depict.layout.molecule import layout2d
from chython.depict.layout.quality import defects, perm, rescaled, rxn, shape
from chython.depict.peptide import routed_links


ENGINES = ('smilesdrawer', 'rdkit', 'cdk', 'obabel', 'indigo', 'peptide', 'chython', 'greedy')
ROOT = Path(__file__).resolve().parents[2]
CORPUS = ROOT / 'test' / 'layout_corpus.tsv'
COUNTS = ('ovl', 'ovl61', 'crs', 'aob', 'lbl', 'sqz', 'ct', 'inr', 'perm')


def read_corpus(path):
    lines = Path(path).read_text().splitlines()
    keys = lines[0].split('\t')
    return [dict(zip(keys, s.split('\t'))) for s in lines[1:] if s]


def layout_fn(engine):
    if engine == 'peptide':
        return lambda mol: layout2d(mol, force=True)
    if engine == 'chython':
        return lambda mol: layout2d(mol, engine=engine, force=True, chain=True)
    if engine == 'greedy':
        from chython.depict.layout.greedy import best_step

        return lambda mol: layout2d(mol, engine='chython', force=True, chain=True, choose=best_step)
    return lambda mol: layout2d(mol, engine=engine, force=True, chain=False)


def _valid(mol, plane):
    return set(plane) == set(mol) and all(isfinite(v) for p in plane.values() for v in p)


def score_row(row, lay):
    rec = {'id': row['id'], 'stratum': row['stratum'], 'ok': False, 'error': None, 't_us': None,
           'plane': None, 'metrics': None}
    try:
        obj = smiles(row['smiles'])
        mols = list(obj.molecules()) if isinstance(obj, ReactionContainer) else [obj]
        t = perf_counter()
        planes = [lay(m) for m in mols]
        rec['t_us'] = (perf_counter() - t) * 1e6
        if not all(_valid(m, p) for m, p in zip(mols, planes)):
            rec['error'] = 'plane misses an atom or holds a non-finite coordinate'
            return rec
        links = [[(k.a, k.b) for k in routed_links(m, p)] for m, p in zip(mols, planes)]
        planes = [p if k else rescaled(m, p) for m, p, k in zip(mols, planes, links)]   # routed: the lattice's L
        rec['plane'] = [[list(p[x]) for x in m] for m, p in zip(mols, planes)]
        if isinstance(obj, ReactionContainer):
            rec['metrics'] = {'rxn': rxn(obj, planes)}
        else:
            (mol,), (plane,), (routed,) = mols, planes, links
            rec['metrics'] = {**defects(mol, plane, routed=routed), **shape(mol, plane), 'perm': perm(mol, lay)}
        rec['ok'] = True
    except Exception as e:                                  # an engine's failure is a result, not a crash
        rec['error'] = f'{type(e).__name__}: {e}'
    return rec
