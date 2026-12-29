#  Copyright 2026 Ramil Nugmanov <nougmanoff@protonmail.com>
"""Time stereo group canonicalization on fresh peptides and phosphorothioate oligos.

Run `python -m bench.bench_stereo_groups` from the checkout. The alanine at the
N-terminus and the phosphorus atoms have unspecified configurations.
"""
from statistics import median
from time import perf_counter

from chython.core import read_smiles


def examples():
    for count in (8, 9, 10, 12):
        yield f'Ala-Val{count}', 'NC(C)C(=O)' + 'N[C@@H](C(C)C)C(=O)' * count + 'O'
    thymidine = 'C[C@H]1O[C@@H](n2cc(C)c(=O)[nH]c2=O)C[C@@H]1O'
    for count in (3, 4, 12):
        yield f'dT{count}', 'O' + 'P(=O)(S)O'.join([thymidine] * count)


def benchmark(text, repeats=3):
    times = []
    for _ in range(repeats):
        molecule = read_smiles(text)
        start = perf_counter()
        changed = molecule.canonicalize_stereo_groups()
        times.append(perf_counter() - start)
        assert not changed and not molecule.check_valence()
    return median(times) * 1000, molecule.identity_approximate


if __name__ == '__main__':
    print('molecule     median (ms)  approximate')
    for name, text in examples():
        elapsed, approximate = benchmark(text)
        print(f'{name:<12} {elapsed:11.3f}  {approximate}')
