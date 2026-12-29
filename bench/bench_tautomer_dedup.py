#  Copyright 2026 Ramil Nugmanov <nougmanoff@protonmail.com>
"""Tautomer deduplication and separation controls for Chython, RDKit and Standard InChI.

Run from the repository root with `python -m bench.bench_tautomer_dedup --nci --orders --audit`.
Use `--chains` to exercise both directions of synthetic N-H transfers on open chains.
Use `--all-shifts` for the slower three-way comparison over every multi-form NCI group.
Use `--details` for disagreements and `--repeat 20` to time the hand-written groups.

Each engine compares its own keys. Standard InChI is generated through RDKit's InChI binding.
The optional NCI challenge uses RDKit's enumerator as the source of drawings, so it tests coverage
of that enumerator's transformations. The wider comparison includes changes a registry may deliberately
keep separate. The audit checks stability without assuming that all drawings should merge.
"""
import argparse
import random
from collections import Counter
from itertools import product
from pathlib import Path
from timeit import timeit

from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

from chython import smiles as chython_smiles
from chython.core import INFO


GROUPS = [
    # ---- annular (ring N-H / ring charge shift) -- what standardize_isomers is for
    ('annular', 'pyrazole-3-Me',        ['CC1=NNC=C1', 'CC1=CC=NN1', 'Cc1cc[nH]n1', 'Cc1ccn[nH]1']),
    ('annular', 'pyrazole-4-Me',        ['Cc1c[nH]nc1', 'Cc1cn[nH]c1']),
    ('annular', 'imidazole-4-Me',       ['CC1=CN=CN1', 'CC1=CNC=N1', 'Cc1cnc[nH]1', 'Cc1c[nH]cn1']),
    ('annular', '1,2,3-triazole-4-Me',  ['CC1=CN=NN1', 'CC1=CNN=N1', 'CC1=NNN=C1']),
    ('annular', '1,2,4-triazole-3-Me',  ['CC1=NC=NN1', 'CC1=NN=CN1']),
    ('annular', 'tetrazole-5-Me',       ['CC1=NNN=N1', 'CC1=NN=NN1']),
    ('annular', '1,2,4-triazole',       ['N1C=NC=N1', 'c1nc[nH]n1', 'c1[nH]cnn1']),
    ('annular', '1,2,3-triazole',       ['c1cn[nH]n1', 'c1c[nH]nn1']),
    ('annular', 'benzimidazole-5-Me',   ['Cc1ccc2[nH]cnc2c1', 'Cc1ccc2nc[nH]c2c1']),
    ('annular', 'indazole-5-Cl',        ['Clc1ccc2[nH]ncc2c1', 'Clc1ccc2n[nH]cc2c1']),
    ('annular', 'purine',               ['c1ncc2[nH]cnc2n1', 'c1ncc2nc[nH]c2n1']),
    ('annular', 'adenine',              ['Nc1ncnc2[nH]cnc12', 'Nc1ncnc2nc[nH]c12']),
    ('annular', 'pyrazolo[3,4-b]pyr',   ['Cc1n[nH]c2ncccc12', 'Cc1[nH]nc2ncccc12']),
    ('annular', '4-Me-imidazolium',     ['Cc1c[nH]c[nH+]1', 'Cc1c[nH+]c[nH]1']),
    ('annular', 'methylpyrazolate',     ['Cc1cc[n-]n1', 'Cc1ccn[n-]1']),
    ('annular', '4-nitroimidazole',     ['[O-][N+](=O)c1cnc[nH]1', '[O-][N+](=O)c1c[nH]cn1']),
    ('annular', 'bis-imidazole',        ['c1c[nH]cn1.Cc1c[nH]cn1', 'c1cnc[nH]1.Cc1cnc[nH]1']),
    ('annular', 'eight pyrazoles',      ['.'.join([p] * 8) for p in ('c1cc[nH]n1', 'c1ccn[nH]1')]),

    # ---- lactam / lactim (2-pyridone family) -- standardize's SMARTS rules
    ('lactam', '2-pyridone',            ['Oc1ccccn1', 'O=c1cccc[nH]1', 'OC1=CC=CC=N1']),
    ('lactam', '4-pyridone',            ['Oc1ccncc1', 'O=c1cc[nH]cc1', 'OC1=CC=NC=C1']),
    ('lactam', '2-hydroxypyrimidine',   ['Oc1ncccn1', 'O=c1[nH]cccn1', 'OC1=NC=CC=N1']),
    ('lactam', 'uracil',                ['Oc1cc[nH]c(=O)n1', 'O=c1cc[nH]c(=O)[nH]1', 'OC1=CC=NC(=O)N1']),
    ('lactam', '2-hydroxyimidazole',    ['Oc1ncc[nH]1', 'O=c1[nH]cc[nH]1']),
    ('lactam', 'N-methylacetamide',     ['OC(C)=NC', 'CNC(C)=O']),
    ('lactam', 'formamide',             ['N=CO', 'NC=O']),
    ('lactam', 'thiourea',              ['S=C(N)N', 'SC(N)=N']),
    ('lactam', 'thioformamide',         ['N=CS', 'NC=S']),
    ('lactam', '4-quinolone',           ['Oc1ccnc2ccccc12', 'O=c1cc[nH]c2ccccc12']),
    ('lactam', 'guanine',               ['Nc1nc(O)c2[nH]cnc2n1', 'Nc1nc(=O)c2[nH]cnc2[nH]1']),
    ('lactam', 'cytosine',              ['N=C1NC=CC(=O)N1', 'NC1=NC=CC(=O)N1']),

    # ---- keto/enol
    ('keto_enol', 'cyclohexanone',      ['C1(=CCCCC1)O', 'O=C1CCCCC1']),
    ('keto_enol', 'acetophenone',       ['C(=C)(O)C1=CC=CC=C1', 'CC(=O)c1ccccc1']),
    ('keto_enol', 'acetaldehyde',       ['OC=C', 'O=CC']),
    ('keto_enol', 'acetone',            ['OC(C)=C', 'O=C(C)C']),
    ('keto_enol', '3-methylbutan-2-one', ['OC(C)=C(C)C', 'CC(=O)C(C)C']),
    ('keto_enol', 'cyclohex-2-enone',   ['C1(C=CCCC1)=O', 'OC1=CC=CCC1']),

    # ---- imine/enamine
    ('imine', 'cyclohexanimine',        ['C1(CCCCC1)=N', 'C1(=CCCCC1)N']),
    ('imine', '2-ethylpyridine',        ['C1(C=CC=CN1)=CC', 'C1(=NC=CC=C1)CC', 'CCc1ccccn1']),
    ('imine', '4-aminopyrimidine',      ['N=c1nc[nH]cc1', 'Nc1ccncn1']),
    ('imine', '4-methylaminopyrimidine', ['CN=c1[nH]cncc1', 'CNc1ccncn1']),

    # ---- amidine / guanidine
    ('amidine', 'O-Me-N-Me-isourea',    ['COC(=N)NC', 'COC(N)=NC']),
    ('amidine', "N-ethyl-N'-methylguanidine", ['CCN=C(N)NC', 'CCNC(=NC)N', 'CCNC(N)=NC']),
    ('amidine', 'dimethylbiguanide',    ['CNC(N)=NC(=N)NC', 'CNC(=N)NC(=N)NC']),

    # ---- other local shifts and ring opening
    ('nitroso_oxime', 'acetoxime',      ['CC(C)=NO', 'CC(C)N=O']),
    ('nitroso_oxime', 'p-nitrosophenol', ['O=Nc1ccc(O)cc1', 'O=C1C=CC(=NO)C=C1']),
    ('nitro', 'nitroethane',            ['C([N+](=O)[O-])C', 'C(=[N+](O)[O-])C']),
    ('cyanic', 'cyanic acid',           ['C(#N)O', 'C(=N)=O']),
    ('phosphorous', 'phosphorous acid', ['[PH](=O)(O)(O)', 'P(O)(O)O']),
    ('ketene', 'methylketene',          ['CC=C=O', 'CC#CO']),
    ('ring_chain', 'glucose',           ['OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O',
                                         'OC[C@@H](O)[C@@H](O)[C@H](O)[C@@H](O)C=O']),
]

# Registry policy keeps the following pairs separate, including the two scaffold controls.
MUST_NOT_MERGE = [
    ('constitution', '2- vs 3-pyridone',        'O=c1cccc[nH]1',      'Oc1cccnc1'),
    ('constitution', '4-Me- vs 2-Me-imid',      'Cc1cnc[nH]1',        'Cc1ncc[nH]1'),
    ('N-substituted', '1-Me vs 2-Me triazole', 'Cn1ccnn1',           'Cn1nccn1'),
    ('N-substituted', '1,3- vs 1,5-diMe-pyraz', 'Cc1ccn(C)n1',        'Cc1ccnn1C'),
    ('N-substituted', '1-Me-imid vs 4-Me-imid', 'Cn1ccnc1',           'Cc1cnc[nH]1'),
    ('scaffold', 'phenol vs cyclohexadienone',  'Oc1ccccc1',          'O=C1CC=CC=C1'),
    ('scaffold', 'aniline vs cyclohexadienimine', 'Nc1ccccc1',        'N=C1CC=CC=C1'),
    ('oxidation', 'pyridine vs pyridine-N-oxide', 'c1ccncc1',         '[O-][n+]1ccccc1'),
    ('tautomer-vs-isomer', 'acetamide vs Me-formamide', 'CC(N)=O',    'CNC=O'),
    ('regio', 'indazole 1H vs 2H N-Me',         'Cn1ncc2ccccc21',     'Cn1cc2ccccc2n1'),
]


# These configurations disappear in the preferred tautomer.
LABILE = [
    ('E/Z', 'hydrazone', ['N/N=C1/NC=CC=C1', r'N/N=C1\NC=CC=C1', 'NNc1ccccn1']),
    ('E/Z', 'azoalkene', ['C/N=N/C=C/NN', r'C/N=N\C=C\NN', 'CNN=CC=NN']),
    ('tetrahedral', 'pyrazole', ['C[C@H]1N=NC=C1', 'C[C@@H]1N=NC=C1', 'Cc1[nH]ncc1']),
]

# Extra controls are scored separately so the original panel keeps its own denominator.
GUARDS = [
    ('E/Z', 'amidoxime', 'N/C(=N/O)c1[nH]cnc1', r'N/C(=N\O)c1[nH]cnc1'),
    ('E/Z', 'amidrazone', 'N/N=C/NN', r'N/N=C\NN'),
    ('E/Z', 'oxime', 'C/C=N/O', r'C/C=N\O'),
    ('chirality', 'amino alcohol', 'C[C@H](O)c1ccncc1N', 'C[C@@H](O)c1ccncc1N'),
    ('isotope', 'amino vs ring 15N', '[15NH2]c1ccncc1', 'Nc1cc[15n]cc1'),
    ('isotope', 'O-D vs C-D', '[2H]OC=C', '[2H]CC=O'),
    ('charge', 'aminopyridinium', 'Nc1cc[nH+]cc1', 'Nc1ccncc1'),
    ('regio', 'dimethylpyrazole', 'Cc1ccn(C)n1', 'Cc1cc(C)[nH]n1'),
]

_TE = rdMolStandardize.TautomerEnumerator()


def _localised(mol):
    """Return the valid localised graph, rejecting any matching that required a repair."""
    probe = mol.copy()
    result = probe.kekule(canonical=True)
    if result.unresolved or any(r.severity != INFO for r in result.log) or probe.check_valence():
        return None
    return probe


# Synthetic controls beside ring N-H and charge placements. The attachment is a single bond.
NITROGEN_GROUPS = (
    'N=[N+]=[N-]', 'C(=O)N=[N+]=[N-]', 'S(=O)(=O)N=[N+]=[N-]', 'C#N', 'NC#N', '[N+]#[C-]', '[N+]#N',
    'C#[N+]C', 'C#[N+][O-]', 'C#[N+][N-]C', '[N+](=O)[O-]', 'C=[N+]=[N-]', 'N=C=NC', 'N=C=O', 'N=C=S',
    'N=O', 'N=NC', 'C=NO', 'C=NN', 'C=[N+](C)[O-]', 'N=[N+](C)[O-]', 'N(C)N=O',
)


def _charged_rings(attached):
    """C/N rings with six pi electrons, at least two N atoms and one or two charged nitrogens."""
    donors = {'[nH]', 'n(C)', '[n-]'}
    charged = {'[nH+]', '[n+](C)', '[n-]'}
    atoms = sorted(donors | charged | {'c', 'n'})
    seen = set()
    for size in (5, 6):
        for ring in product(atoms, repeat=size - int(attached)):
            if sum(n in donors for n in ring) != 6 - size or sum(n in charged for n in ring) not in (1, 2):
                continue
            if ring.count('c') > len(ring) - 2 or ring in seen:
                continue
            if attached:
                # One carbon is fixed by the substituent, leaving only reflection symmetry.
                if ring > ring[::-1]:
                    continue
                ring += ('c',)
            else:
                for order in (ring, ring[::-1]):
                    seen.update(order[i:] + order[:i] for i in range(size))
            atom, _, branch = ring[0].partition('(')
            text = atom + '1' + ('(' + branch if branch else '') + ''.join(ring[1:]) + '1'
            if attached:
                offset = len(chython_smiles(text))
                for group in NITROGEN_GROUPS:
                    m = chython_smiles(text + group)
                    yield text + group, m, m.atom_numbers[offset:]
            else:
                yield text, chython_smiles(text), ()


def _fused_rings():
    """Sample charged five-six and six-six fused rings, each bearing a nitrogen substituent."""
    rng = random.Random(623117)
    for size in (5, 6):
        seen = set()
        for _ in range(10000):
            atoms = rng.choices(['n', 'c'], weights=[3, 7], k=size + 1)
            sites = rng.sample(range(size + 1), 2 if size == 5 else 1)
            if size == 5:
                atoms[sites[1]] = rng.choice(['[nH]', '[n-]', 'n(C)'])
            atoms[sites[0]] = rng.choice(['[nH+]', '[n+](C)'])
            if atoms.count('c') > size - 1:
                continue
            ring = 'c12' + ''.join(atoms[:size - 2]) + 'c1' + ''.join(atoms[size - 2:]) + 'c2'
            if ring in seen:
                continue
            seen.add(ring)
            text = ring + rng.choice(NITROGEN_GROUPS)
            m = chython_smiles(text)
            yield text, m, m.atom_numbers[len(chython_smiles(ring)):]
            if len(seen) >= 1250:
                break


def _group_state(mol, atoms):
    return [(mol.charge_of(n), mol.implicit_h_of(n), mol.radical_of(n),
             sorted((x, mol.order_of(n, x)) for x in mol.neighbors_of(n))) for n in atoms]


def audit_nitrogen_rings(label, rings, details):
    checked = invalid = unstable = changed = outputs = 0
    for text, m, atoms in rings:
        if _localised(m) is None:
            continue
        checked += 1
        before = m.brutto_formula, int(m)
        placed, canonical = m.copy(), m.copy()
        placed.standardize_isomers()
        canonical.canonicalize()
        forms = [placed, canonical, *m.isomer_forms()]
        outputs += len(forms)
        for form in forms:
            if form.log.lost() or _localised(form) is None or (form.brutto_formula, int(form)) != before:
                invalid += 1
                if details:
                    print(f'Invalid placement  {text}  {form}')
                break
        if atoms:
            state = _group_state(m, atoms)
            if any(_group_state(form, atoms) != state for form in forms):
                changed += 1
                if details:
                    print(f'Substituent changed  {text}')
        if canonical.canonicalize():
            unstable += 1
            if details:
                print(f'Unstable placement  {text}  {canonical}')
    print(f'{label}  {checked} inputs, {outputs} outputs, {invalid} inputs with invalid products, '
          f'{unstable} unstable, {changed} with changed substituents')


def _chain_pair(middle, left, right):
    """Same chain with the double bonds on alternate edges and one H transferred between the ends."""
    return [left + 'N' + ''.join(('=' if i % 2 == phase else '') + x for i, x in enumerate([*middle, 'N'])) + right
            for phase in (0, 1)]


def _linear_pairs():
    rng = random.Random(471658)
    ends = [('', 'C'), ('C', 'CC'), ('CC(=O)', ''), ('N#C', 'C'), ('c1ccccc1', ''), ('', 'C(=O)N'),
            ('N', 'C'), ('', 'NC'), ('[2H]', 'C'), ('NC(=N)', 'C'), ('C', 'C(=N)N'), ('CS(=O)(=O)', 'C')]
    for size in (1, 3, 5, 7, 9, 11, 15, 27):
        chains = (product('CN', repeat=size) if size < 8 else
                  (rng.choices('CN', weights=[7, 3], k=size) for _ in range(60)))
        for middle in chains:
            for left, right in ends:
                yield _chain_pair(middle, left, right)


def _branched_pairs(*, oxygen=False):
    chains = ('CCC', 'CNC', 'NCC', 'CCN', 'CCCCC', 'NCCNC', 'CNCCN', 'NNCNN', 'CCNCC', 'NNCCC', 'CNCNC', 'CCCCNCC')
    if oxygen:
        # Oximes, amidoximes and hydroxyl groups competing for the same double bonds.
        chains = ('C', *chains)
        branches = ('N', 'NC', 'NO', 'NOC', 'NC(=O)C', 'NC#N', 'NN', 'NC(=N)N', 'C(=NO)N', 'NC(=N)NO',
                    'N=C(N)NO', 'C', 'O')
        ends = [('O', tail) for tail in ('C', 'C(=O)C', 'N', '', 'CC', 'C(=N)N', 'C(=S)C', 'NC', 'c1ccccc1',
                                         'CS', 'C#N')]
        ends += [('OC', 'C'), ('OC', ''), ('CS(=O)(=O)', 'O'), ('CC(=O)', 'C(=N)N'), ('CC(=O)', 'NC'),
                 ('CC(=S)', 'NC'), ('CC(=O)', 'N'), ('CC(=O)', 'NN'), ('N', 'O'), ('CO', ''), ('CO', 'C'),
                 ('CC(=O)N', 'C(=O)C')]
    else:
        branches = ('N', 'NC', 'NN', 'NNC', 'N=NC', 'C=NC', 'C=N', 'C=NN', 'N=C(N)N', 'NC#N', 'N=[N+]=[N-]',
                    'C#N', 'C(=O)N', 'N=C=NC', 'N(C)C', 'NC(=O)C', 'C=CNC', 'N=CC=CN', 'c1ccccc1', 'c1c[nH]cn1',
                    'CC', 'C=NOC', 'C=NO')
        ends = [('', 'C'), ('C', 'CC'), ('N#C', ''), ('c1cccnc1', 'C'), ('N', 'C'), ('CC(=O)', ''), ('NC(=N)', ''),
                ('N=C', 'C')]
    for chain in chains:
        for i, atom in enumerate(chain):
            if atom == 'C':
                for branch in branches:
                    middle = list(chain)
                    middle[i] = f'C({branch})'
                    for left, right in ends:
                        yield _chain_pair(middle, left, right)


def _fixed_chain_atoms(mol):
    """Atoms of the nitrile, azide and disubstituted carbodiimide controls in the generated pairs."""
    fixed = set()
    for n in mol.atom_numbers:
        if mol.element_of(n) in (6, 7) and mol.hybridization_of(n) in (3, 5):
            fixed.add(n)
            fixed.update(m for m in mol.neighbors_of(n) if mol.order_of(n, m) in (2, 3))
    return sorted(fixed)


def audit_chains(label, pairs, details):
    random.seed(45463)
    total = protected = failed = 0
    for pair in pairs:
        total += 1
        try:
            keys = set()
            for text in pair:
                mol = chython_smiles(text)
                before = mol.brutto_formula, int(mol)
                if _localised(mol) is None:
                    raise ValueError('invalid input')
                placed = mol.copy()
                shuffle = chython_smiles(format(mol, 'r'))
                for m, fn in ((placed, placed.standardize_isomers), (mol, mol.canonicalize),
                              (shuffle, shuffle.canonicalize)):
                    fixed = _fixed_chain_atoms(m)
                    if m is mol and fixed:
                        protected += 1
                    state = _group_state(m, fixed)
                    fn()
                    if _localised(m) is None or (m.brutto_formula, int(m)) != before:
                        raise ValueError(f'valence or composition changed on {m}')
                    if fixed and state != _group_state(m, fixed):
                        raise ValueError(f'changed a fixed nitrogen group on {m}')
                    if fn() or m.log.lost():
                        raise ValueError(f'unstable or incomplete placement on {m}')
                _rdmol(str(mol))
                keys.update((mol.canonical_bytes, shuffle.canonical_bytes))
            if len(keys) != 1:
                raise ValueError('different canonical keys')
        except Exception as exc:
            failed += 1
            if details:
                print(f'Chain failed  {pair}  {exc}')
    print(f'{label}  {total} generated pairs, {protected} drawings with fixed nitrogen groups, {failed} failures')


def chython_key(smi):
    mol = chython_smiles(smi)
    mol.canonicalize()
    key = mol.canonical_bytes
    # An aromatic [nH+] has a definite valence once its ring orders are localised.
    if not len(mol) or mol.log.lost() or _localised(mol) is None:
        raise ValueError('empty, unresolved or invalid molecule')
    return key


def _rdmol(smi):
    mol = Chem.MolFromSmiles(smi)
    if mol is None or not mol.GetNumAtoms():
        raise ValueError('invalid or empty SMILES')
    return mol


def rdkit_key(smi):
    """Canonicalize each fragment separately and compare sorted canonical SMILES."""
    return '.'.join(sorted(Chem.MolToSmiles(_TE.Canonicalize(_rdmol(p))) for p in smi.split('.')))


def inchi_key(smi):
    key = Chem.MolToInchi(_rdmol(smi))
    if not key.startswith('InChI=1S/'):
        raise ValueError('no Standard InChI')
    return key


ENGINES = {'Chython': chython_key, 'RDKit': rdkit_key, 'Std InChI': inchi_key}


def report(title, groups, *, separate=False, details=False):
    """All drawings must give valid keys. Stop each comparison at its first mismatch or rejection."""
    counts, passed, errors = Counter(), Counter(), Counter()
    for category, name, *drawings in groups:
        members = drawings if separate else drawings[0]
        counts[category] += 1
        for engine, key in ENGINES.items():
            keys = set()
            for smi in members:
                try:
                    value = key(smi)
                except Exception as exc:
                    errors[engine] += 1
                    if details:
                        print(f'{engine} rejected {name}  {smi}  {exc}')
                    break
                if (separate and value in keys) or (not separate and keys and value not in keys):
                    if details:
                        print(f'{engine} misses {name}  {members[0]}  |  {smi}')
                    break
                keys.add(value)
            else:
                passed[category, engine] += 1

    def row(label, values):
        print(f'{label:<20}' + ''.join(f'{v:>13}' for v in values))

    print(f'\n{title} ({sum(counts.values())} groups)')
    row('Class', ENGINES)
    if len(counts) > 1:
        for category, size in sorted(counts.items()):
            row(category, [f'{passed[category, e]}/{size}' for e in ENGINES])
    row('Total', [f'{sum(passed[c, e] for c in counts)}/{sum(counts.values())}' for e in ENGINES])
    row('Rejected', [errors[e] for e in ENGINES])


def _neutral_n_shift(mol, form):
    """Require at least one H change and allow changes only on neutral N. Atom indices are stable."""
    if mol.GetNumAtoms() != form.GetNumAtoms():
        return False
    changed = False
    for a, b in zip(mol.GetAtoms(), form.GetAtoms()):
        if a.GetFormalCharge() != b.GetFormalCharge():
            return False
        if a.GetTotalNumHs() != b.GetTotalNumHs():
            if a.GetAtomicNum() != 7 or a.GetFormalCharge():
                return False
            changed = True
    return changed


def check_orders(groups, details):
    """Re-read each key's SMILES and shuffle the original four times, twice in Kekule form."""
    checked = errors = 0
    random.seed(445516)
    for _, identifier, drawings in groups:
        for text in drawings:
            original = chython_smiles(text)
            reference = original.copy()
            reference.canonicalize()
            for i in range(5):
                checked += 1
                try:
                    m = chython_smiles(str(reference) if i == 0 else format(original, 'r'))
                    if i >= 3:
                        m.kekule()
                        m = chython_smiles(format(m, 'r'))
                    formula = m.brutto_formula, int(m)
                    m.canonicalize()
                    if m.canonical_bytes != reference.canonical_bytes or m.canonicalize():
                        raise ValueError('different key')
                    if (m.brutto_formula, int(m)) != formula or m.log.lost():
                        raise ValueError('changed formula, charge or reported a loss')
                    if _localised(m) is None:
                        raise ValueError('invalid valence')
                except Exception as exc:
                    errors += 1
                    if details:
                        print(f'NCI {identifier} drawing {i} failed  {text}  {exc}')
    print(f'Chython SMILES and atom-order checks on neutral N-H drawings  {checked} checks, {errors} errors')


def _audit_nitrogen(source, result, counts, details):
    """Read back products independently and track changes to bonds that were triple at input."""
    multiple = [(n, x, source.order_of(n, x)) for n in source.atom_numbers if source.element_of(n) == 7
                for x in source.neighbors_of(n) if source.order_of(n, x) in (2, 3)]
    if not multiple:
        return
    counts['drawings'] += 1
    if Chem.MolFromSmiles(str(result)) is None:
        counts['unreadable'] += 1
        if details:
            print(f'RDKit refused the output  {source}  {result}')
    triples = [(n, x) for n, x, order in multiple if order == 3]
    if triples:
        counts['triples'] += 1
        if any(result.order_of(n, x) != 3 for n, x in triples):
            counts['changed'] += 1
            if details:
                print(f'Changed triple bond on nitrogen  {source}  {result}')


def _valence_sites(mol):
    probe = mol.copy()
    result = probe.kekule(canonical=True)
    sites = [f'{probe.atom(n).atomic_symbol}({probe.charge_of(n):+d}) {kind}' for n, kind in probe.check_valence()]
    if result.unresolved or any(r.severity != INFO for r in result.log):
        sites.append('unresolved or repaired Kekule form')
    return ', '.join(sorted(sites)) or 'valid'


def _audit_finding(text, result):
    """Compare each affected drawing with the run omitting local and open-chain tautomer shifts."""
    raw = chython_smiles(text)
    control = raw.copy()
    control.canonicalize(fix_tautomers=False)
    source = raw.brutto_formula, int(raw)
    product = result.brutto_formula, int(result)
    change = f'{source} -> {product}' if source != product else ''
    after = _valence_sites(result)
    same = control == result and (control.brutto_formula, int(control)) == product and _valence_sites(control) == after
    rules = ' '.join(r.rule for r in result.log if r.stage in ('standardize', 'isomers', 'neutralize'))
    return f'{_valence_sites(raw)} -> {after}', change, rules, same


def nci(*, nitrogen, audit, orders, all_shifts, details):
    """Use the public NCI First 5,000 file distributed with RDKit."""
    path = Path(RDConfig.RDDataDir) / 'NCI' / 'first_5K.smi'
    groups, all_groups = [], []
    rejected = checked = unstable = errors = losses = 0
    invalid_inputs = invalid_outputs = newly_invalid = changed_composition = 0
    nitrogen_checks, findings = Counter(), Counter()
    for line in path.read_text().splitlines():
        smi, identifier = line.split()[:2]
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            rejected += 1
            continue
        ns = [a for a in mol.GetAtoms() if a.GetAtomicNum() == 7 and not a.GetFormalCharge()]
        eligible = nitrogen and len(ns) >= 2 and any(a.GetTotalNumHs() for a in ns)
        if not (eligible or audit or all_shifts):
            continue
        base = Chem.MolToSmiles(mol)
        forms, selected = {base}, {base}
        for form in _TE.Enumerate(mol):
            text = Chem.MolToSmiles(form)
            forms.add(text)
            if eligible and _neutral_n_shift(mol, form):
                selected.add(text)
        if len(selected) > 1:
            groups.append(('neutral N-H', identifier, sorted(selected)))
        if len(forms) <= 1:
            continue
        if all_shifts:
            all_groups.append(('all shifts', identifier, sorted(forms)))
        if audit:
            for text in sorted(forms):
                checked += 1
                try:
                    m = chython_smiles(text)
                    source = _localised(m)
                    before = m.brutto_formula, int(m)
                    invalid_inputs += source is None
                    m.canonicalize()
                    key = m.canonical_bytes
                    if source is not None:
                        _audit_nitrogen(source, m, nitrogen_checks, details)
                    invalid = _localised(m) is None
                    changed = (m.brutto_formula, int(m)) != before
                    if invalid or changed:
                        findings[identifier, _audit_finding(text, m)] += 1
                    if invalid:
                        invalid_outputs += 1
                        newly_invalid += source is not None
                        if details:
                            print(f'NCI {identifier} invalid output, input valid={source is not None}  {text}  {m}')
                    if changed:
                        changed_composition += 1
                        if details:
                            print(f'NCI {identifier} changed formula or charge  {text}  {m}')
                    if m.log.lost():
                        losses += 1
                        if details:
                            print(f'NCI {identifier} reports a loss  {text}  {m.log.lost()}')
                    if m.canonicalize() or m.canonical_bytes != key:
                        unstable += 1
                        if details:
                            print(f'NCI {identifier} changes on a second pass  {text}')
                except Exception as exc:
                    errors += 1
                    if details:
                        print(f'NCI {identifier} failed  {text}  {exc}')

    print(f'\nNCI source records rejected by the RDKit reader  {rejected}')
    if nitrogen:
        print(f'RDKit-generated neutral nitrogen shifts  {sum(len(g[2]) for g in groups)} drawings')
        report('NCI groups giving one key', groups, details=details)
    if orders:
        check_orders(groups, details)
    if audit:
        print(f'Chython stability on all NCI groups with multiple forms  {checked} drawings, '
              f'{unstable} changed on repetition, {losses} reported a loss, {errors} errors')
        print(f'Chython valence  {invalid_inputs} invalid inputs, {invalid_outputs} invalid outputs, '
              f'{newly_invalid} newly invalid, {changed_composition} formula or charge changes')
        same = sum(count for (_, finding), count in findings.items() if finding[-1])
        print(f'Affected drawings with the same key, valence and composition at fix_tautomers=False  '
              f'{same}/{sum(findings.values())}')
        if details:
            for (identifier, (sites, change, rules, same)), count in findings.items():
                print(f'NCI {identifier}  {count}x  {sites}  {change}  {rules}  same with shifts off={same}')
        print(f"Multiply bonded nitrogen  {nitrogen_checks['drawings']} valid inputs, "
              f"{nitrogen_checks['unreadable']} RDKit read failures, {nitrogen_checks['triples']} with triple bonds, "
              f"{nitrogen_checks['changed']} with changed triple bonds")
        audit_nitrogen_rings('Charged nitrogen rings', _charged_rings(attached=False), details)
        audit_nitrogen_rings('Substituted charged nitrogen rings', _charged_rings(attached=True), details)
        audit_nitrogen_rings('Substituted fused nitrogen rings', _fused_rings(), details)
    if all_shifts:
        report('All RDKit-generated NCI shifts giving one key, including protected forms', all_groups, details=details)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--nci', action='store_true', help='compare neutral nitrogen shifts from NCI')
    parser.add_argument('--orders', action='store_true', help='include --nci and check SMILES and atom order')
    parser.add_argument('--audit', action='store_true', help='check Chython stability, valences and charged rings')
    parser.add_argument('--chains', action='store_true', help='test linear and branched N-H shifts in both directions')
    parser.add_argument('--all-shifts', action='store_true', help='compare all NCI shifts, including protected forms')
    parser.add_argument('--details', action='store_true', help='list missed groups and errors')
    parser.add_argument('--repeat', type=int, default=0, help='number of timing runs on the hand-written groups')
    args = parser.parse_args()
    RDLogger.DisableLog('rdApp.*')
    print(f'Chython working tree, RDKit {Chem.rdBase.rdkitVersion}, Standard InChI {Chem.GetInchiVersion()}')
    report('Hand-written groups giving one key', GROUPS, details=args.details)
    report('Labile configurations giving one key', LABILE, details=args.details)
    report('Pairs kept separate', MUST_NOT_MERGE, separate=True, details=args.details)
    report('Additional separation controls', GUARDS, separate=True, details=args.details)
    if args.chains:
        audit_chains('Linear N-H shifts', _linear_pairs(), args.details)
        audit_chains('Branched N-H shifts', _branched_pairs(), args.details)
        audit_chains('N-H shifts with competing oxygen groups', _branched_pairs(oxygen=True), args.details)
    if args.nci or args.orders or args.audit or args.all_shifts:
        nci(nitrogen=args.nci or args.orders, audit=args.audit, orders=args.orders,
            all_shifts=args.all_shifts, details=args.details)
    if args.repeat > 0:
        flat = [s for _, _, group in GROUPS for s in group]
        for engine, key in ENGINES.items():
            elapsed = timeit(lambda: [key(s) for s in flat], number=args.repeat)
            print(f'{engine:<12} {len(flat) * args.repeat / elapsed:>8.0f} drawings/s')


if __name__ == '__main__':
    main()
