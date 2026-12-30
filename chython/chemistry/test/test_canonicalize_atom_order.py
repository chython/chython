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
"""`canonicalize()` returns one representation per compound, whatever the atom order and Kekule form.

Each drawing is a random atom order of the compound, written aromatic or re-kekulised in that order --
the second gives a different Kekule form per order wherever the compound has several.  The fullerenes
and porphyrinoids are where the stored ring basis, the kekuliser's search order and a tie between
mobile-hydrogen placements each followed the atom order; the benzenoids are controls.
"""
import random

from pytest import mark

from .. import canonicalize, isomer_forms   # the import injects the methods
from ...core import read_smiles as smiles


C60 = ('c12c3c4c5c1c1c6c7c2c2c8c3c3c9c4c4c%10c5c5c1c1c6c6c%11c7c2c2c7c8c3c3c8c9c4c4c9c%10c5c5c1c1c6c6c%11'
       'c2c2c7c3c3c8c4c4c9c5c1c1c6c2c3c41')
#: PCBM, [6,6]-phenyl-C61-butyric acid methyl ester, in one Kekule form.
PCBM = ('C1=2C3=C4C=5C=6C7=C8C=9C=5C5=C3C=3C=%10C%11%12C(C%13=CC=CC=C%13)(CCCC(OC)=O)C%115C=9C=5C=9C=%11'
        'C%13=C%14C=%15C=%16C%17=C%18C=%15C=%11C=5C%12=C%18C=%10C=5C(C1=3)=C1C(C%17=5)=C3C5=C%10C=%11C=%12'
        'C(C=6C4=C4C=2C1=C5C4=%12)=C1C=%11C(=C%13C(=C71)C=98)C%14=C%10C=%163')
#: phthalocyanine, CAS 574-93-6, and 5,10,15,20-tetraphenylporphyrin, CAS 917-23-7.
PHTHALOCYANINE = 'c1ccc2c(c1)c1nc2nc2[nH]c(nc3nc(nc4[nH]c(n1)c1ccccc41)c1ccccc31)c1ccccc21'
TPP = 'c1ccc(cc1)-c1c2ccc(n2)c(-c2ccccc2)c2ccc([nH]2)c(-c2ccccc2)c2ccc(n2)c(-c2ccccc2)c2ccc1[nH]2'
PORPHINE = 'c1cc2cc3ccc(cc4ccc(cc5ccc(cc1n2)[nH]5)n4)[nH]3'

CASES = {
    'C60': C60,
    'PCBM': PCBM,
    'phthalocyanine': PHTHALOCYANINE,
    'tetraphenylporphyrin': TPP,
    'porphine': PORPHINE,
    'naphthalene': 'c1ccc2ccccc2c1',
    'pyrene': 'c1cc2ccc3cccc4ccc(c1)c2c34',
    'triphenylene': 'c1ccc2c(c1)c1ccccc1c1ccccc21',
    'biphenylene': 'c1ccc2c(c1)-c1ccccc1-2',
}


def drawings(text, count):
    base = smiles(text)
    rng = random.getstate()
    random.seed(20260928)
    try:
        for i in range(count):
            order = smiles(format(base, 'r'))
            if i % 2:
                order.kekule()
                order = smiles(format(order, 'r'))
            yield order
    finally:
        random.setstate(rng)


@mark.parametrize('name', CASES)
def test_twenty_atom_orders_give_one_representation(name):
    forms = set()
    for molecule in drawings(CASES[name], 20):
        molecule.canonicalize()
        forms.add((str(molecule), molecule.canonical_bytes))
    assert len(forms) == 1, sorted(forms)


@mark.parametrize('name', ['C60', 'PCBM', 'phthalocyanine', 'tetraphenylporphyrin', 'porphine'])
def test_the_canonical_string_reads_back_to_itself(name):
    for molecule in drawings(CASES[name], 4):
        molecule.canonicalize()
        text = str(molecule)
        again = smiles(text)
        again.canonicalize()
        assert again.canonical_bytes == molecule.canonical_bytes
        assert str(again) == text


def test_every_face_of_c60_is_aromatic_from_every_order():
    for molecule in drawings(C60, 20):
        molecule.canonicalize()
        assert all(bond.order == 4 for bond in molecule.bonds())


@mark.parametrize('text', ['CC1=CC2=CC=C3C=CC=C4C=CC(=C1)[C@]2(C)[C@@]34C',
                           'CC=1C=C2C=CC3=CC=CC4=CC=C(C=1)[C@]2(C)[C@@]34C'])
def test_a_perimeter_thiele_does_not_take_keeps_its_bonds_and_its_configuration(text):
    """2,15,16-trimethyl-15,16-dihydropyrene: the 14-atom perimeter has two matchings and no aromatic form.

    Rewriting one matching onto the other on the same atoms keeps the stated parities while moving the
    bonds they are read against, which gives another stereoisomer.  So nothing is rewritten.
    """
    molecule = smiles(text)
    before = molecule.copy()
    molecule.canonicalize()
    assert molecule == before, 'canonicalize() changed the compound'
    assert not any(r.rule == 'kekule-form:canonical' for r in molecule.log)


def test_an_amidine_geometry_does_not_depend_on_the_atom_order():
    """A C=N is labile, so neither N-benzyl-N'-ethyl-N''-methylguanidine drawn E nor N,N-dimethylacetamidine
    N-methylimine keeps a geometry, and each lands on one string from every atom order."""
    for text in ('CN/C(/NCc1ccccc1)=N/CC', 'CN(C)/C(/C)=N/C'):
        m = smiles(text)
        out = set()
        for _ in range(20):
            r = smiles(format(m, 'r'))
            canonicalize(r)
            out.add(str(r))
        assert len(out) == 1, out
        assert '/' not in out.pop()


def test_folding_an_explicit_hydrogen_keeps_the_configuration_from_every_atom_order():
    """Bromochlorodeuteromethane drawn with an explicit [H]: folding it into the count re-expresses the sign
    against the implicit direction, so each enantiomer lands on one molecule from every atom order."""
    from .. import implicify_hydrogens
    for text, folded in (('[H][C@]([2H])(Cl)Br', '[C@H]([2H])(Cl)Br'), ('[H][C@@]([2H])(Cl)Br', '[C@@H]([2H])(Cl)Br')):
        m = smiles(text)
        for _ in range(20):
            r = smiles(format(m, 'r'))
            implicify_hydrogens(r)
            assert r == smiles(folded), (text, str(r))


def test_an_and_member_perception_alone_does_not_mark_survives_canonicalize():
    """3-Phenoxytropane with C3 in an AND group and its bridgeheads open is the exo and endo mixture: C3 is not
    stereogenic by itself, but its label states something, so the string `str()` writes canonicalizes as the
    drawing does."""
    m = smiles('CN1[C@H]2CC[C@@H]1C[C@@H](C2)Oc1ccccc1 |&1:7|')
    direct = m.copy()
    canonicalize(direct)
    written = smiles(str(m))
    canonicalize(written)
    assert str(direct) == str(written) and '&1' in str(direct)


@mark.parametrize('endo, exo', [
    ('CN1CC(=O)N=C1N', 'CN1CC(=O)NC1=N'),                 # creatinine, CID 588
    ('NC1=NCCN1', 'N=C1NCCN1'),                           # 2-aminoimidazoline, CID 66213
    ('NC1=NCCCS1', 'N=C1NCCCS1'),
    ('NC1=NCC(C)CS1', 'N=C1NCC(C)CS1'),
    ('NC1=Nc2ccccc2CN1', 'N=C1Nc2ccccc2CN1'),
    ('NC1=NS(=O)(=O)CC1', 'N=C1NS(=O)(=O)CC1'),
    ('O=C1N=C(NC)SC1', 'O=C1NC(=NC)SC1'),
    ('O=C1NN=C2C(=C1N)N=CO2', 'N1c2c(nco2)C(C(=O)N1)=N'),
    ('C1=C(N=N)C(=O)N(C)N1', 'C1=NN(C)C(=O)C1=NN'),
    ('C1=C(C=N)C(=O)NN1', 'NC=C1C=NNC1=O'),
])
def test_a_ring_prefers_endocyclic_double_bonds_and_keeps_its_carbonyl(endo, exo):
    assert _one_form((endo, exo)) == smiles(endo)


@mark.parametrize('forms', [
    ('CC1=NN(C)C(=O)C1=CNc1ccccc1', 'CC1=C(C=Nc2ccccc2)C(=O)N(C)N1'),
    ('CC1=NN(C)C(=O)C1=CNNC(=O)c1ccccc1', 'CC1=C(C=NNC(=O)c2ccccc2)C(=O)N(C)N1'),
    ('CC1=NN(C)C(=O)C1=CNNC=O', 'CC1=C(C=NNC=O)C(=O)N(C)N1'),
    ('C1=NN(C)C(=O)C1=NNc1ccncc1', 'C1=C(N=Nc2ccncc2)C(=O)N(C)N1'),
    ('C1=NN(C)C(=O)C1=NNc1ccc(N)cc1', 'C1=C(N=Nc2ccc(N)cc2)C(=O)N(C)N1',
     'C1=C(NN=C2C=CC(=N)C=C2)C(=O)N(C)N1'),
    ('C1=NNC(=O)C1=NNc1cccs1', 'C1=C(N=Nc2cccs2)C(=O)NN1', 'N(C1=CN=NC1=O)Nc1cccs1'),
], ids=['arylaminomethylene', 'benzoylhydrazinomethylene', 'formylhydrazinomethylene',
        'arylhydrazono', 'quinoid-arylhydrazono', 'unsubstituted-ring-nh'])
def test_a_pyrazolone_prefers_the_conjugated_side_chain_nh(forms):
    assert _one_form(forms) == smiles(forms[0])


def test_pyrazolone_isomer_placement_accepts_a_kekule_aryl_group():
    molecule = smiles('C1=C(N=Nc2ccncc2)C(=O)N(C)N1')
    assert not molecule.kekule().unresolved and not molecule.aromatic_bond_count
    assert molecule.standardize_isomers()
    molecule.thiele()
    assert molecule == smiles('C1=NN(C)C(=O)C1=NNc1ccncc1')
    assert not molecule.standardize_isomers()


@mark.parametrize('text', ['C1=NN(C)C(=O)/C1=N/Nc1ccncc1', r'C1=NN(C)C(=O)/C1=N\Nc1ccncc1'])
def test_a_pyrazolone_keeps_a_configured_hydrazone(text):
    assert _one_form((text,)) == smiles(text)


@mark.parametrize('diketone', ['CC(=O)CC(=O)C', 'O=C1CC(=O)CCC1'])
def test_a_1_3_diketone_keeps_both_carbonyls(diketone):
    assert _one_form((diketone,)) == smiles(diketone)


@mark.parametrize('preferred, other', [
    ('C1=CNC=NC1', 'C1=CN=CNC1'),
    ('C1=CNC(C)=NC1', 'C1=CN=C(C)NC1'),
    ('C1=CNC(N)=NC1', 'C1=CN=C(N)NC1'),
])
def test_a_dihydropyrimidine_keeps_the_n_h_next_to_the_ring_alkene(preferred, other):
    assert _one_form((preferred, other)) == smiles(preferred)


@mark.parametrize('drawings', [
    ('NC1=Nc2ccncc2C(N)=Nc2ccncc21', 'N=C1Nc2ccncc2C(N)=Nc2ccncc21'),
    ('o1ccc2N=C(c3occc3N=C(N)c21)N', 'o1ccc2NC(c3occc3N=C(N)c21)=N',
     'O1C=CC2=NC(=C3OC=CC3=NC(N)=C12)N'),
])
def test_a_fused_eight_ring_keeps_both_amines_and_the_flanking_aromatic_rings(drawings):
    assert _one_form(drawings) == smiles(drawings[0])


def test_a_fused_triazole_is_not_an_exocyclic_imine():
    m = _one_form(('O=C1C=CNC2=NC=NN12', 'O=C1C=CN=C2NC=NN12'))
    assert m.aromatic_bond_count == 5
    assert not any(r.rule == 'groups:57' for r in m.log)


def test_a_metal_bound_amidine_keeps_its_imine_and_hydrogen_count():
    text = 'NC=N[Ni]Br'
    assert _one_form((text,)) == smiles(text)


def test_a_sulfonimidamide_is_one_molecule_from_either_tautomer():
    """N-methylbenzenesulfonimidamide: the S=N moves with the hydrogen as an amidine C=N does, the S=O stays,
    and a configured sulfur keeps its sign, since its four neighbours are the same atoms either way."""
    for pair in (('c1ccccc1S(=O)(=N)NC', 'c1ccccc1S(=O)(N)=NC'), ('c1ccccc1[S@](=O)(=N)NC', 'c1ccccc1[S@](=O)(N)=NC')):
        out = set()
        for text in pair:
            m = smiles(text)
            for _ in range(8):
                r = smiles(format(m, 'r'))
                canonicalize(r)
                out.add(str(r))
        assert len(out) == 1, out


@mark.parametrize('text', ['OC(=O)CN(CC(O)=O)CCN(CC(O)=O)CC(O)=O.[Na].[Na]',        # disodium EDTA, CAS 139-33-3
                           '[NH4+].[Na+].[Na+].OC(CC([O-])=O)(CC([O-])=O)C([O-])=O'])   # sodium ammonium citrate
def test_a_salt_charges_the_same_sites_from_every_atom_order(text):
    """Two of EDTA's four equivalent carboxyls take the sodium charges, and one of citrate's three carboxylates
    takes the ammonium proton -- which ones is the canonical order's choice and never the atom numbering's."""
    m = smiles(text)
    out = set()
    for _ in range(12):
        r = smiles(format(m, 'r'))
        canonicalize(r)
        out.add(str(r))
    assert len(out) == 1, out


#: (name, PubChem CID, tautomer drawings, the canonical string or None when only convergence is asserted)
AMIDINES = [
    ('creatinine', 588, ['CN1CC(=O)N=C1N', 'CN1CC(=O)NC1=N'], 'O=C1N=C(N)N(C)C1'),
    ('2-aminoimidazoline', 66213, ['NC1=NCCN1', 'N=C1NCCN1'], None),
    ('2-amino-1,4,5,6-tetrahydropyrimidine', 69625, ['NC1=NCCCN1', 'N=C1NCCCN1'], None),
    ('glycocyamidine', 10979, ['NC1=NC(=O)CN1', 'N=C1NC(=O)CN1', 'NC1=NCC(=O)N1'], 'O=C1NC(=NC1)N'),
    ('isocytosine', 66950, ['Nc1nccc(=O)[nH]1', 'NC1=NC(=O)C=CN1', 'N=C1NC=CC(=O)N1', 'Nc1nc(O)ccn1'],
     'O=C1NC(=NC=C1)N'),
    ('cytosine', 597, ['Nc1cc[nH]c(=O)n1', 'N=c1cc[nH]c(=O)[nH]1', 'NC1=NC(=O)NC=C1'], 'O=C1NC=CC(N)=N1'),
    ('2-aminopyridine', 10439, ['Nc1ccccn1', 'N=C1C=CC=CN1'], 'c1cccnc1N'),
    ('4-aminopyridine', 1727, ['Nc1ccncc1', 'N=C1C=CNC=C1'], 'c1cc(N)ccn1'),
    ('4-aminoquinoline', 68476, ['Nc1ccnc2ccccc12', 'N=C1C=CNc2ccccc12'], None),
    ('1,2,3,4-tetrahydro-1,6-naphthyridine', 12018703, ['C1CNc2ccncc2C1', 'C1CN=C2C=CNC=C2C1'], 'c1ncc2CCCNc2c1'),
    ('1,2,3,4-tetrahydro-1,8-naphthyridine', 13047367, ['C1CNc2ncccc2C1', 'C1CN=C2C(C1)=CC=CN2'], None),
    ('2-aminobenzimidazole', 13624, ['Nc1nc2ccccc2[nH]1', 'N=C1Nc2ccccc2N1'], 'c1ccc2c(c1)nc(N)[nH]2'),
    ('acetamidine', 67170, ['CC(=N)N', 'CC(N)=N'], None),
    ('N-methylacetamidine', 81059, ['CC(=N)NC', 'CC(=NC)N'], None),
    ('benzamidine', 2332, ['NC(=N)c1ccccc1', 'N=C(N)c1ccccc1'], None),
    ("N,N'-diphenylformamidine", 7535, ['C(=Nc1ccccc1)Nc1ccccc1', 'C(Nc1ccccc1)=Nc1ccccc1'], None),
    ('guanidine', 3520, ['NC(N)=N', 'N=C(N)N'], None),
    ('methylguanidine', 10111, ['CNC(N)=N', 'CN=C(N)N'], None),
    ('creatine', 586, ['CN(CC(=O)O)C(N)=N', 'CN(CC(O)=O)C(=N)N'], None),
    ('L-arginine', 6322, ['N[C@@H](CCCNC(N)=N)C(=O)O', 'N[C@@H](CCCN=C(N)N)C(=O)O'], None),
    ('metformin', 4091, ['CN(C)C(=N)NC(N)=N', 'CN(C)C(N)=NC(N)=N', 'CN(C)C(=N)N=C(N)N'], None),
    ('dicyandiamide', 10005, ['N#CN=C(N)N', 'N#CNC(N)=N'], None),
    ('amiloride', 16231, ['NC(=N)NC(=O)c1nc(Cl)c(N)nc1N', 'NC(N)=NC(=O)c1nc(Cl)c(N)nc1N'], None),
]


def _one_form(texts):
    """Verify the key, formula, charge, valence and fixed point from every spelling and atom order."""
    out = set()
    for text in texts:
        for m in drawings(text, 8):
            formula, charge = m.brutto_formula, int(m)
            canonicalize(m)
            assert (m.brutto_formula, int(m)) == (formula, charge), text
            assert not m.log.lost(), (text, m.log.lost())
            probe = m.copy()
            assert not probe.kekule().unresolved and not probe.check_valence(), (text, str(m))
            out.add((str(m), m.canonical_bytes))
            assert not canonicalize(m), (text, str(m))
    assert len(out) == 1, out
    [(canonical, key)] = out
    back = smiles(canonical)
    canonicalize(back)
    assert str(back) == canonical and back.canonical_bytes == key
    return back


@mark.parametrize('name, cid, texts, expected', AMIDINES, ids=[row[0] for row in AMIDINES])
def test_an_amidine_or_guanidine_is_one_molecule_from_every_tautomer_and_drawing(name, cid, texts, expected):
    """Cyclic amidines prefer an endocyclic C=N and retain C=O."""
    canonical = _one_form(texts)
    if expected is not None:
        assert str(canonical) == expected, name


def test_protoporphyrin_ix_has_one_matching_for_each_placement():
    """NCI 2632. Equivalent Kekule forms can leave different pyrroles aromatic at the same N-H sites."""
    molecule = _one_form((
        'C=CC1=C(C)c2cc3[nH]c(cc4[nH]c(cc5nc(cc1n2)C(C)=C5C=C)c(C)c4CCC(=O)O)c(CCC(=O)O)c3C',
        'C=1C2=NC(C(C)=C2C=C)=CC=2NC(C=C3C(=C(C)C(=CC=4C(C=C)=C(C)C=1N=4)N3)CCC(=O)O)=C(C=2C)CCC(O)=O',
    ))
    forms = isomer_forms(molecule)
    assert len(forms) == 6    # two hydrogens on four inequivalent nitrogens
    for form in forms:
        assert form.brutto_formula == molecule.brutto_formula
        probe = form.copy()
        assert not probe.kekule().unresolved and not probe.check_valence()
        canonicalize(form)
        assert form.canonical_bytes == molecule.canonical_bytes


# Synthetic substituents on the same 4-iminopyridine and N-methylamidine scaffolds.
FIXED_NITROGEN = {
    'azide': 'N=[N+]=[N-]',
    'acyl azide': 'C(=O)N=[N+]=[N-]',
    'sulfonyl azide': 'S(=O)(=O)N=[N+]=[N-]',
    'nitrile': 'C#N',
    'isocyanide': '[N+]#[C-]',
    'diazonium': '[N+]#N',
    'nitrilium': 'C#[N+]C',
    'nitrile oxide': 'C#[N+][O-]',
    'nitrile imine': 'C#[N+][N-]C',
    'nitro': '[N+](=O)[O-]',
    'diazo': 'C=[N+]=[N-]',
    'carbodiimide': 'N=C=NC',
    'isocyanate': 'N=C=O',
    'isothiocyanate': 'N=C=S',
    'nitroso': 'N=O',
    'azo': 'N=NC',
    'oxime': 'C=NO',
    'hydrazone': 'C=NN',
    'nitrone': 'C=[N+](C)[O-]',
    'azoxy': 'N=[N+](C)[O-]',
    'nitrosamine': 'N(C)N=O',
}


@mark.parametrize('group', FIXED_NITROGEN.values(), ids=FIXED_NITROGEN)
def test_a_multiple_bond_on_a_neighbouring_nitrogen_stays_in_place(group):
    """The imine can take an H from the ring. Every atom of the substituent must keep its state."""
    imine, amine = 'N=C1C=CNC=C1' + group, 'Nc1ccncc1' + group
    m = smiles(imine)
    before = m.copy()
    assert m.standardize_isomers() and m == smiles(amine)
    for n in m.atom_numbers[7:]:
        assert m.implicit_h_of(n) == before.implicit_h_of(n)
        assert m.charge_of(n) == before.charge_of(n)
        assert all(m.order_of(n, x) == before.order_of(n, x) for x in m.neighbors_of(n))
    assert _one_form((imine, amine)) == smiles(amine)


@mark.parametrize('group', FIXED_NITROGEN.values(), ids=FIXED_NITROGEN)
def test_only_the_amidine_double_bond_moves_in_reaction_forms(group):
    a, b = smiles('CN=C(N)' + group), smiles('CNC(=N)' + group)
    expected = {a.canonical_bytes, b.canonical_bytes}
    for source in (a, b):
        forms = isomer_forms(source)
        assert {m.canonical_bytes for m in forms} == expected
        assert all(not m.check_valence() for m in forms)
        source.standardize_isomers()
    assert a == b and not a.check_valence()


@mark.parametrize('canonical, spellings', [
    ('CC#N', ('C=C=N', 'C#CN')),                      # acetonitrile
    ('CCC#N', ('CC=C=N', 'CC#CN')),                   # propionitrile
    ('CC(C)C#N', ('CC(C)=C=N',)),                     # isobutyronitrile
    ('C=CC#N', ('C=C=C=N',)),                         # acrylonitrile
    ('N#CCC#N', ('N#CC=C=N', 'N=C=C=C=N')),          # malononitrile
    ('NC#N', ('N=C=N',)),                             # cyanamide
    ('CNC#N', ('CN=C=N',)),                           # methylcyanamide
    ('N#CNc1ccccc1', ('N=C=Nc1ccccc1',)),             # phenylcyanamide
    ('N#CNC#N', ('N=C=NC#N',)),                       # dicyanamine
    ('N#CC(C#N)N=[N+]=[N-]', ('N=C=C(C#N)N=[N+]=[N-]',)),
    ('[15N]#C[13CH3]', ('[15NH]=C=[13CH2]',)),
])
def test_terminal_ketenimines_and_carbodiimides_recover_the_nitrile(canonical, spellings):
    assert _one_form((canonical, *spellings)) == smiles(canonical)
    for text in spellings:
        m = smiles(text)
        canonicalize(m, fix_tautomers=False)
        assert m != smiles(canonical)


@mark.parametrize('text', [
    'CN=C=C', 'CN=C=NC', 'N=C=O', 'N=C=S', 'COC#N', 'CSC#N', 'C[N+]#[C-]',
    'CC=N', 'N=C(N)N', 'C=C=[N+]=C', 'C=C=[N-]', '[2H]N=C=C', '[2H]N=C=NC',
])
def test_nitrile_formation_requires_a_mobile_terminal_n_h_and_a_carbon_or_nitrogen_acceptor(text):
    m = smiles(text)
    assert not m.check_valence()
    key = m.canonical_bytes
    assert not canonicalize(m) and m.canonical_bytes == key and not m.check_valence()


@mark.parametrize('preferred, other', [
    ('NC=CC=NC', 'N=CC=CNC'),                        # a terminal amino group
    ('NC=CC=CC=NC', 'N=CC=CC=CNC'),
    ('N=CC=CNC(=O)C', 'NC=CC=NC(=O)C'),             # an amide retains its N-H
    ('N=CC=CNC(=S)C', 'NC=CC=NC(=S)C'),
    ('N=CC=CNS(=O)(=O)C', 'NC=CC=NS(=O)(=O)C'),
    ('CNN=CC=N', 'CN=NC=CN'),                       # hydrazone and azoalkene
    ('CNC=CC=NN', 'CN=CC=CNN'),
    ('CNC=CC=NO', 'CN=CC=CNO'),                     # oxime and oxime ether
    ('CNC=CC=NOC', 'CN=CC=CNOC'),
    ('NC=CC=NC#N', 'N=CC=CNC#N'),                   # a nitrile stays triple
])
def test_a_conjugated_chain_has_a_preferred_n_h_distribution(preferred, other):
    assert _one_form((preferred, other)) == smiles(preferred)
    m = smiles(other)
    assert not canonicalize(m, fix_tautomers=False)
    assert m.standardize_isomers() and m == smiles(preferred)
    assert [r.rule for r in m.log if r.stage == 'isomers'] == ['isomers:chain']
    assert not m.standardize_isomers()


@mark.parametrize('texts', [
    ('CCNC=CC=NC', 'CCN=CC=CNC'),
    ('NC=NC=CC=NC', 'N=CN=CC=CNC', 'N=CNC=CC=NC'),
    ('N=CC=C(N)C=CNC', 'NC=CC(=N)C=CNC', 'NC=CC(N)=CC=NC'),
    ('c1ccccc1NC=CC=NC', 'c1ccccc1N=CC=CNC'),
])
def test_branches_and_amidines_along_an_open_chain_converge(texts):
    _one_form(texts)


@mark.parametrize('end', ['O', 'OC', 'N'])
def test_an_amidine_and_its_chain_prefer_the_same_oxime_or_hydrazone(end):
    preferred = f'NC(=N{end})C=CNCC'
    assert _one_form((preferred, f'N=C(N{end})C=CNCC', f'NC(N{end})=CC=NCC')) == smiles(preferred)


@mark.parametrize('preferred, a, b', [
    ('NC(=O)CC=NC', 'N=C(O)C=CNC', 'NC(O)=CC=NC'),
    ('NC(=S)C=CNC', 'N=C(S)C=CNC', 'NC(S)=CC=NC'),
    ('N=CC(=O)CC=CN', 'N=CC(O)=CC=CN', 'NC=C(O)C=CC=N'),
    ('CC(=O)NC(=O)C=NNNN', 'CC(=O)N=C(O)C=NNNN', 'CC(=O)NC(O)=CN=NNN'),
])
def test_chain_placement_precedes_a_carbonyl_repair_that_would_interrupt_the_chain(preferred, a, b):
    assert _one_form((preferred, a, b)) == smiles(preferred)
    for text in a, b:
        m = smiles(text)
        assert not canonicalize(m, fix_tautomers=False)


@mark.parametrize('ring, quinoid', [
    ('c1ccc2ccccc2n1', 'C1C=Cc2ccccc2N1'),    # NCI 697
    ('c1ccnc2ccccc12', 'C1C=CNc2ccccc21'),    # NCI 698
])
def test_the_two_arms_of_a_thiocarbohydrazide_recover_the_aromatic_hydrazone(ring, quinoid):
    preferred = 'NNC(=S)NN=C' + ring
    forms = ['N=NC(=S)NNC=', 'NNC(=S)N=NC=', 'N=NC(S)=NNC=', 'NN=C(S)N=NC=']
    assert _one_form([preferred, *(arm + quinoid for arm in forms)]) == smiles(preferred)


@mark.parametrize('atom', ['O', 'S'])
def test_a_carbohydrazide_retains_its_carbonyl_and_prefers_the_hydrazone(atom):
    preferred = f'NNC(={atom})NN=CC=N'
    forms = (preferred, f'N=NC(={atom})NNC=CN', f'NNC(={atom})N=NC=CN')
    assert _one_form(forms) == smiles(preferred)


def test_an_imidazole_and_its_chain_use_the_same_ranking_in_all_four_drawings():
    _one_form([text.format(ring) for ring in ('c1c[nH]cn1', 'c1cnc[nH]1')
               for text in ('c1cccnc1N=CC({})=CNC', 'c1cccnc1NC=C({})C=NC')])


@mark.parametrize('text', [
    'NC=CCC=NC', 'CCN(C)C=CC=N', 'N=CC=C[NH2+]C', '[2H]N(C)C=CC=N',
    'N=CC=CN=[N+]=[N-]', 'N=CC=CC#N', 'CNC=CC=NO', 'CNC=CC=NOC',
    'NC=C/C=N/NC', r'NC=C/C=N\NC', 'N/N=C(C=CN)/N', r'N/N=C(C=CN)\N',
    'O/N=C/C=CN', r'O/N=C\C=CN',
    'CN=NC(=S)NNC', 'N=NC(=O)NC', 'N=NC(=S)N([2H])NC', 'N=NC(=O)NN(C)C',
])
def test_an_open_chain_respects_fixed_sites_and_stated_geometry(text):
    m = smiles(text)
    before = m.canonical_bytes
    assert not m.check_valence()
    assert not m.standardize_isomers()
    assert not canonicalize(m) and m.canonical_bytes == before


@mark.parametrize('e, z, preferred', [
    ('C/N=N/C=CN', r'C/N=N\C=CN', 'CNN=CC=N'),
    ('N=C/C=C/C=CNC', r'N=C/C=C\C=CNC', 'NC=CC=CC=NC'),
    ('NNC(=S)/N=N/C=CN', r'NNC(=S)/N=N\C=CN', 'NNC(=S)NN=CC=N'),
])
def test_a_chain_can_move_a_configured_double_bond(e, z, preferred):
    for text in (e, z):
        m = smiles(text)
        before = m.brutto_formula, int(m)
        assert m.standardize_isomers() and m == smiles(preferred)
        assert (m.brutto_formula, int(m)) == before and not m.check_valence()
        assert not m.standardize_isomers()


def test_an_exocyclic_imine_on_a_conjugated_ring_is_logged():
    m = smiles('N=C1C=CC=CN1')
    canonicalize(m)
    assert str(m) == 'c1cccnc1N'
    assert [r.atoms for r in m.log if r.rule == 'isomers:exocyclic-imine'] == [(1, 2, 7)]


def test_a_1_5_imine_takes_a_hydrogen_across_the_ring():
    """The N-H of 4-iminopyridine is three ring bonds away from the imine carbon."""
    m = smiles('N=C1C=CNC=C1')
    canonicalize(m)
    assert str(m) == 'c1cc(N)ccn1'
    assert [r.atoms for r in m.log if r.rule == 'isomers:exocyclic-imine'] == [(1, 2, 5)]


def test_an_imine_with_no_ring_hydrogen_stays_an_imine():
    """1-methylpyridin-4(1H)-imine has no N-H to hand over."""
    m = smiles('CN1C=CC(=N)C=C1')
    before = m.canonical_bytes
    canonicalize(m)
    assert m.canonical_bytes == before
    assert not [r for r in m.log if r.rule == 'isomers:exocyclic-imine']


@mark.parametrize('texts', [
    ('C1=NC=CCN1', 'C1NC=CCN=1'),                         # dihydropyrimidine
    ('N1C=NCc2ccccc21', 'N1=CNCc2ccccc21'),               # dihydroquinazoline
    ('N=C1NC(=O)CC(=O)N1', 'NC1=NC(=O)CC(=O)N1'),         # 2-iminobarbituric acid
])
def test_a_partially_saturated_amidine_has_a_fixed_point(texts):
    _one_form(texts)
    for text in texts:
        m = smiles(text)
        canonicalize(m)
        assert not any(r.rule in ('isomers:exocyclic-imine', 'groups:57') for r in m.log)


@mark.parametrize('texts', [
    # Two imines competing for one hydrogen, with the adjacent or the remote imine numbered first.
    ('N=C1NC=CC(=N)C1=O', 'N=C1C=CNC(=N)C1=O', 'O=C1C(=NC=CC1=N)N', 'O=C1C(N)=CC=NC1=N'),
    # 2,4-diaminopyrimidine has enough hydrogen for both amino groups.
    ('N=C1NC(=N)NC=C1', 'NC1=NC(=N)NC=C1', 'N=C1NC(N)=NC=C1', 'Nc1nc(N)ncc1'),
])
def test_multiple_imines_share_the_hydrogens_of_one_ring(texts):
    _one_form(texts)


@mark.parametrize('amine, imine', [
    ('Nc1ncncn1', 'N=C1N=CN=CN1'),                      # 2-amino-1,3,5-triazine
    ('Nc1nncs1', 'N=C1NN=CS1'),                         # 2-amino-1,3,4-thiadiazole
    ('Nc1ncn[nH]1', 'N=C1N=CNN1'),                      # amitrole
    ('Nc1nc(N)nc(N)n1', 'N=C1NC(=N)NC(=N)N1'),         # melamine
])
def test_an_amino_heterocycle_needs_no_carbon_carbon_double_bond(amine, imine):
    assert _one_form((amine, imine)).aromatic_rings_count == 1


@mark.parametrize('texts', [
    ('C=C1Nc2ccccc2C=C1', 'Cc1ccc2ccccc2n1'),                       # quinaldine
    ('C=C1C=CNc2ccccc21', 'Cc1ccnc2ccccc12'),                      # lepidine
    ('C=C1c2ccccc2Nc2ccccc21', 'Cc1c2ccccc2nc2ccccc12'),           # 9-methylacridine
    ('C=C1C=C(O)Nc2[nH]c(=N)ccc21', 'C=C1C=C(O)Nc2nc(N)ccc21',   # NCI 21
     'CC1=C2C=CC(=N)N=C2N=C(O)C1', 'CC1=C2C=CC(=N)N=C2NC(=O)C1',
     'C=c1cc(O)nc2c1=CC=C(N)N2', 'Cc1cc(=O)[nH]c2nc(N)ccc12'),
])
def test_an_alkylidene_shift_can_require_one_or_two_fused_double_bonds(texts):
    _one_form(texts)
    alkylidene, alkyl = smiles(texts[0]), smiles(texts[-1])
    for m in (alkylidene, alkyl):
        canonicalize(m, fix_tautomers=False)
    assert alkylidene.canonical_bytes != alkyl.canonical_bytes


# RDKit's public NCI first_5K.smi, with alternative N-H placements on the same skeleton.
@mark.parametrize('nci, texts', [
    (657, ('CC(=O)N=C1C=CC(=CNO)C=C1', 'CC(=O)Nc1ccc(C=NO)cc1')),
    (721, ('NC(=S)NN=C1C(=O)Nc2ccccc21', 'NC(=S)NNC1=c2ccccc2=NC1=O')),
    (731, ('NC(=S)N=NC=C1C=CNC=C1', 'NC(=S)NN=Cc1ccncc1')),
    (2032, ('N=C1C=CC(=NNc2ccccc2)C=C1', 'Nc1ccc(N=Nc2ccccc2)cc1')),
    (3337, ('N=C1C=CC(=NNc2ccccc2)C(N)=[N+]1CC(=O)NN', 'NNC(=O)C[n+]1c(N)ccc(N=Nc2ccccc2)c1N')),
    (3762, ('CC(=O)N=C1C=CC(=CNN=c2[nH]c3ccccc3s2)C=C1', 'CC(=O)N=C1C=CC(=CNNc2nc3ccccc3s2)C=C1',
            'CC(=O)Nc1ccc(C=NN=c2[nH]c3ccccc3s2)cc1', 'CC(=O)Nc1ccc(C=NNc2nc3ccccc3s2)cc1')),
    (4753, ('Nc1ccc(S(=O)(=O)N=c2cccc[nH]2)cc1', 'Nc1ccc(S(=O)(=O)Nc2ccccn2)cc1')),
    (5006, ('CC(=O)O.CC1=CC(=C(c2ccc(N)cc2)c2ccc(N)cc2)C=CC1=N', 'CC(=O)O.Cc1cc(C(=C2C=CC(=N)C=C2)c2ccc(N)cc2)ccc1N')),
])
def test_quinonoid_and_heteroaryl_imines_agree_across_the_whole_conjugated_system(nci, texts):
    assert _one_form(texts).aromatic_rings_count, nci


@mark.parametrize('group', ['C(C)=O', 'C(C)=S', 'S(=O)(=O)C'])
def test_equally_aromatic_imine_placements_preserve_the_amide_n_h(group):
    # Synthetic variants of the triarylmethane skeleton of NCI 5006.
    amide = f'N=C1C=CC(=C(c2ccc(N{group})cc2)c2ccccc2)C=C1'
    imine = f'Nc1ccc(C(=C2C=CC(=N{group})C=C2)c2ccccc2)cc1'
    assert _one_form((amide, imine)) == smiles(amide)


@mark.parametrize('name, enol', [
    ('ascorbic acid', 'OC[C@H](O)[C@H]1OC(=O)C(O)=C1O'),          # CID 54670067
    ('reductic acid', 'OC1=C(O)C(=O)CC1'),                         # CID 65726
    ('tetronic acid enol', 'OC1=CC(=O)OC1'),                       # CID 521261
    ('dimedone enol', 'CC1(C)CC(O)=CC(=O)C1'),                     # CID 31358
    ('4-hydroxycoumarin', 'Oc1cc(=O)oc2ccccc12'),                  # CID 54682930
])
def test_a_stabilized_enol_keeps_its_hydroxyls_from_every_atom_order(name, enol):
    """An enol conjugated to C=O, or an enediol, is the form kept: no stage of `canonicalize()` ketonises it."""
    def hydroxyls(m):
        return sum(m.implicit_h_of(n) for n in m.atom_numbers if m.element_of(n) == 8)

    drawn = hydroxyls(smiles(enol))
    out = set()
    for m in drawings(enol, 8):
        canonicalize(m)
        assert hydroxyls(m) == drawn, name
        out.add(str(m))
    assert len(out) == 1, out


@mark.parametrize('name, texts, expected', [
    ('2-pyridone', ['Oc1ccccn1', 'O=C1C=CC=CN1'], 'C=1C(=O)NC=CC=1'),                        # CID 8871
    ('uracil', ['Oc1ccnc(O)n1', 'O=c1cc[nH]c(=O)[nH]1', 'OC1=NC(=O)C=CN1'], 'C=1NC(NC(=O)C=1)=O'),  # CID 1174
    ('acetamide', ['CC(O)=N', 'CC(N)=O'], 'C(C)(N)=O'),                                     # CID 178
])
def test_a_lactim_or_imidic_acid_takes_the_amide_form(name, texts, expected):
    out = set()
    for text in texts:
        for m in drawings(text, 8):
            canonicalize(m)
            assert not any(m.element_of(n) == 8 and m.implicit_h_of(n) for n in m.atom_numbers), name
            out.add(str(m))
    assert out == {expected}, out


@mark.parametrize('text', ['ON=C1C=CC=CN1', 'ON=C1NC=CC(=O)N1'])
def test_an_amidoxime_keeps_its_oxime(text):
    m = smiles(text)
    canonicalize(m)
    assert m.order_of(2, 3) == 2 and m.implicit_h_of(1) == 1
    assert not [r for r in m.log if r.rule == 'isomers:exocyclic-imine']


@mark.parametrize('text', ['Oc1cc(S)nc(O)n1',                                 # 6-mercaptouracil, CAS 6303-58-8
                           'CN(C)[C+](N(C)C)n1n[n+]([O-])c2ccccc12',           # HBTU cation, CAS 94790-37-1
                           'ON(=O)O[H]'])                                      # nitric acid, a hydrogen atom drawn
def test_competing_repairs_at_one_site_pick_the_same_winner_from_every_atom_order(text):
    forms = set()
    for molecule in drawings(text, 20):
        molecule.canonicalize()
        forms.add(str(molecule))
    assert len(forms) == 1, sorted(forms)


@mark.parametrize('forms', [
    ('CC1=NN(C)C(=O)C1=CNC', 'CC1=C(C=NC)C(=O)N(C)N1'),
    ('CC1=NN(C)C(=O)C1=C(C)NC', 'CC1=C(C(C)=NC)C(=O)N(C)N1'),
    ('CC1=NN(C)C(=O)C1=C(C)N', 'CC1=C(C(C)=N)C(=O)N(C)N1'),
    ('CC1=NN(C)C(=O)C1=CNO', 'CC1=C(C=NO)C(=O)N(C)N1'),
    ('CC1=NN(C)C(=O)C1=NNC1=C(C)NN(C)C1=O', 'CC1=C(N=NC2=C(C)NN(C)C2=O)C(=O)N(C)N1'),
    ('ON=C1NC(=O)C(=C)S1', 'ONC1=NC(=O)C(=C)S1'),
    ('ON=C1NC=C(C)C(=O)N1', 'ONC1=NC=C(C)C(=O)N1'),
    ('[NH-]c1on[n+](C)n1', 'N=C1[N-][N+](C)=NO1'),
    ('n1(C)nc([N-]C)[n+](C)c1', 'CN=C1[N-][N+](C)=CN1C'),
    ('NNc1nncc2ccccc12', 'c1c2c(c([nH][nH]c2)N=N)ccc1'),
    ('NNc1nnc(NN)c2ccccc12', 'NN=C1c2c(C(NN1)=NN)cccc2', 'c1([nH][nH]c(NN)c2ccccc12)N=N'),
    ('NNC1=C(F)N=NC(=O)N1', 'O=C1NNC(F)=C(N1)N=N', 'FC1=NNC(=O)N=C1NN', 'FC1=NNC(=O)NC1=NN'),
    ('CNC=CC(=O)NC(=O)OC', 'CN=CCC(=O)NC(=O)OC'),
    ('ON=C1C=C(N)C(=O)c2ccccc12', 'O=Nc1cc(N)c(O)c2ccccc12'),
])
def test_conjugated_forms_converge_from_either_placement(forms):
    assert _one_form(forms) == smiles(forms[0])


@mark.parametrize('substituent', ['', 'C', 'c3ccccc3', 'c3cccnc3'])
def test_amino_benzimidazole_recovers_both_aromatic_rings(substituent):
    branch = f'(-{substituent})' if substituent else ''
    amino = f'C1{branch}N=C2C=CC(N)=CC2=N1'
    imino = f'C1{branch}N=C2C=CC(=N)C=C2N1'
    aromatic = f'Nc1ccc2[nH]c{branch}nc2c1'
    result = _one_form((amino, imino, aromatic))
    assert result.aromatic_bond_count == smiles(aromatic).aromatic_bond_count
    assert any(result.element_of(n) == 7 and result.implicit_h_of(n) == 2 for n in result.atom_numbers)


@mark.parametrize('ring', ['N=C2C=CC(N)=CC2=N1', 'N=C2C=CC(=N)C=C2N1'])
def test_benzimidazole_shift_requires_an_available_c2_hydrogen(ring):
    assert not smiles('CC1' + ring).standardize(fix_tautomers=False)
    for blocked in ('CC1(C)', 'CC1([2H])'):
        molecule = smiles(blocked + ring)
        before = molecule.canonical_bytes
        assert not molecule.standardize()
        assert molecule.canonical_bytes == before


@mark.parametrize('first, second', [
    ('CON=C1NC(=O)C(=C)S1', 'CONC1=NC(=O)C(=C)S1'),
    ('c1ccccc1CON=C1NC(=O)C(=C)S1', 'c1ccccc1CONC1=NC(=O)C(=C)S1'),
    ('NNC1=C(F)N=NC(=S)N1', 'S=C1NNC(F)=C(N1)N=N'),
    ('Nc1nc(Nc2nnn[nH]2)nc(NC2=NNNN2)n1', 'Nc1nc(Nc2nnn[nH]2)nc(N=C2NNNN2)n1'),
    ('Cc1nc(NC2=NNNN2)nc(NC2=NNNN2)n1', 'Cc1nc(NC2=NNNN2)nc(N=C2NNNN2)n1'),
])
def test_oxime_ether_and_nitrogen_heterocycles_reach_one_tautomer(first, second):
    assert _one_form((first, second)) == smiles(first)


@mark.parametrize('ion, acid', [('[I-]', 'I'), ('Cc1cc(C)c(S(=O)(=O)[O-])c(C)c1', 'Cc1cc(C)c(S(=O)(=O)O)c(C)c1')])
def test_aminopyridinium_and_its_protonated_imine_give_the_same_base(ion, acid):
    forms = ['Nc1cccc[n+]1C', 'C[N+]1=CC=CC=C1N', 'C[N+]1=C(N)C=CC=C1', 'CN1C(=[NH2+])C=CC=C1']
    expected = 'CN1C(=N)C=CC=C1.' + acid
    assert _one_form([s + '.' + ion for s in forms] + [expected]) == smiles(expected)


def test_an_aminopyridinium_carboxylate_and_its_neutral_form_converge():
    acid = 'N=C1C=C(C)C=CN1CCC(=O)O'
    assert _one_form(('Nc1cc(C)cc[n+]1CCC([O-])=O', acid)) == smiles(acid)
