# -*- coding: utf-8 -*-
#
#  Copyright 2027 Ramil Nugmanov <nougmanoff@protonmail.com>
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
from collections import Counter

from pytest import mark, raises

from .. import METABOLISM_SPECIES, enumerate_metabolites, metabolism_catalogue, metabolism_evidence
from .._tables import metabolism_rules
from ...core import INFO, read_smiles as smiles
from ...core._core import valence_report


def _assert_lossless_localization(molecule):
    localized = molecule.copy()
    result = localized.kekule(canonical=True)
    assert not result.unresolved and all(record.severity == INFO for record in result.log)
    assert localized.brutto_formula == molecule.brutto_formula
    assert not localized.unknown_h_count and not valence_report(localized)


@mark.parametrize('rule', metabolism_rules(), ids=lambda rule: rule.id)
def test_metabolism_rule_produces_its_probe(rule):
    substrate, product = map(smiles, rule.probe.split('>>'))
    substrate.canonicalize()
    product.thiele()
    before = substrate.to_bytes()
    graph = enumerate_metabolites(substrate, species='human', category=rule.category, family=rule.family)
    wanted = [step for step in graph.steps if step.rule_id == rule.id
              and any(graph.molecules[i] == product for i in step.products)]
    assert wanted
    assert not graph.truncated and substrate.to_bytes() == before
    for step in wanted:
        assert step.source == 0 and step.phase == rule.phase
        assert len(step.reaction.reactants) == 1 and not step.reaction.agents
        assert all(n in substrate.atom_numbers for n in step.site_atoms)
        for molecule in step.reaction.products:
            _assert_lossless_localization(molecule)
            if rule.donor is not None:
                reactant, = step.reaction.reactants
                maps = {reactant.map_number_of(n) for n in reactant.atom_numbers}
                product_maps = {molecule.map_number_of(n) for n in molecule.atom_numbers}
                assert 0 in product_maps and product_maps - {0} <= maps


def test_metabolism_scope():
    rows = {row.id: row for row in metabolism_catalogue()}
    assert {r.category for r in rows.values() if r.phase == 1} == {'oxidation', 'reduction', 'hydrolysis'}
    assert {r.category for r in rows.values() if r.phase == 2} == {'conjugation', 'conjugate-processing'}
    molecule = smiles('CSC')
    for species in METABOLISM_SPECIES:
        graph = molecule.enumerate_metabolites(species=species, category='oxidation', family='s-oxidation')
        assert graph.species == species
        assert graph.products == (smiles('CS(C)=O'),)
        step, = graph.steps
        info = rows[step.rule_id]
        assert (info.phase, info.category, info.family, info.reference) == (1, 'oxidation', step.family, step.reference)
    with raises(ValueError, match='species profile'):
        molecule.enumerate_metabolites(species='hamster')
    with raises(ValueError, match='reaction category'):
        molecule.enumerate_metabolites(category='unknown')
    with raises(ValueError, match='reaction family'):
        molecule.enumerate_metabolites(family='unknown')
    assert not molecule.enumerate_metabolites(phases=(2,), family='s-oxidation').steps
    assert not molecule.enumerate_metabolites(category='reduction', family='s-oxidation').steps


def test_species_evidence_filters():
    records = metabolism_evidence()
    assert {record.group for record in records} == {'mammals', 'birds', 'reptiles', 'amphibians', 'fish'}
    rule_id = 'metabolism:o-dealkylation'
    taxon_id = 9031
    by_rule = metabolism_evidence(rule_id=rule_id)
    by_taxon = metabolism_evidence(taxon_id=taxon_id)
    assert by_rule == tuple(record for record in records if record.rule_id == rule_id)
    assert by_taxon == tuple(record for record in records if record.taxon_id == taxon_id)
    combined = metabolism_evidence(rule_id=rule_id, taxon_id=taxon_id)
    assert combined == tuple(record for record in by_rule if record in by_taxon)
    assert combined and {record.scientific_name for record in combined} == {'Gallus gallus'}
    assert metabolism_evidence(taxon_id=0) == ()


@mark.parametrize('record', metabolism_evidence(), ids=lambda r: f'{r.rule_id}-{r.taxon_id}')
def test_species_evidence_product_is_generated_by_its_rule(record):
    rule = next(rule for rule in metabolism_catalogue() if rule.id == record.rule_id)
    substrate = smiles(record.substrate_smiles)
    substrate.canonicalize()
    product = smiles(record.product_smiles)
    product.canonicalize()
    graph = substrate.enumerate_metabolites(category=rule.category, family=rule.family)
    candidates = [graph.molecules[i].copy() for step in graph.steps if step.rule_id == record.rule_id
                  for i in step.products]
    for candidate in candidates:
        _assert_lossless_localization(candidate)
        candidate.canonicalize()
    assert product in candidates


def test_shared_product_keeps_the_bonds_cut_at_each_site_and_the_coproduct():
    molecule = smiles('CN(C)C')
    graph = molecule.enumerate_metabolites(family='n-dealkylation')
    assert graph.products == (smiles('CNC'),)
    assert len(graph.steps) == 3 and len({step.site_atoms for step in graph.steps}) == 3
    for step in graph.steps:
        assert step.products == (1,)
        assert smiles('C=O') in step.reaction.products


def test_depth_and_candidate_limits():
    molecule = smiles('CSC')
    graph = molecule.enumerate_metabolites(family='s-oxidation', max_depth=2)
    assert graph.products == (smiles('CS(C)=O'), smiles('CS(C)(=O)=O'))
    assert [(step.source, step.products) for step in graph.steps] == [(0, (1,)), (1, (2,))]
    for limit in ('max_products', 'max_candidates'):
        graph = molecule.enumerate_metabolites(family='s-oxidation', max_depth=2, **{limit: 1})
        assert graph.truncated and graph.products == (smiles('CS(C)=O'),)
        assert len(graph.steps) == 1


def test_single_rule_with_two_products_fits_the_budget_atomically():
    molecule = smiles('CC(=O)OCC')
    graph = molecule.enumerate_metabolites(family='hydrolysis', max_products=1)
    assert graph.truncated and not graph.products and not graph.steps
    graph = molecule.enumerate_metabolites(family='hydrolysis', max_products=2)
    assert not graph.truncated and set(graph.products) == {smiles('CC(=O)O'), smiles('CCO')}


@mark.parametrize('substrate, rule, products, coproducts', [
    ('O=C1OCCCC1', 'ester-hydrolysis', ('O=C(O)CCCCO',), ()),
    ('O=C1NCCC1', 'amide-hydrolysis', ('O=C(O)CCCN',), ()),
    ('CCOC(N)=O', 'carbamate-hydrolysis', ('CCO', 'N'), ('O=C=O',)),
    ('COC(=O)OC', 'carbonate-hydrolysis', ('CO', 'CO'), ('O=C=O',)),
    ('[O-]S(=O)(=O)Oc1ccccc1', 'sulfate-ester-hydrolysis', ('Oc1ccccc1',), ('[O-]S(=O)(=O)O',)),
])
def test_hydrolysis_preserves_principal_products_and_coproducts(substrate, rule, products, coproducts):
    graph = smiles(substrate).enumerate_metabolites(category='hydrolysis')
    assert {step.rule_id for step in graph.steps} == {f'metabolism:{rule}'}
    assert set(graph.products) == set(map(smiles, products))
    expected = Counter(map(smiles, (*products, *coproducts)))
    for step in graph.steps:
        assert Counter(step.reaction.products) == expected


def test_epoxide_hydrolysis_tracks_inversion_at_the_attacked_atom():
    graph = smiles('C[C@H]1CO1').enumerate_metabolites(category='hydrolysis')
    assert {step.site_atoms[0]: graph.molecules[step.products[0]] for step in graph.steps} == {
        2: smiles('C[C@H](CO)O'),
        3: smiles('C[C@@H](CO)O'),
    }


def test_glucuronide_hydrolysis_selects_the_beta_d_sugar():
    rule = next(rule for rule in metabolism_rules() if rule.id == 'metabolism:o-glucuronidation')
    aglycone, glucuronide = rule.probe.split('>>')
    graph = smiles(glucuronide).enumerate_metabolites(category='hydrolysis')
    step, = graph.steps
    assert graph.products == (smiles(aglycone),)
    assert set(step.reaction.products) == {smiles(aglycone), rule.donor}
    for old, new in (('[C@H]2', '[C@@H]2'), ('[C@@H](', '[C@H]('), ('C(=O)O', 'CO')):
        decoy = smiles(glucuronide.replace(old, new, 1))
        assert not decoy.enumerate_metabolites(category='hydrolysis').steps


@mark.parametrize('family, names, coproducts', [
    ('nitro-reduction', ('nitro-to-nitroso', 'nitroso-to-hydroxylamine', 'hydroxylamine-to-amine'), {}),
    ('glutathione-conjugation', ('glutathione-michael', 'glutathione-gamma-glutamyl-cleavage',
                                'cysteinylglycine-cleavage', 'mercapturate-formation'),
     {1: 'N[C@@H](CCC(=O)O)C(=O)O', 2: 'NCC(=O)O'}),
])
def test_metabolism_path_connects_intermediates(family, names, coproducts):
    probes = {rule.id: rule.probe for rule in metabolism_rules()}
    ids = [f'metabolism:{name}' for name in names]
    chain = [probes[rule_id].split('>>') for rule_id in ids]
    graph = smiles(chain[0][0]).enumerate_metabolites(family=family, max_depth=len(ids))
    assert not graph.truncated
    assert [step.rule_id for step in graph.steps] == ids
    assert [(step.source, step.products) for step in graph.steps] == [(i, (i + 1,)) for i in range(len(ids))]
    assert graph.products == tuple(smiles(product) for _, product in chain)
    for i, coproduct in coproducts.items():
        assert smiles(coproduct) in graph.steps[i].reaction.products


def test_mapping_keeps_the_substrate_isotope_on_an_edited_atom():
    molecule = smiles('[13CH3]C')
    graph = molecule.enumerate_metabolites(family='aliphatic-hydroxylation')
    assert set(graph.products) == {smiles('[13CH3]CO'), smiles('[13CH2](O)C')}


def test_drawn_hydrogen_and_implicit_hydrogen_give_the_same_metabolites():
    explicit = smiles('[H]c1ccccc1')
    implicit = smiles('c1ccccc1')
    assert explicit.enumerate_metabolites(family='aromatic-hydroxylation').products == (
        implicit.enumerate_metabolites(family='aromatic-hydroxylation').products
    )


@mark.parametrize('substrate, family', [('CC(=O)N(C)C', 'n-oxidation'), ('CC(=O)OC', 'o-dealkylation'),
                                        ('CC(=O)O', 'carbonyl-reduction')])
def test_templates_exclude_other_functional_classes(substrate, family):
    assert not enumerate_metabolites(smiles(substrate), family=family).products


@mark.parametrize('text, family', [
    ('O=c1cccc[nH]1', 'carbonyl-reduction'),
    ('O=c1[nH]cc[nH]1', 'carbonyl-reduction'), ('O=c1cc[nH]c(=O)[nH]1', 'carbonyl-reduction'),
    ('CC(=O)Cl', 'carbonyl-reduction'), ('C=C=O', 'carbonyl-reduction'),
    ('CC(=O)SC', 's-oxidation'), ('CC(=O)SC', 's-dealkylation'), ('COOC', 'o-dealkylation'),
    ('CN(C)N=O', 'n-oxidation'), ('CN(C)N=O', 'n-dealkylation'),
    ('NC(=O)O', 'glucuronidation'), ('COC(=O)O', 'glucuronidation'),
])
def test_metabolism_functional_class_decoys(text, family):
    molecule = smiles(text)
    assert not molecule.enumerate_metabolites(family=family).steps
    molecule.canonicalize()
    assert not molecule.enumerate_metabolites(family=family).steps


@mark.parametrize('text', ['Oc1cccc[nH]1', 'Oc1[nH]cc[nH]1', 'Oc1cc[nH]c(=O)[nH]1'])
def test_aromatic_products_requiring_hydrogen_repair_are_rejected(text):
    from .._metabolism import _prepare

    product = smiles(text)
    trial = product.copy()
    result = trial.kekule(canonical=True)
    assert not result.unresolved and trial.brutto_formula != product.brutto_formula
    assert not _prepare(product, {})


def test_anhydride_is_not_an_ester():
    molecule = smiles('CC(=O)OC(C)=O')
    molecule.canonicalize()
    graph = molecule.enumerate_metabolites(category='hydrolysis')
    assert {step.rule_id for step in graph.steps} == {'metabolism:anhydride-hydrolysis'}
    assert {step.site_atoms for step in graph.steps} == {(2, 4), (5, 4)}
    assert all(step.products == (1, 1) for step in graph.steps)


@mark.parametrize('text, count', [('C=C', 1), ('CC=CC', 1), ('CCC=CC', 1), ('C=CC=C', 2)])
def test_epoxidation_counts_bonds_once(text, count):
    molecule = smiles(text)
    molecule.canonicalize()
    graph = molecule.enumerate_metabolites(family='epoxidation')
    assert len(graph.steps) == len({frozenset(step.site_atoms) for step in graph.steps}) == count


@mark.parametrize('text, expected', [('[CH3:44][CH2:11][OH:22]', [44, 11, 22]), ('[CH3:3]C[OH:1]', [3, 2, 1])])
def test_metabolic_steps_preserve_supplied_maps_and_fill_gaps(text, expected):
    molecule = smiles(text)
    molecule.canonicalize()
    before = molecule.to_bytes()
    graph = molecule.enumerate_metabolites(max_depth=2)
    assert any(step.source for step in graph.steps)
    for step in graph.steps:
        reactant, = step.reaction.reactants
        source = graph.molecules[step.source]
        for n in reactant.atom_numbers:
            if source.map_number_of(n) and reactant.map_number_of(n):
                assert reactant.map_number_of(n) == source.map_number_of(n)
        if not step.source:
            assert [reactant.map_number_of(n) for n in reactant.atom_numbers] == expected
            for product in step.reaction.products:
                kept = [n for n in product.atom_numbers if n in molecule.atom_numbers]
                assert [product.map_number_of(n) for n in kept] == expected
                assert all(not product.map_number_of(n) for n in product.atom_numbers if n not in molecule.atom_numbers)
    assert molecule.to_bytes() == before


@mark.parametrize('rings, truncated', [(4, False), (5, True)])
def test_metabolite_graph_reports_isomer_form_limit(rings, truncated):
    # Distinct ends remove reflection symmetry. Each ring has two N-H placements.
    molecule = smiles('CC' + 'C(c1c[nH]cn1)' * rings + 'C')
    molecule.canonicalize()
    forms, limited = molecule.isomer_forms(report=True)
    assert len(forms) == 16 and limited is truncated
    assert molecule.enumerate_metabolites(family='s-oxidation').truncated is truncated


@mark.parametrize('text, expected', [('CC=O', 'CCO'), ('CC(=O)C', 'CC(O)C'), ('O=c1cc[nH]cc1', 'OC1C=CNC=C1')])
def test_carbonyl_reduction_adds_two_hydrogens(text, expected):
    molecule = smiles(text)
    molecule.canonicalize()
    product, = molecule.enumerate_metabolites(family='carbonyl-reduction').products
    assert product == smiles(expected)
    assert sum(product.implicit_h_of(n) - molecule.implicit_h_of(n) for n in molecule.atom_numbers) == 2


def test_deleted_map_number_is_not_reassigned_to_another_atom():
    molecule = smiles('[OH:1][C:3](=O)c1ccccc1')
    molecule.canonicalize()
    step, = molecule.enumerate_metabolites(family='amino-acid-conjugation').steps
    reactant, = step.reaction.reactants
    assert reactant.map_number_of(1) == 0
    for form in step.reaction.molecules():
        assert form.map_number_of(2) == 3
        assert all(form.map_number_of(n) != 1 for n in form.atom_numbers)


def test_ambiguous_substrate_maps_are_rejected():
    molecule = smiles('[CH3:2][CH3:2]')
    molecule.canonicalize()
    with raises(ValueError, match='unique nonzero'):
        molecule.enumerate_metabolites()


def test_metabolism_matches_the_supplied_tautomer():
    substrate = smiles('C=C(O)C')
    assert not substrate.enumerate_metabolites(family='carbonyl-reduction').steps
    substrate.canonicalize()
    assert substrate.enumerate_metabolites(family='carbonyl-reduction').products == (smiles('CC(O)C'),)
