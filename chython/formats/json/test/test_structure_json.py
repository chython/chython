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
from io import BytesIO
from json import loads

from pytest import importorskip, mark, raises

from chython import (MalformedStructureJson, ReactionContainer, cxon, ket, read_cxon, read_ket, smiles,
                     write_cxon, write_ket)
from chython.formats.test.oracles import _run_marvin, require


@mark.parametrize('codec', [cxon, ket])
def test_atom_fields_and_aromatic_bonds_round_trip(codec):
    molecule = smiles('[13CH3:7][n+]1ccccc1.[O-].[CH3].[2H]O[3H]')
    first = molecule.atom_numbers[0]
    with molecule.edit():
        molecule.set_aliases({first: 'label α'})
        molecule.set_xy(first, 1.5, -2.25)
    molecule.meta['accession'] = 'test compound'
    before = molecule.to_bytes()
    restored = codec(codec(molecule))
    assert restored == molecule
    assert restored.aromatic_bond_count == 6
    assert restored.aliases[first] == 'label α'.encode()
    assert restored.xy_of(first) == (1.5, -2.25)
    assert restored.map_number_of(first) == 7
    assert restored.meta == molecule.meta
    assert molecule.to_bytes() == before


@mark.parametrize('codec', [cxon, ket])
def test_first_conformer_and_numbered_marker(codec):
    molecule = smiles('*CC')
    first = molecule.atom_numbers[0]
    with molecule.edit():
        molecule.set_r_index(first, 12)
        molecule.set_hydrogens(first, 0)
        molecule.set_xyz(first, 1., 2., 3.)
    restored = codec(codec(molecule))
    assert restored == molecule
    assert restored.atom(first).r_index == 12
    assert restored.xyz_of(first) == (1., 2., 3.)
    assert restored.xy_of(first) == (1., 2.)


@mark.parametrize('codec', [cxon, ket])
def test_explicit_origin_is_preserved(codec):
    molecule = smiles('[Na+]')
    atom, = molecule.atom_numbers
    assert not codec(codec(molecule)).has_coordinates
    molecule.set_xy(atom, 0., 0.)
    assert codec(codec(molecule)).coordinates() == {atom: (0., 0.)}


@mark.parametrize('codec', [cxon, ket])
@mark.parametrize('seed', ['F[C@H](Cl)[C@H](Br)I |&1:1,3|', 'C/C=C/C', 'CC=CC'])
def test_drawn_stereo_round_trips(codec, seed):
    molecule = smiles(seed)
    molecule.clean2d()
    restored = codec(codec(molecule))
    assert restored == molecule
    assert restored.stereo_groups() == molecule.stereo_groups()
    assert restored.coordinates() == molecule.coordinates()


@mark.parametrize('codec', [cxon, ket])
def test_mapped_reaction_round_trip(codec):
    reaction = smiles('C[CH2:1]O.[NH3]>[Na+].[K+]>[13CH3:1][O-]')
    before = [m.to_bytes() for m in reaction.molecules()]
    restored = codec(codec(reaction))
    assert isinstance(restored, ReactionContainer)
    assert restored.reactants == reaction.reactants
    assert restored.agents == reaction.agents
    assert restored.products == reaction.products
    assert [[a.map_number for a in m.atoms()] for m in restored.molecules()] == [
        [a.map_number for a in m.atoms()] for m in reaction.molecules()]
    assert [m.to_bytes() for m in reaction.molecules()] == before


def test_cxon_document_and_explicit_roles(tmp_path):
    molecule = smiles('O')
    molecule.set_title('water')
    molecule.meta['quantity'] = 1
    path = tmp_path / 'water.cxon'
    wire = write_cxon(molecule, indent=2)
    path.write_text(wire, encoding='utf8')
    restored = read_cxon(path)
    assert restored.title == 'water'
    assert restored.meta == {'quantity': 1}
    assert read_cxon(BytesIO(wire.encode())) == molecule
    assert read_cxon(loads(wire)) == molecule
    reaction = smiles('N>O>[NH4+]')
    reaction.meta['direction'] = 'EQUILIBRIUM'
    assert cxon(cxon(reaction)).meta == reaction.meta
    assert cxon(cxon([molecule, reaction])) == [molecule, reaction]


def test_cxon_file_ids_and_coordinate_bond():
    doc = {'molecules': [{
        'atoms': [{'id': 'acceptor', 'symbol': 'B', 'implicitHydrogenCount': 3},
                  {'id': 'donor', 'symbol': 'N', 'implicitHydrogenCount': 3}],
        'bonds': [{'id': 'xy', 'startAtom': 'donor', 'endAtom': 'acceptor', 'type': 'COORDINATE'}],
    }]}
    molecule = read_cxon(doc)
    assert molecule == smiles('[NH3]->[BH3]')
    bond, = loads(write_cxon(molecule))['molecules'][0]['bonds']
    assert bond['type'] == 'COORDINATE'


def test_ket_merges_referenced_nodes_with_local_atom_indices():
    doc = {'root': {'nodes': [{'$ref': 'first'}, {'type': 'text'}, {'$ref': 'second'}]},
           'first': {'type': 'molecule', 'atoms': [{'label': 'D'}, {'label': 'O'}],
                     'bonds': [{'type': 1, 'atoms': [0, 1]}]},
           'second': {'type': 'molecule', 'atoms': [{'label': 'C'}, {'label': 'N', 'mapping': 8}],
                      'bonds': [{'type': 3, 'atoms': [0, 1]}]}}
    log = []
    molecule = read_ket(doc, log=log)
    assert molecule == smiles('[2H]O.C#N')
    assert molecule.map_number_of(molecule.atom_numbers[-1]) == 8
    assert [record.rule for record in log] == ['ket:document-annotation']
    assert [record.rule for record in molecule.log.by_stage('read')] == ['ket:document-annotation']


def test_ket_explicit_valence_sets_hydrogens_when_count_is_absent():
    carbon = {'label': 'C', 'explicitValence': 3}
    doc = {'root': {'nodes': [{'$ref': 'mol0'}]},
           'mol0': {'type': 'molecule', 'atoms': [carbon, {'label': 'O'}],
                    'bonds': [{'type': 1, 'atoms': [0, 1]}]}}
    molecule = read_ket(doc)
    assert molecule.implicit_h_of(molecule.atom_numbers[0]) == 2
    carbon['implicitHCount'] = 1
    molecule = read_ket(doc)
    assert molecule.implicit_h_of(molecule.atom_numbers[0]) == 1


def test_ket_reaction_roles_follow_a_diagonal_retrosynthetic_arrow():
    def node(label, x, y):
        return {'type': 'molecule', 'atoms': [{'label': label, 'location': [x, y, 0]}]}

    nodes = [{'$ref': key} for key in ('product', 'agent', 'reactant')]
    nodes.append({'type': 'arrow', 'data': {'mode': 'retrosynthetic', 'pos': [{'x': 0, 'y': 0}, {'x': 6, 'y': 6}]}})
    doc = {'root': {'nodes': nodes}, 'reactant': node('C', 7, 7),
           'agent': node('N', 1, 4), 'product': node('O', -2, -2)}
    result = read_ket(doc)
    assert result.reactants == (smiles('C'),)
    assert result.agents == (smiles('N'),)
    assert result.products == (smiles('O'),)


def test_ket_cip_labels_and_coordination():
    molecule = smiles('F[C@](Cl)(Br)I.[NH3]->[BH3].C/C=C/C')
    molecule.clean2d()
    center = next(a.n for a in molecule.atoms() if a.parity)
    alkene = next((b.n, b.m) for b in molecule.bonds() if b.order == 2)
    with molecule.edit():
        molecule.set_atom_cip(center, 'R')
        molecule.set_bond_cip(*alkene, 'E')
    wire = write_ket(molecule)
    assert any(b['type'] == 9 for b in loads(wire)['mol0']['bonds'])
    restored = read_ket(wire)
    assert restored == molecule
    assert restored.atom_cip_of(center) == 'R'
    assert restored.bond_cip_of(*alkene) == 'E'
    assert not read_ket(wire, ignore_stereo=True).atom_cips()


def test_ket_logs_when_it_cannot_draw_a_stereo_label():
    molecule = smiles('F[C@H](Cl)[C@H](Br)I |&1:1,3|')
    log = []
    wire = write_ket(molecule, log=log)
    assert all('stereoLabel' not in a for a in loads(wire)['mol0']['atoms'])
    assert 'ket:stereo-group-unwritten' in {record.rule for record in log}


@mark.parametrize('reader', [read_cxon, read_ket])
@mark.parametrize('source', ['[', '[]', '{}'])
def test_invalid_json_and_document_roots(reader, source):
    with raises(MalformedStructureJson):
        reader(source)


def test_ket_rejects_dangling_references_and_out_of_range_bond_indices():
    doc = {'root': {'nodes': [{'$ref': 'mol0'}]}}
    with raises(MalformedStructureJson, match='referenced node'):
        read_ket(doc)
    doc['mol0'] = {'type': 'molecule', 'atoms': [{'label': 'C'}, {'label': 'N'}],
                   'bonds': [{'type': 1, 'atoms': [-1, 1]}]}
    for as_document in (False, True):
        with raises(MalformedStructureJson, match='atom index outside'):
            read_ket(doc, as_document=as_document)


@mark.parametrize('seed', ['[13CH3:7][C@@H](Cl)/C=C/[O-].[Na+]', 'C[CH2:1]O>[Na+]>[13CH3:1][O-]'])
def test_cxon_marvin_interchange(seed, tmp_path):
    require('marvin')
    original = smiles(seed)
    encoded = _run_marvin('-2', 'cxon', '-s', seed)
    assert encoded.returncode == 0, encoded.stderr
    assert read_cxon(encoded.stdout) == original
    exported = tmp_path / 'chython.cxon'
    original.clean2d()
    exported.write_text(write_cxon(original), encoding='utf8')
    readback = _run_marvin('cxsmiles', str(exported))
    assert readback.returncode == 0, readback.stderr
    assert smiles(readback.stdout.strip()) == original


@mark.parametrize('seed', ['F[C@H](Cl)[C@H](Br)I |&1:1,3|', 'C[CH2:1]O>[Na+]>[13CH3:1][O-]'])
def test_ket_indigo_interchange(seed):
    indigo = importorskip('indigo').Indigo()
    original = smiles(seed)
    load = indigo.loadReaction if isinstance(original, ReactionContainer) else indigo.loadMolecule
    reference = load(seed)
    reference.layout()
    assert read_ket(reference.json()) == original
    original.clean2d()
    assert load(write_ket(original)).canonicalSmiles() == reference.canonicalSmiles()


@mark.parametrize('codec', [cxon, ket])
@mark.parametrize('mapping', [-1, 10000, 10 ** 50])
def test_bad_mapping_preserves_charge_and_isotope(codec, mapping):
    fields = {'charge': 1, 'isotope': 15, 'mapping': mapping}
    if codec is cxon:
        source = {'molecules': [{'atoms': [{'id': 'a', 'symbol': 'N', **fields}]}]}
    else:
        source = {'root': {'nodes': [{'type': 'molecule', 'atoms': [{'label': 'N', **fields}]}]}}
    log = []
    mol = codec(source, log=log)
    atom = mol.atom(mol.atom_numbers[0])
    assert (atom.charge, atom.isotope, atom.map_number) == (1, 15, 0)
    assert [r.rule for r in log] == ['ctab:atom-property-dropped']


def test_cxon_valence_above_hydrogen_capacity_is_reported():
    log = []
    mol = read_cxon({'molecules': [{'atoms': [{'id': 'a', 'symbol': 'C', 'valence': 42}]}]}, log=log)
    assert mol == smiles('C')
    assert [r.rule for r in log] == ['mdl-h:valence-out-of-range']
