<p align="center">
  <img src="docs/logo256.png" width="256" alt="chython logo"/>
</p>

<h1 align="center">Chython [ˈkʌɪθ(ə)n]</h1>

<p align="center">
  <a href="https://pypi.org/project/chython/"><img src="https://img.shields.io/pypi/v/chython.svg" alt="PyPI version"/></a>
  <a href="https://pypi.org/project/chython/"><img src="https://img.shields.io/pypi/pyversions/chython.svg" alt="Python versions"/></a>
  <a href="https://github.com/chython/chython/blob/master/LICENSE"><img src="https://img.shields.io/pypi/l/chython.svg" alt="License: LGPLv3"/></a>
  <a href="https://chython.readthedocs.io"><img src="https://img.shields.io/readthedocs/chython.svg" alt="Documentation"/></a>
  <a href="https://app.codecov.io/gh/chython/chython"><img src="https://img.shields.io/codecov/c/github/chython/chython/master?label=python%20coverage" alt="Coverage of the Python layers"/></a>
</p>

Library for processing molecules and reactions in a Python way.

## Features

**File formats**

- Read and write MDL RDF/RXN and SDF/MOL (V2000 and V3000, including atom parity and enhanced stereo), Marvin MRV, CML, ChemDraw CDX and CDXML, SMILES, and InChI with InChIKey (InChI Trust library)
- Read and write ChemAxon CXON and Ketcher KET JSON, including Ketcher query and R-group drawings
- Read and write HELM and BILN biopolymer notations, canonical on write, against the Pistoia HELMCoreLibrary or a monomer library you attach
- Read SMARTS and SMIRKS, Tripos MOL2, PDBx/mmCIF, legacy PDB, and XYZ
- Read IUPAC names with OPSIN and generate them with Openclatura, NISPO, or Orthonym
- Compact binary (de)serialization — `pach` for a wire record, `mol.to_bytes()` for the arena buffer — and full pickle support
- Coordinate readers return records. `build_molecule()` assembles a molecule, `perceive_bonds()` infers connectivity from geometry, and `saturate()` infers ligand bond orders where needed

**Input is unreliable by default**

A reader stores and logs what a file says — an illegal valence, a nonsense charge, an underivable
hydrogen count — and never rejects a record for being chemically wrong. Repair is a pipeline you run
afterwards: `kekule()`, `standardize()`, `fix_resonance()`, `thiele()`.

**Toolkit interoperability**

Conversions build the target structure directly from the graph, so atom order matches
`atoms()` and stereo is carried over without needing a 2D layout. Each toolkit has one callable in
`chython.interop` that dispatches on its argument, and the export direction is also a container method.

| Toolkit | API | Requires |
|---------|-----|----------|
| RDKit | `mol.to_rdkit()`, `rxn.to_rdkit()`, `chython.interop.rdkit()` both ways | extra `rdkit` |
| Open Babel | `mol.to_openbabel()` | extra `extra-clean2d` |
| Indigo | `mol.to_indigo()` | extra `extra-clean2d` |
| CDK | `mol.to_cdk()` | extra `extra-clean2d` + `cdk.jar` (`CDK_PATH`) |
| CDPKit | `mol.to_cdpkit()`, and 3D conformers (`conformer_engine = 'cdpkit'`) | extra `extra-clean3d` |

RDKit is the only one of the five with a reaction form.

CDK carries allene stereo through its extended tetrahedral representation. Indigo derives cis/trans
from 2D coordinates. See the [stereochemistry guide](https://chython.readthedocs.io/en/latest/stereo.html) for the conversion limits of each toolkit.

**IUPAC names, both directions**

```python
from chython import iupac

mol = iupac('ethanol')   # name -> structure, via OPSIN
mol.iupac                # 'ethanol' -- structure -> name, via openclatura
```

Parsing needs Java, JPype, and an OPSIN JAR configured through `OPSIN_PATH`. The default writer,
Openclatura, is available through `chython[rdkit,iupac]` on Python 3.11 and later. Select a writer
per call with `iupac(mol, engine='nispo')` or set `chython.iupac_engine` for the process. Writers
return `None` when the selected engine cannot name a structure. [IUPAC engine setup](https://chython.readthedocs.io/en/latest/io.html#iupac-names)

**Molecules**

- Atoms and bonds in one contiguous buffer, addressed by an id that survives editing; edits go through
  an explicit session (`with mol.edit() as e:`) and derived data is recomputed on seal
- Standardize, canonicalize, kekulize/aromatize, repair resonance forms, neutralize, put a mobile
  hydrogen and charge where the canonical order says, check valences
- Split and decompose salts, expand contracted groups, derive implicit hydrogen counts
- Many 3D models per molecule in one conformer store
- Tetrahedral, cis-trans, allene, atropisomer and helical stereo, with CIP labels
- Descriptors: TPSA, Crippen logP and MR, hydrogen-bond donors and acceptors, rotatable bonds, ring
  counts, Bertz CT, Randić and Zagreb indices
- The 166 MACCS structural keys, one-based, and QED with its three published weight sets — both state
  what they transcribe and neither claims parity with another implementation's bits or score
- Morgan and linear fingerprints as fragment hashes, folded bits, or counts, with optional 2D
  pharmacophore typing. Use `a % b` for Morgan bit Tanimoto or `a.similarity(b, counted=True)` for
  counted Tanimoto — extra `ml`
- Graph matrices and distance-derived descriptors — extra `ml`
- A molecule or a mapped reaction as `int32` arrays for a model: `mol.state_view()`,
  `rxn.transition_view()` — extra `ml`

**Search**

- Subgraph isomorphism
- Many-to-many similarity with reusable fingerprints via `FingerprintBatch` — extra `ml`
- SMARTS parser with chython-specific query semantics, including component grouping for intramolecular
  patterns

**Reactions**

- Template application from SMIRKS: `mol.react(template)`, or `mol @ other` for a two-component join
- Reaction enumeration over the shipped reaction corpus
- Functional and protective group detection and deprotection, with the whole corpus in the docs
- Sticky fragment / linker enumeration for combinatorial reassembly
- Atom-to-atom mapping reconstruction against a template corpus: `rxn.reconstruct_mapping()`
- Reaction-level standardization: each molecule pass once per molecule, plus the passes a loop cannot do

**Depiction**

- 2D coordinate generation with Chython’s native engine by default. SmilesDrawer, RDKit, CDK, Open Babel, and Indigo are selectable through `clean2d_engine`.
- SVG and SVGZ output with Jupyter support, and scalar data overlaid on the same scene
- 3D: a stored conformer as an X3DOM document (`mol.depict3d()`) or a notebook widget (`mol.view3d()`)
- 3D conformer generation with RDKit or CDPKit (`conformer_engine`)

Full documentation can be found [here](https://chython.readthedocs.io).

## Install

Only Python 3.10+.

```bash
pip install chython
```

The native 2D layout backend uses SmilesDrawer for components above 300 heavy atoms.
QuickJS is included in the base install to support that fallback.

Release wheels include the InChI library. To build with InChI support from source, use a
checkout with the `INCHI` submodule initialized and CMake installed. Check availability
with `chython.inchi_library_loaded()`.

A plain install has **no numpy**, and that is deliberate — the base install is about 7.5 MB of runtime
files, small enough for a serverless bundle. Format readers and writers, `standardize()`,
`kekule()`, `thiele()`, `canonicalize()`, stereo, substructure matching, template application and
depiction all work without it. Install `chython[ml]` for fingerprints, molecule similarity,
`atom_invariants`, `adjacency_matrix`, `distance_matrix`, the distance-derived graph descriptors,
`pharmacophore_invariants`, `maccs_keys()`/`maccs_bit_set()` and the ML views. Each of those raises
an `ImportError` naming the extra when you call it without NumPy.

Optional extras, combinable (`chython[rdkit,iupac]`):

| Extra | Enables |
|-------|---------|
| `ml` | numpy, and with it fingerprints, atom invariants, the graph matrices, the descriptors built on them and the ML views |
| `rdkit` | RDKit conversion both ways, RDKit 2D layout and 3D conformers |
| `iupac` | Openclatura name generation, also available as `iupac-openclatura` (Python >= 3.11) |
| `iupac-nispo` | NISPO name generation |
| `iupac-orthonym` | Orthonym name generation with OPSIN validation (requires Java) |
| `extra-clean2d` | CDK, Open Babel and Indigo backends (CDK also needs `cdk.jar`) |
| `extra-clean3d` | CDPKit conformer engine |

## CGRtools

Chython is a fork of [CGRtools](https://github.com/stsouko/CGRtools).

## Copyright

- 2014-2026 Ramil Nugmanov <nougmanoff@protonmail.com> main developer

## Contributors

CGRtools contributors are included too.

- Adelia Fatykhova <adelik21979@gmail.com>
- Aigul Khakimova
- Aleksandr Sizov <murkyrussian@gmail.com>
- Alexandre Varnek <varnek@unistra.fr>
- Dinar Batyrshin <batyrshin-dinar@mail.ru>
- Dmitrij Zanadvornykh <zandmitrij@gmail.com>
- Philippe Gantzer
- Ravil Mukhametgaleev <sonic-mc@mail.ru>
- Tagir Akhmetshin <tagirshin@gmail.com>
- Timur Gimadiev <timur.gimadiev@gmail.com>
- Timur Madzhidov <tmadzhidov@gmail.com>
- Zarina Ibragimova
