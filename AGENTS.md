# AGENTS.md

Chython is a Python 3.10+ library for processing molecules and reactions, with a Cython core and Python packages
for chemistry, reactions, formats, polymers, depiction, and toolkit interoperability.

## Build and test

Use an active virtual environment and a pip version that supports `--group`.

```sh
python -m pip install 'Cython>=3.1' 'setuptools>=77' wheel
python setup.py build_ext --inplace
python -m pip install -e '.[ml,rdkit]' --group dev --no-build-isolation
python -m pytest chython/
```

Rebuild in place after changing `.pyx` or `.pxi` files. Run focused tests in the affected package's `test/`
directory. Cross-package checks live in `chython/test/`, with shared fixtures in the root `test/` directory.
Use the extras in `pyproject.toml` for features that need them. Keep NumPy, ONNX Runtime, and external toolkits
optional and load them at the point of use.

For InChI support, run `git submodule update --init INCHI` and install CMake before building. `build_inchi.py`
builds libinchi under `build/inchi/`, and `setup.py` stages it beside the extension for in-place builds and
wheels. Check availability with `chython.inchi_library_loaded()` before running InChI tests.

For release builds, install `build` and run `python -m build --wheel` and `python -m build --sdist` from the
checkout. `python scripts/check_release_artifacts.py dist/*` validates the archives against the committed
sources. Declare runtime resources by their exact package-relative paths in `[tool.setuptools.package-data]`.
`MANIFEST.in` declares source-distribution inputs.
[Test workflow](.github/workflows/test.yml) · [Release workflow](.github/workflows/python-package.yml)

## Package boundaries

| Package | Owns |
| --- | --- |
| `core` | Arena containers, SMILES/SMARTS/SMIRKS, matching, rings, stereo, fingerprints, InChI, and pach |
| `chemistry` | Standardization, valence, hydrogen and charge placement, salts, stereo audit, and descriptors |
| `reactions` | Template application and enumeration, group corpora, and atom mapping |
| `formats`, `polymers` | File I/O, coordinate records, and HELM/BILN with attachable monomer libraries |
| `depict`, `interop` | Layout and rendering, toolkit conversions, conformers, and IUPAC names |

`chython/__init__.py` is the public façade. Within the library, import from the owning package so layers can
run in isolation. `chemistry` and `reactions` each depend on `core` and keep their table loaders independent of
the passes or enumerators that consume them. Register Python implementations on the compiled containers through
the existing `_set_*` hooks. Use `git show 5e39eb5:<path>` to consult removed Chython 2 sources when porting.
`chython/test/test_v2_boundary.py` checks the legacy import boundary.

`chython.core._core` is the single compiled extension. `_core.pyx` includes the `.pxi` files in one translation
unit. Read the coding rules before changing core code. [Core coding rules](chython/core/RULES.md)

## Data and behavior

- Edit molecule graphs through `with mol.edit() as edit:`. Retained atoms keep their IDs across edits, and
  `map_number` carries reaction correspondence. Use `set_map_number()` to change correspondence. Preserve the
  reactant, agent, product order of `ReactionContainer.molecules()`.
- Readers preserve representable input and log chemical problems. Use `H_UNKNOWN` for an underivable implicit
  hydrogen count and reuse the shared derivation in `chython/core/_hydrogens.pxi`. Run chemical repair
  explicitly. XYZ, PDB, and mmCIF readers return records for explicit molecule construction and bond perception.
- Apply chemical rule edits atomically per site and use `recording(molecule, stage=...)` for diagnostics on the
  container. Check the current standardization pipeline when changing tautomer or isomer handling.
  [Standardization guide](docs/standardize.rst)
- Use the core SMARTS parser for rule queries. An implicit query bond matches only single bonds. Check each `z3`
  in a ported template against the current hybridization semantics. [SMARTS guide](docs/substructure.rst)
- `reconstruct_mapping()` uses templates. `attention_mapping()` uses ONNX Runtime via `chython[mapping]`.
  Keep model execution and rule-based repairs separately callable. [Reaction guide](docs/reactions.rst)

Author chemistry and reaction rules in the owning package's `tables/` directory. Reuse its `read_table()`
loader and lazy row caches, qualify rule IDs by table, and include the `tables/` prefix in package data.
For compiled element, isotope, or valence tables, edit the TSV sources in `chython/core/` and run the applicable
generator before rebuilding.

```sh
python chython/core/test/gen_element_tables.py
python chython/core/test/gen_valence_rules.py compile
```

## Documentation and contributions

- Use `.. testcode::` for runnable Python examples in `docs/`. The examples are exercised by
  `chython/test/test_doc_samples.py`. Check the relevant reference when changing public behavior.
  [Documentation index](docs/index.rst) · [Engine configuration](docs/config.rst)
- Write concise, factual comments, docstrings, and rule notes. Follow the 120-column and whitespace checks in
  `chython/test/test_code_hygiene.py`, including for Cython.
- Use publicly sourced fixtures and public registry URLs. Keep employer names, internal hosts, and private
  datasets out of committed files. Report toolkit comparisons by measured behavior and keep the harness with
  any coverage or performance claim. For `clean2d/package-lock.json`, use `registry.npmjs.org`.
- Use `git ls-files` to identify tracked code, tooling, and fixtures when scoping broad edits. Release tooling
  lives under `scripts/`, and SmilesDrawer bundle sources live under `clean2d/`. Local plans in
  `docs/superpowers/` are ignored.
- In existing copyright headers, include the current year on Ramil Nugmanov's line, retain the first year,
  and preserve other contributors' lines. Use commas for two years and a range for spans of three or more.
