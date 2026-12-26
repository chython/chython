Chython
=======

Library for processing molecules and reactions in Python.

Start with :doc:`concepts` for molecular graphs, normalization and search, or :doc:`stereo` for
configuration, CIP descriptors, and enhanced stereo groups.

.. code-block:: bash

   pip install chython          # no numpy; about 7.5 MB of runtime files
   pip install 'chython[ml]'    # adds numpy, and with it fingerprints and the array surface

NumPy is optional. Core parsing, editing, comparison and search work without it. Calling a feature
marked *needs* ``chython[ml]`` without that extra raises :class:`ImportError` naming the extra.
The integration pages list the dependencies for third-party tools.

**Key capabilities:**

- Read and write SMILES, InChI, MDL MOL/SDF/RXN/RDF in both V2000 and V3000,
  CML, Marvin MRV, and ChemDraw CDX/CDXML
- Read SMARTS, SMIRKS and Tripos MOL2
- Read PDBx/mmCIF, legacy PDB and XYZ. Each returns a record of atoms and coordinates rather than a
  molecule; PDB and mmCIF state connectivity and no orders, and :func:`chython.saturate` is the
  separate, explicitly invoked pass that perceives the orders for a ligand. XYZ states no bond either,
  and :func:`chython.perceive_bonds` is the explicitly invoked pass that reads the connectivity out of
  a stored geometry
- Read IUPAC names through OPSIN
- Substructure search with chython SMARTS, including component grouping for intramolecular patterns
- Canonical form, standardization, kekulization and aromatization, resonance repair
- Salts read as their components: one featurized row each, the role each plays, and the selection put
  back together — the key that links a compound to its hydrate and its hydrochloride
- Morgan and linear fingerprints, as hash sets, folded bit vectors or count vectors
  -- *needs* ``chython[ml]``, the hash-set and bit-set spellings included: every one of them builds
  the same numpy invariant vector first, whatever it finally returns
- Descriptors: TPSA, Crippen logP and MR, hydrogen-bond donors and acceptors, rotatable bonds,
  ring counts, Bertz CT, Randić and Zagreb indices
- The 166 MACCS structural keys, one-based and read off the published key descriptions
  (*needs* ``chython[ml]``), and QED with its three published weight sets
- Graph descriptors over the topological distance matrix -- eccentricities, Wiener index, radius,
  diameter, Balaban J -- and the adjacency and distance matrices themselves. *Needs* ``chython[ml]``
- ML views: a molecule or a mapped reaction as ``int32`` numpy arrays -- element, hydrogen and degree
  columns per atom, a topological distance block, and a reaction's two sides in one union. *Needs*
  ``chython[ml]``
- Template-based reaction application from SMIRKS, functional-group detection, and protecting-group
  detection and removal
- Stereochemistry includes tetrahedral, cis/trans, allene, atropisomer, helical and planar units,
  tetrahedral CIP assignment (``R/S`` and ``r/s``) and enhanced stereo groups
- 2D layout and depiction, with Jupyter support
- Interoperability with RDKit, CDK, Indigo, OpenBabel and CDPKit

**Not provided:**

=================================  =========================================================================
Feature                            What there is instead
=================================  =========================================================================
tautomer enumeration               ``standardize_isomers()`` places mobile hydrogens canonically: one
                                   tautomer per compound, not the set of them
maximum common substructure        none
molecule-to-molecule mapping       ``molecule.as_query().get_mapping(other)``; ``MoleculeContainer`` has no
                                   ``get_mapping`` of its own
condensed graph of reaction        ``rxn.modeling_view()`` (:doc:`reactions`); there is no ``CGRContainer``
random access into an SDF          ``SDFRead`` reads in sequence; ``tell()`` and no ``seek()`` or index
Bond and axial CIP assignment      Chython stores descriptors supplied by the input. See :doc:`stereo`.
=================================  =========================================================================

Input is treated as unreliable by default: a reader stores and logs what a file says, and repair is a
pipeline you run afterwards. See :doc:`standardize`.


Cookbook
--------

.. toctree::
   :maxdepth: 2

   concepts
   io
   pach
   molecule
   standardize
   salts
   stereo
   substructure
   reactions
   polymers
   ml
   depiction
   config


Links
------

- `Source code <https://github.com/chython/chython>`_
- `PyPI <https://pypi.org/project/chython/>`_
- `Issues <https://github.com/chython/chython/issues>`_

Chython is a fork of `CGRtools <https://github.com/stsouko/CGRtools>`_.
