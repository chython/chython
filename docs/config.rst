Configuration & Integrations
============================

Global settings, RDKit interoperability, 3D conformers, and pandas support.


Configuration Reference
-----------------------

.. testcode::

    import chython

    # 2D layout engine — validated at assignment
    chython.clean2d_engine = 'chython'  # default
    # Options: 'rdkit', 'smilesdrawer', 'cdk', 'obabel', 'indigo', 'chython'

    # JavaScript runtime under 'smilesdrawer' — validated at assignment
    chython.js_runtime = 'auto'  # default: V8 when importable, else QuickJS
    # Options: 'auto', 'quickjs', 'v8' (pip install chython[v8])

    # with engine 'chython', a chain -- a peptide of 4+ residues, a macrocycle of ring units -- lays
    # out on its backbone; every other engine ignores the switch
    chython.chain_layout = False  # default

    # 3D conformer engine
    chython.conformer_engine = 'rdkit'  # default
    # Options: 'rdkit', 'cdpkit'

    # IUPAC name writer for mol.iupac and iupac(mol)
    chython.iupac_engine = 'openclatura'  # default

    # Java JAR paths (CDK, OPSIN); assign a list of paths or read them from the environment
    chython.class_paths = None  # read CDK_PATH and OPSIN_PATH

See :ref:`iupac-names` for the supported name writers and their installation requirements.


RDKit Interoperability
-----------------------

Install ``chython[rdkit]`` to use ``chython.interop.rdkit()``. Pass a Chython molecule or reaction
to export it, or an RDKit molecule or reaction to import it.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    from chython import smiles
    from chython.interop import rdkit

    mol = smiles('c1ccccc1')

    # Export to RDKit, as a function or as the method that calls it
    rdkit_mol = rdkit(mol)
    rdkit_mol = mol.to_rdkit()

    # Import from RDKit.  No method: there is no chython container to hang it on yet
    mol_back = rdkit(rdkit_mol)

An import's records land on the container it produced: ``mol_back.log`` says what the conversion
clamped or dropped, in stage ``'interop'``, with nothing passed in.  Each molecule of an imported
reaction keeps its own, and ``rxn.log.by_subject('products[0]')`` reads the same records from the
reaction end.  The export direction keeps a ``log=`` list instead, since it returns a foreign object
and there is no chython container for its records to go on.

A reaction converts as an ``rdChemReactions.ChemicalReaction``, with the three sides in the three
template lists and the atom–atom mapping carried both ways. ``rdkit(mol, ...)`` and ``mol.to_rdkit()``
take the same export options. ``rxn.to_rdkit()`` applies them to each participating molecule.

* ``keep_mapping=True`` copies atom map numbers to RDKit's atom map field.
* ``keep_numbers=False`` leaves stable atom IDs out of that field. Set it to ``True`` to write those
  IDs, which take precedence over map numbers. Displaced map numbers are reported through ``log=``.
* ``keep_hydrogens=True`` preserves known implicit H counts as explicit counts on the RDKit atom.
  Set it to ``False`` to let RDKit derive the counts.
* ``keep_coordinates=None`` exports a 2D layout when at least one stored position has a nonzero
  coordinate. Use ``True`` to always include a 2D conformer or ``False`` to omit it. Stored 3D
  conformers are exported in model order, after the 2D layout when one is included.
* ``absolute=False`` exports supported stereo group members as stored. Use ``True`` to include
  otherwise ungrouped tetrahedral centres in an ABS group.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    from rdkit.Chem import MolToSmiles
    from rdkit.Chem.rdChemReactions import ReactionToSmiles

    from chython import smiles

    print(MolToSmiles(smiles('c1ccccc1O').to_rdkit()))
    print(ReactionToSmiles(smiles('[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3]').to_rdkit()))

    mapped = smiles('[CH3:7][OH:8]')
    by_id = mapped.to_rdkit(keep_numbers=True)
    assert by_id.GetAtomWithIdx(0).GetAtomMapNum() == mapped.atom_numbers[0]

.. testoutput::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    Oc1ccccc1
    [CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3]

Other toolkit converters
------------------------

The functions in this table live in ``chython.interop``. Pass a Chython molecule to export or,
for a two-way converter, the toolkit's molecule to import. Each converter takes an optional
``log=`` list. Import findings also go on the resulting molecule in stage ``'interop'``.

.. list-table::
   :header-rows: 1

   * - Function and export method
     - Toolkit molecule
     - Direction
     - Setup
   * - ``indigo()`` / ``mol.to_indigo()``
     - Indigo ``IndigoObject``
     - Read and write
     - ``chython[extra-clean2d]``
   * - ``openbabel()`` / ``mol.to_openbabel()``
     - Open Babel ``OBMol``
     - Read and write
     - ``chython[extra-clean2d]``
   * - ``cdk()`` / ``mol.to_cdk()``
     - CDK ``IAtomContainer``
     - Read and write
     - ``chython[extra-clean2d]``, Java, and a CDK JAR configured through ``CDK_PATH``
   * - ``cdpkit()`` / ``mol.to_cdpkit()``
     - CDPKit ``CDPL.Chem.BasicMolecule``
     - Write
     - ``chython[extra-clean3d]``

Export atom order follows ``mol.atom_numbers``. Check the export log if you need to preserve
stereo or other details through a conversion. See the toolkit sections under :doc:`stereo` for
format-specific behaviour.


.. _conformer-generation:

3D Conformers
-------------

``generate_conformers(mol, /, limit=10, *, optimize=False, engine=None, **kwargs)`` generates up to
``limit`` 3D models and returns the number stored. A successful run replaces the stored 3D models.
A return value of ``0`` means the engine produced no conformers and the previous models are kept.
The 2D layout is preserved. Set ``engine=`` for a single call or ``chython.conformer_engine`` for
the process default.

* ``'rdkit'`` is the default and uses ETKDG. Install ``chython[rdkit]``. Extra keywords such as
  ``randomSeed`` go to RDKit's ``EmbedMultipleConfs()``. Set ``optimize=True`` to run MMFF94 after
  embedding.
* ``'cdpkit'`` uses CDPKit's ``ConformerGenerator``. Install ``chython[extra-clean3d]``. The engine
  already minimizes conformers and accepts ``timeout`` (60 seconds), ``min_rmsd`` (0.5), and
  ``energy_window`` (20.0).

.. testcode::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    from chython import smiles
    from chython.interop.conformers import generate_conformers

    mol = smiles('CCO')

    stored = generate_conformers(mol, limit=2, engine='rdkit', optimize=True, randomSeed=42)
    # one model per stored conformer, and nothing generated came from a file
    print(stored == len(mol.conformers), mol.conformer(0).ext_index)

.. testoutput::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    True None


Pandas Integration
------------------

Call ``patch_pandas()`` in notebooks that use older pandas releases. It lets pandas print a molecule
as SMILES in a cell. Current pandas releases already use the molecule's string representation.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('pandas') is None

    import pandas as pd
    from chython import smiles, patch_pandas

    # Call once to enable molecule display in DataFrames
    patch_pandas()

    df = pd.DataFrame({
        'mol': [smiles('CCO'), smiles('c1ccccc1')],
        'name': ['ethanol', 'benzene'],
    })
    # Molecules display correctly in DataFrame
