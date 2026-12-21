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

    # IUPAC name writer for mol.iupac and iupac(mol) -- validated at assignment
    chython.iupac_engine = 'openclatura'  # default (Python >= 3.11)
    # Options: 'openclatura', 'nispo', 'orthonym' (needs Java)

    # Java JAR paths (CDK, OPSIN); assign a list of paths or read them from the environment
    chython.class_paths = None  # read CDK_PATH and OPSIN_PATH


RDKit Interoperability
-----------------------

``from chython.interop import rdkit`` gives a single callable that dispatches on its argument:
pass a chython molecule to export, pass an RDKit molecule to import.  Every toolkit has one such
callable — ``indigo``, ``openbabel``, ``cdk``, ``cdpkit`` and ``iupac`` beside it — and the export
direction of each is also a method on the container.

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
template lists and the atom–atom mapping carried both ways.  RDKit's atom map field holds one
integer, and the two things chython could put in it are separate flags: ``keep_mapping`` (on by
default) writes ``map_number``, so an unmapped molecule exports with an empty field, while
``keep_numbers`` writes chython's stable atom ids instead — a label to match results back on, not a
mapping.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    from rdkit.Chem import MolToSmiles
    from rdkit.Chem.rdChemReactions import ReactionToSmiles

    from chython import smiles

    print(MolToSmiles(smiles('c1ccccc1O').to_rdkit()))
    print(ReactionToSmiles(smiles('[CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3]').to_rdkit()))

.. testoutput::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    Oc1ccccc1
    [CH3:1][CH2:2][OH:3]>>[CH3:1][CH:2]=[O:3]

The other five converters are molecule-only; ``mol.to_indigo()``, ``mol.to_openbabel()``,
``mol.to_cdk()``, ``mol.to_cdpkit()`` and the ``mol.iupac`` property are their methods.
``rxn.to_rdkit()`` is the only reaction method, because RDKit is the only one of the five with a
reaction form.


IUPAC Names
-----------

``iupac('acetic acid')`` parses a name with OPSIN; ``iupac(mol)`` and ``mol.iupac`` write one with the
engine ``chython.iupac_engine`` names, or the one ``engine=`` names for a single call.  Each returns
``None`` for a molecule its engine cannot name, and an engine that is not installed raises
``ImportError``.

=================  =====================================  ========  ===============================
engine             needs                                  Python    extra
=================  =====================================  ========  ===============================
``'openclatura'``  rdkit                                  ≥ 3.11    ``chython[iupac-openclatura]``
``'nispo'``        rdkit                                  ≥ 3.10    ``chython[iupac-nispo]``
``'orthonym'``     rdkit, jpype1, a JVM                   ≥ 3.10    ``chython[iupac-orthonym]``
=================  =====================================  ========  ===============================

Orthonym reads each name back with OPSIN before returning it, and downloads the OPSIN 2.9.0 and
centres 1.2.1 jars into ``~/.cache/orthonym`` on first use. It runs its JVM in-process only if
Orthonym started that JVM itself. If ``from_iupac`` or CDK started it first, Orthonym runs one
``java`` subprocess per name. If Orthonym started it first, ``chython.class_paths`` is not applied
and CDK is not available in that process.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('nispo') is None or __import__('importlib').util.find_spec('rdkit') is None

    from chython import smiles
    from chython.interop import iupac

    print(iupac(smiles('CC(=O)Oc1ccccc1C(=O)O'), engine='nispo'))

.. testoutput::
    :skipif: __import__('importlib').util.find_spec('nispo') is None or __import__('importlib').util.find_spec('rdkit') is None

    2-(acetyloxy)benzoic acid


3D Conformers
-------------

``generate_conformers`` stores the generated geometry as models of the molecule and returns how many
landed.  The generated set replaces any models the molecule carried; the layout is untouched.  The
engine is controlled by ``chython.conformer_engine``.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    from chython import smiles
    from chython.interop.conformers import generate_conformers

    mol = smiles('CCO')

    stored = generate_conformers(mol, limit=2)
    # one model per stored conformer, and nothing generated came from a file
    print(stored == len(mol.conformers), mol.conformer(0).ext_index)

.. testoutput::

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
