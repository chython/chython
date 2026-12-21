Cheminformatics concepts
========================

A chemical record can describe several things at once. A molecule's graph describes its atoms and
bonds, coordinates place those atoms in a drawing or model, and annotations carry information such
as atom mapping, names, and experimental provenance. The distinction matters when comparing structures,
preparing a dataset, or choosing an export format.

Atoms, bonds and components
----------------------------

An atom in a Chython molecule has an element and may carry an isotope, a formal charge, or a radical.
Formal charge belongs to the graph. A partial charge belongs to a model of the electron distribution.
Hydrogens can appear as individual atoms or as counts on their neighbours. An unknown implicit count
is exposed as ``None``. It can arise when a record leaves an aromatic nitrogen's hydrogen count
undetermined or supplies a valence Chython cannot interpret.

A dot in SMILES separates disconnected fragments. The fragments can be counterions, solvents, or
separate molecules. ``split()`` finds the connected components. :doc:`salts` explains how to assign
chemical roles to them.

.. testcode::

    from chython import smiles

    salt = smiles('[13CH3]C[O-].[Na+]')
    print(salt.isotope_of(1), salt.charge_of(3), len(salt.split()))

.. testoutput::

    13 -1 2

The first carbon is carbon-13, the oxygen has formal charge −1, and the sodium is its own component.
Atom IDs identify atoms within a container. Atom map numbers annotate correspondences in a reaction and
may be carried between containers. See :doc:`molecule` for editing IDs and :doc:`reactions` for mapping.

Molecular identity and normalization
-------------------------------------

SMILES spells a graph by walking it. Two walks can describe the same structure. A molecular formula
counts atoms, so it also groups structures with different connectivity. Ethanol and dimethyl ether
both contain two carbons, six hydrogens, and one oxygen. The oxygen is terminal in ethanol and links
the two carbons in dimethyl ether.

.. testcode::

    ethanol = smiles('CCO')
    ethanol.set_map_number(1, 7)
    print(ethanol == smiles('OCC'), ethanol == smiles('COC'))

.. testoutput::

    True False

Chython compares the stored structures, including specified stereochemistry. Traversal order, atom
map numbers and drawing coordinates are independent of that comparison. :doc:`stereo` explains what
changes when a configuration is unspecified, explicitly assigned, or part of an enhanced stereo group.

Delocalization, tautomers and protonation
-----------------------------------------

An aromatic system has delocalized electrons. Aromatic SMILES uses lower-case atom symbols to encode
that representation. A Kekulé drawing localizes the bonds into one assignment of single and double
bonds. Benzene can be written both ways. Chython preserves the input bond orders and uses ``thiele()``
for explicit aromatization and ``kekule()`` for explicit localization.

.. testcode::

    aromatic = smiles('c1ccccc1')
    localized = smiles('C1=CC=CC=C1')
    print(aromatic == localized)
    localized.thiele()
    print(aromatic == localized)

.. testoutput::

    False
    True

Resonance forms differ in the placement of electrons while the nuclei keep their positions. In common
prototropic tautomerism, a hydrogen changes atom and the bond orders change with it. Protonating a
molecule adds a proton and changes its net charge. These distinctions affect searches and computed
properties such as hydrogen-bond donor and acceptor counts. Chython stores what a reader can recover
and records interpretation issues in ``mol.log``. The passes in :doc:`standardize` let you choose when
to reconcile representations and produce a normalized key.

Substructure and similarity
---------------------------

SMARTS describes a pattern of atoms and bonds. A substructure search asks whether the molecule has
a connected arrangement satisfying the pattern, including any charge, hydrogen, ring, or stereo
constraints the pattern specifies.

.. testcode::

    from chython import smarts

    carbonyl = smarts('C=O')
    print(carbonyl <= smiles('CC=O'), carbonyl <= ethanol)

.. testoutput::

    True False

A fingerprint summarizes features for similarity search. Morgan fingerprints encode neighbourhoods
around atoms, linear fingerprints encode paths, and MACCS keys record a fixed list of structural
patterns. For bit fingerprints, Tanimoto similarity divides the number of shared set bits by the
number of bits set in either fingerprint. Compare fingerprints made with the same method and settings.
Different features can fold onto the same bit, so verify structural requirements with a SMARTS query.
See :doc:`substructure` for the query dialect, fingerprint options, and examples.

Descriptors summarize properties of a whole molecule. Topological descriptors use the graph, and
topological polar surface area estimates a surface from structural fragments. Geometry-dependent
properties depend on the coordinates and the choice of conformer. See :doc:`molecule` for descriptors
and :doc:`ml` for graph and reaction arrays.
