Molecules
=========

A molecule's graph describes its atoms and bonds. Coordinates place the atoms in a 2D drawing or a
3D model. Atom map numbers, the name, and experimental provenance are annotations that a record can
carry alongside the structure. See :doc:`io` for reading and writing this information.

Every sample on this page is executed by the test suite, and the page shares one namespace down its
length: a molecule parsed in the first sample is the subject of the fifth. Each picture is the ``svg``
the sample above it left, drawn by ``depict()`` and stored by nobody -- :doc:`depiction` is the page
about that call and about the overlays a few of the figures here use.


Molecular Formula and Mass
--------------------------

.. testcode::

    from chython import smiles

    mol = smiles('CC(=O)Oc1ccccc1C(=O)O')  # aspirin

    mol.brutto            # {'C': 9, 'H': 8, 'O': 4}
    mol.brutto_formula    # 'C9H8O4'
    mol.element_counts    # {6: 9, 8: 4} -- heavy atoms, keyed by atomic number
    float(mol)            # 180.157... average atomic masses
    int(mol)              # 0 -- the total formal charge

    svg = mol.depict()    # a layout is computed for the drawing and not stored

.. figure:: images/aspirin.svg
   :width: 220px

   Aspirin, the molecule the next three sections ask their questions about. Carbons are unlabelled and
   the aromatic ring wears a dashed inner line rather than alternating double bonds, both being style
   defaults.

``float(mol)`` and ``int(mol)`` are the mass and the charge. ``molecular_mass`` and
``molecular_charge`` are the second spelling of each, exactly equal and warning-free.

A formula counts atoms. Ethanol (``CCO``) and dimethyl ether (``COC``) both have the formula
``C2H6O``. In ethanol the oxygen is terminal. In dimethyl ether it joins the two carbons.

``brutto_formula_html`` is the same string with each count above one in a ``<sub>``, for a template
that renders a formula rather than printing it:

.. testcode::

    print(mol.brutto_formula_html)

.. testoutput::

    C<sub>9</sub>H<sub>8</sub>O<sub>4</sub>


Drug-Likeness Descriptors
-------------------------

Descriptors summarize properties of a molecule. Topological polar surface area (TPSA) estimates
polar surface area from structural fragments.

.. testcode::

    mol.hydrogen_bond_donors_count     # N/O/S with H
    mol.hydrogen_bond_acceptors_count  # O/N/S with lone pairs
    mol.rotatable_bonds_count          # non-ring single bonds (excludes amide-like)
    mol.carbon_count
    mol.carbon_sp3_count
    mol.carbon_sp3_fraction            # sp3 carbons / total carbons

    mol.tpsa                           # topological polar surface area
    mol.crippen_logp                   # Wildman-Crippen logP
    mol.crippen_mr                     # Wildman-Crippen molar refractivity
    mol.qed                            # quantitative estimate of drug-likeness, QED_w,mo

``qed`` is the mean-weight variant, the paper's recommended default;
``chython.chemistry.qed(mol, weights='max')`` and ``weights='unweighted'`` reach the other two published
weight sets. ``chython.chemistry.qed_properties(mol)`` returns the eight raw inputs before desirability
and ``chython.chemistry.alert_count(mol)`` the eighth of them on its own. That eighth input is
``chython/chemistry/tables/qed_alerts.tsv``'s -- 64 alerts, fewer than the 116 the published alert set
names, each one proved to fire by a probe compound in the table. A chython score and another
implementation's are therefore two numbers with the same name.

``mol.tpsa`` reports the nitrogen and oxygen contributions in Å². Use
``chython.chemistry.tpsa(mol, sulfur_phosphorus=True)`` to include the published sulfur and phosphorus
terms. A polar atom with an unmatched environment contributes zero and is reported in ``mol.log``.


.. _maccs-structural-keys:

MACCS Structural Keys
---------------------

Methods rather than properties, because they return an array and a set:

.. testcode::

    keys = mol.maccs_keys()            # ndarray(167) uint8
    print(keys[0], keys[164], keys[44])

.. testoutput::

    0 1 0

**One-based**: ``keys[n]`` is published key *n* for *n* in 1..166, and index 0 is permanently zero so
that no caller writes ``n - 1``. Key 44 is permanently zero as well -- its published description is the
placeholder ``OTHER``, so there is nothing to transcribe and a guessed pattern would be invented
chemistry.

.. testcode::

    mol.maccs_bit_set()                # frozenset of the key numbers set, 1..166

Use ``mol.similarity(other, fingerprint='maccs')`` to compare the keys of two molecules.
See :ref:`compare-fingerprints` for the available equations.

The numbering is MDL's; the patterns are chython's reading of the published key descriptions, in
``chython/chemistry/tables/maccs.tsv``, and each is pinned by one molecule that must set it and one
near-miss that must not in the source checkout’s ``chython/chemistry/test/maccs_corpus.tsv``.
Widely used implementations knowingly differ
from the published list, and where they do this table follows the publication -- so a bit that differs
from another toolkit's is a documented difference and not a defect.


Ring Properties
---------------

.. testcode::

    naph = smiles('c1ccc2ccccc2c1')  # naphthalene

    naph.rings            # [(...), (...)] -- a minimum cycle basis, atom ids per ring
    naph.sssr             # the same list: a smallest set of smallest rings IS a minimum cycle basis
    naph.rings_count      # 2 -- the circuit rank
    naph.aromatic_rings   # the subset whose every bond has order 4

.. testcode::

    from chython.depict import Highlight

    svg = naph.depict(overlays=[Highlight(atoms=ring, label=f'ring {i}')
                                for i, ring in enumerate(naph.rings, 1)])

.. figure:: images/ring-basis.svg
   :width: 200px

   The two rings ``naph.rings`` returns, a colour each. The fused pair is in both and wears both; the
   ten-membered perimeter is the sum of the two and so is in no basis.

``rings`` is a **minimum cycle basis** and not the relevant-cycle set, which is exponential. Order-8
(dative) bonds are excluded, so ferrocene is two five-rings and its iron is in none of them. A
kekulized molecule has no order-4 bonds and so gets an empty ``aromatic_rings`` -- the honest answer
rather than a perception fallback.

.. testcode::

    ferrocene = smiles('[CH]1=[CH][CH]=[CH][CH]1->[Fe]<-[CH]1=[CH][CH]=[CH][CH]1')

    print(ferrocene.rings_count, ferrocene.in_ring_of(6))   # 6 is the iron
    svg = ferrocene.depict()

.. testoutput::

    2 False

.. figure:: images/ring-dative.svg
   :width: 200px

   Ferrocene: two five-rings, and the iron on neither of them. A dative bond is drawn dashed, which is
   the same fact the ring code reads.

Per-atom ring questions
~~~~~~~~~~~~~~~~~~~~~~~

There is no dict of rings per atom. The per-atom descriptors carry the *relevant*-cycle semantics,
which is strictly more than the basis can say, and they are derived without ever materialising the
cycles. Ask the atom.

.. testcode::

    n = naph.atom_numbers[0]

    naph.in_ring_of(n)      # True -- is this atom in any ring at all
    naph.ring_count_of(n)   # ring families through it: interchangeable equal rings count once
    naph.ring_sizes_of(n)   # frozenset({6}) -- the sizes, not the rings
    naph.macrocycle_of(n)   # is it on a ring larger than 24?  False here

    # the basis rings through one atom: filter the basis yourself
    [ring for ring in naph.rings if n in ring]

    # and the same for every atom, if a dict really is what you want
    {a: [r for r in naph.rings if a in r] for a in naph}

    # "are these two atoms in one ring" needs no ring list at all
    naph.shares_ring(naph.atom_numbers[0], naph.atom_numbers[1])

    # bonds answer too
    naph.bond_in_ring(naph.atom_numbers[0], naph.atom_numbers[1])

``ring_sizes_of`` returns a ``frozenset`` of exact sizes from 3 to 24. Above 24 the size is not
recoverable from the atom -- ``macrocycle_of`` reports the fact and ``rings`` carries the size.

.. testcode::

    azulene = smiles('c1ccc2cccccc12')
    fused = [n for n in azulene if azulene.ring_count_of(n) == 2]

    print(sorted(azulene.ring_sizes_of(fused[0])))
    svg = azulene.depict(overlays=[Highlight(atoms=fused)])

.. testoutput::

    [5, 7]

.. figure:: images/ring-count.svg
   :width: 220px

   Azulene's two fusion carbons, the only atoms where ``ring_count_of`` reads 2. They are also the only
   ones whose ``ring_sizes_of`` holds two sizes, one per ring they are on.


Graph Descriptors
-----------------

Topological descriptors are calculated from the molecular graph. For arrays of atom features and
graph distances for molecules and mapped reactions, see :doc:`ml`.

.. testcode::

    mol = smiles('CC(=O)Oc1ccccc1C(=O)O')  # aspirin

    # composition
    mol.heteroatoms_count              # atoms that are neither C nor H
    mol.valence_electrons_count        # sum of Zv - charge + implicit hydrogens

    # ring systems, all of them counts over the minimum cycle basis
    mol.aromatic_rings_count
    mol.aliphatic_rings_count          # the complement: the two sum to rings_count
    mol.saturated_rings_count          # every bond in the ring is single
    mol.heterocycles_count
    mol.aromatic_heterocycles_count
    mol.spiro_atoms_count
    mol.bridgehead_atoms_count
    mol.fused_ring_systems_count       # connected components of the ring bonds

    # topological indices
    mol.randic_index                   # Randic 1975; the same number as chi(1)
    mol.zagreb_index()                 # M1; zagreb_index(2) is M2.  Gutman 1972
    mol.bertz_ct                       # Bertz 1981, with chython's stated connection partition
    mol.hall_kier_alpha                # Hall and Kier's covalent radius correction
    mol.chi(2)                         # Kier-Hall connectivity index, orders 0-4
    mol.chi(2, valence=True)           # the delta-v variant: Zv - h in place of the degree
    mol.kappa(2)                       # Kier shape index, orders 1-3
    mol.kappa(2, alpha=True)           # with the Hall-Kier alpha correction

The descriptors built on the topological distance matrix are separate, because they need numpy — an
optional dependency, ``pip install chython[ml]``. ``distance_matrix`` is the only shortest-path code in
the core, so everything that reads a vertex distance reads its array; without numpy each of these
raises ``ImportError`` naming the extra, and everything above is unaffected.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('numpy') is None

    # distances -- one BFS per atom, shared with distance_matrix()
    mol.eccentricities()               # (n,) int32, indexed like distance_matrix rows
    mol.graph_radius                   # the smallest eccentricity
    mol.graph_diameter                 # the largest
    mol.wiener_index                   # Wiener 1947
    mol.balaban_j                      # Balaban 1982.  RAISES on a disconnected molecule

    # per-atom, (n,) float64.  Kier and Hall, Pharm. Res. 1990, 7, 801
    mol.estate_intrinsic_states()      # the intrinsic state I, from period, valence delta and degree
    mol.estate_indices()               # I perturbed by every other atom, weighted by 1/(dist + 1)**2

The two E-state arrays are indexed like every other per-atom array: row ``i`` belongs to
``mol.atom_numbers[i]``. Their sums are equal -- the perturbation is antisymmetric in the pair, so it
cancels over a whole molecule, across components included -- and an atom of degree 0 reports ``nan`` in
both, the intrinsic state dividing by the degree:

.. testcode::
    :skipif: __import__('importlib').util.find_spec('numpy') is None

    print(round(mol.estate_indices().sum(), 6), round(mol.estate_intrinsic_states().sum(), 6))
    print(smiles('[Na+]').estate_indices().tolist())

.. testoutput::

    40.166667 40.166667
    [nan]

Every one of these is computed on demand and none is cached: an edit changes the answer.  The graph they
describe is the graph as stored -- a dative bond is an edge and an explicit hydrogen is a vertex -- so the
classical indices, which are defined on the hydrogen-suppressed graph, want a molecule whose hydrogens are
implicit.

A disconnected molecule gets a defined answer from all of them but ``balaban_j``, which raises
``ValueError`` and names ``split()``: a vertex distance sum needs a path to every atom.


Other Properties
----------------

.. testcode::

    mol.atom_count                 # heavy atoms only
    mol.bond_count
    mol.aromatic_bond_count
    mol.is_kekule                  # exactly aromatic_bond_count == 0
    mol.connected_components_count
    mol.component_labels           # {stable id: 0-based component}, the per-atom form of that count
    mol.atoms_of_element(8)        # the ids of every oxygen, in index order
    mol.is_radical                 # True if any atom is a radical

``atoms_count`` and ``bonds_count`` are the second spelling of ``atom_count`` and ``bond_count``,
exactly equal and warning-free.


Iterating Atoms and Bonds
--------------------------

.. testcode::

    mol = smiles('CCO')

    # Iterate atom numbers -- an atom number IS its stable id
    for n in mol:
        print(n)

    # the same list, without the loop
    mol.atom_numbers

    # Iterate Atom views.  `atoms()` yields ONE object per atom, not a (number, atom) pair --
    # the number is a field of the view.
    for atom in mol.atoms():
        print(atom.n, atom.atomic_symbol, atom.element)

    # `(n, atom)` pairs, for the loop that wants the id as a variable rather than as `atom.n`
    dict(mol.numbered_atoms())

    # Iterate Bond views, each bond once, with bond.n the lower of the two ids
    for bond in mol.bonds():
        print(bond.n, bond.m, bond.order)  # order: 1, 2, 3, 4 (aromatic), 8 (dative)

    # Connected components
    mol.connected_components   # [(1, 2, 3)] -- a tuple of atom ids per component

.. testoutput::
    :hide:

    1
    2
    3
    1 C 6
    2 C 6
    3 O 8
    1 2 1
    2 3 1

``atom.element`` is the atomic **number**; ``atom.atomic_symbol`` is the string. There is no
``atomic_number`` field -- one field, one name, and the number is the one the arena stores.

``atoms()`` yields the bare view because that is the right default; ``numbered_atoms()`` is sugar over it
for the loop that needs the id beside it, and ``dict(mol.numbered_atoms())`` is the map otherwise written
as a comprehension.

.. testcode::

    from chython.depict import ValueLabels

    svg = mol.depict(overlays=[ValueLabels({n: n for n in mol}, fmt='{:.0f}')])

.. figure:: images/atom-ids.svg
   :width: 140px

   The three ids the loops above walked. There is no style switch that draws them: the depictor's own
   per-atom number is ``map_number``, a separate field, and these are values like any other.


Single Atom / Bond Access
--------------------------

.. testcode::

    atom = mol.atom(1)       # the Atom view for id 1; KeyError when there is no such atom
    bond = mol.bond(1, 2)    # the Bond view; KeyError when the two are not bonded

    1 in mol                 # True/False -- is there an atom with this id
    mol.order_of(1, 2)       # the bond order, or None when there is no bond

    mol.index_of(1)          # the atom's position in the arena, for matrix rows
    mol.number_of(0)         # and back

``1 in mol`` and ``order_of(n, m) is not None`` are the two spellings; there is no ``has_atom`` or
``has_bond``. An absent atom raises ``KeyError`` from the id lookup.


Atom Properties
---------------

An atom has an element and can carry an isotope, a formal charge, or a radical. Formal charge is
part of the molecular graph. Partial charge is a property of a model of the electron distribution.
Hydrogens can be stored as individual atoms or as counts on their neighbours. The implicit count
reads as ``None`` when Chython cannot determine it, for example from an ambiguous aromatic nitrogen
or an unsupported valence. See the Hydrogens section in :doc:`standardize`.

.. testcode::

    atom = mol.atom(1)

    atom.atomic_symbol       # 'C', 'N', 'O', ...
    atom.element             # 6, 7, 8, ... -- the atomic number
    atom.atomic_radius       # the calculated radius in angstroms; 0.0 for the R marker
    atom.is_metal            # bool: one of the 93 elements the `[M]` primitive is drawn from
    atom.valence_electrons   # the group's valence electron count; 0 for the R marker and the f block
    atom.isotope             # the mass number, 0 when the record states none
    atom.charge              # formal charge (int)
    atom.radical             # bool; `is_radical` is the same flag
    atom.implicit_h          # implicit H count, or None when nothing could derive one
    atom.explicit_h          # count of explicit H neighbours
    atom.total_h             # implicit + explicit, or None when the implicit half is unknown
    atom.degree              # bonded heavy atoms
    atom.neighbors           # the same count under an alias; the walk is mol.neighbors_of(n)
    atom.heteroatoms         # bonded atoms that are neither C nor H
    atom.hybridization       # 1=sp3, 2=sp2, 3=sp, 4=aromatic, 5=cumulated, 6=other
    atom.in_ring             # bool
    atom.ring_count          # ring families through this atom
    atom.ring_sizes          # frozenset of ring sizes, 3..24
    atom.macrocycle          # bool: on a ring larger than 24
    atom.map_number          # atom-atom mapping, 0 when unmapped -- SEPARATE from atom.n
    atom.n                   # the atom's number, a stable id
    atom.parity              # 0 unset, 1 even, 2 odd
    atom.stereo              # bool: parity is configured
    atom.stereo_group        # (kind, group) for an OR/AND enhanced-stereo group
    atom.cip                 # a STATED CIP descriptor ('R', 'S', ...), else None
    atom.x, atom.y           # 2D coordinates, None when there is no layout yet
    atom.xy                  # the (x, y) pair, None when there is no layout yet

Atom IDs identify atoms within a container. Map numbers annotate correspondences across the
molecules in a reaction. See :doc:`reactions` for examples of mapping.

There is no ``atomic_mass`` on the view: the average mass is a property of the *molecule*
(``float(mol)``), and an isotope is ``atom.isotope``.

``atomic_radius`` is the **calculated** radius -- an SCF orbital measure, neither covalent nor van der
Waals -- and it is element data, the same for every atom of an element. It is on the view because its
readers hold an atom already: it sizes a sphere in a 3D depiction and thresholds distance-based bond
perception. The header of ``chython/core/elements.tsv`` states the column, including the 32 rows the
published set does not reach, which carry the group analogue one period up.

``is_metal`` reads the element list the ``[M]`` primitive is drawn from, one boundary for both, so the
property and the query cannot disagree about an element. It is a question about the **element alone**:
``[Na+]`` answers ``True`` while ``[M]``, which is neutral by definition, does not match it -- ``[M;*]``
is the query that does. Every metalloid answers ``False``, B Si Ge As Se Sb Te among them, and so does
the R marker, which has no element at all.

.. testcode::

    from chython import smarts

    salt = smiles('[Na+].CC(=O)[O-]')
    print([a.atomic_symbol for a in salt.atoms() if a.is_metal])
    print(bool(smarts('[M]') <= salt), bool(smarts('[M;*]') <= salt))

.. testoutput::

    ['Na']
    False True

``degree``, ``neighbors`` and ``heteroatoms`` here are **structural** counts, so a dative bond counts
like any other. The SMARTS primitives ``D``, ``x`` and ``z`` count *substituents* and ignore a dative
bond, which is why ``[N;D3]`` matches the nitrogen of ``[Fe]~N(C)(C)C`` while ``atom.degree`` reads 4.
Both are correct; they answer different questions.

Atom and bond views are unhashable. Use their scalar properties as dictionary keys or set members,
or use stable IDs to key graph data.

Every field has a scalar accessor on the molecule, which is the form to reach for in a loop -- no view
object is built:

.. testcode::

    mol.element_of(1)
    mol.radius_of(1)
    mol.charge_of(1)
    mol.isotope_of(1)
    mol.radical_of(1)
    mol.implicit_h_of(1)
    mol.total_h_of(1)
    mol.explicit_h_of(1)
    mol.degree_of(1)
    mol.heteroatoms_of(1)
    mol.hybridization_of(1)
    mol.map_number_of(1)
    mol.xy_of(1)             # None until there is a layout
    mol.xyz_of(1)            # model 0, None unless the molecule carries a conformer -- see Conformers

Nine of the view's fields are writable -- ``charge``, ``isotope``, ``radical`` (or ``is_radical``),
``implicit_h``, ``map_number``, ``stereo``, ``x``, ``y`` and ``xy`` -- and ``Bond.order`` is too. Each
assignment goes through the molecule's own setter, so an edit journalled through a view is the same
edit as one journalled through the container. When a committed edit advances the molecule's
generation, views held before the edit become stale. A view that made an immediate edit stays
current. Accessing molecule data through a stale view raises ``RuntimeError``. The view still
exposes its atom or bond IDs.

.. testcode::

    atom = mol.atom(1)
    atom.charge = 1
    print(mol.charge_of(1))

    stale = mol.atom(1)
    mol.set_charge(1, 0)
    try:
        stale.charge
    except RuntimeError as e:
        print(e)

.. testoutput::

    1
    stale Atom view: the molecule was mutated

The molecule also provides setters for these fields. Change an atom's element with
``set_element()`` and set both coordinates at once with ``set_xy()``.

.. testcode::

    ethanol = smiles('CCO')
    ethanol.set_element(1, 'N')      # what the atom IS, keeping its id, its bonds and its charge
    ethanol.calc_implicit(1)         # the count the new element implies
    ethanol.set_isotope(1, 15)       # 0 clears it
    ethanol.set_radical(1, False)
    ethanol.set_hydrogens(1, 2)      # or H_UNKNOWN -- see :doc:`standardize`
    ethanol.set_map_number(1, 3)     # annotation only: never part of identity
    ethanol.set_order(1, 2, 2)
    print(ethanol)

.. testoutput::

    [CH2](=[15NH2])O

``set_element`` is why a mutation exists for the field at all: rebuilding the atom to change it would
allocate a new stable id and break every reference held to the old one. It keeps the id, and the
hydrogen count it leaves in place is the previous element's -- ``calc_implicit`` is the call that fixes
that, and :doc:`standardize` is the page about it.


Conformers
----------

Geometry-dependent properties use the coordinates of the selected conformer.

``xyz_of`` and ``has_3d`` answer for model 0. A molecule holds up to 65535 models, reached through
``mol.conformers`` -- a tuple of ``Conformer`` views -- or ``mol.conformer(i)``, which raises
``IndexError`` rather than ``KeyError`` because an index is a list position and not a stable id. A
``Conformer`` answers ``index``, ``ext_index`` (the number the file gave the model, or None),
``xyz_of(n)`` and ``coordinates``. Models are written through ``edit()``:

.. testcode::

    from chython import smiles

    water = smiles('O')
    numbers = water.atom_numbers                    # a clean read; a session refuses one
    with water.edit():
        for n in numbers:
            water.set_xyz(n, 0., 0., 0.)            # model 0, created by setting it
        second = water.add_conformer(ext_index=2)
        for n in numbers:
            water.set_xyz(n, 1., 1., 1., model=second)

    print(len(water.conformers), water.conformers[1].ext_index)
    print(water.conformer(1).xyz_of(numbers[0]))
    print(water.xyz_of(numbers[0]))

.. testoutput::

    2 2
    (1.0, 1.0, 1.0)
    (0.0, 0.0, 0.0)

``add_conformer`` returns the new model's index and ``drop_conformer(i)`` removes one, the survivors
compacting down. One session either adds or drops, never both: a drop shifts the models above it while
an add counts from the unshifted count, so an index returned before the seal would mean something else
after it. A conformer is out of the molecule's identity -- two molecules that differ only in their
geometry are equal and hash alike.

``mol.depict3d(index)`` draws a stored model and ``mol.view3d(index)`` shows it in a notebook; both are
documented in :doc:`depiction`. Neither invents a geometry -- a molecule carrying no model is refused,
where the 2D side falls back to a temporary plane.

See :ref:`conformer-generation` for generating and storing models with RDKit or CDPKit.


The R Marker
------------

An R is element 0: a marker for a fragment's attachment point. It is not a query primitive and not an
element -- ``[R]`` inside a SMARTS pattern goes on meaning ring count -- and it obeys three rules:

* **It matches nothing.** No query reaches an R, ``[A]`` and ``[*]`` included.
* **It reads as carbon for a NEIGHBOUR's derived features**: the neighbour's neighbour count, implicit
  hydrogen count and heteroatom count all see a carbon, so a fragment's site carries the hydrogen count
  it will carry once the marker is replaced.
* **It is never carbon for identity.** The canonical form, ``==``, ``hash``, the brutto formula and the
  fingerprints all separate an R from a carbon.

The spellings, per format:

* SMILES: ``[R]`` for an unindexed marker, ``[R1]`` through ``[R99]`` for an indexed one.
* CTfile: the V2000 symbol column and the V3000 atom-type token read ``R``, ``R#``, ``R<n>`` and ``*``,
  the index coming from an ``M  RGP`` line (V2000) or an ``RGROUPS=`` keyword (V3000). The writers emit
  a bare ``R`` for an unindexed marker, and ``R#`` plus ``M  RGP`` / ``RGROUPS=(1 <n>)`` for an indexed
  one, which is the form other readers expect.

The accessors are two read-only fields on the atom view and one setter on the edit session:

.. testcode::

    from chython import R_INDEX_MAX

    marked = smiles('[R1]c1ccccc1')
    print(marked.atom(1).is_r, marked.atom(1).r_index, marked.atom(1).atomic_symbol)

    with marked.edit() as e:
        e.set_r_index(1, 7)
    print(marked.atom(1).atomic_symbol, R_INDEX_MAX)

.. testoutput::

    True 1 R1
    R7 99

.. testcode::

    svg = marked.depict()

.. figure:: images/r-marker.svg
   :width: 160px

   The marker draws as its own symbol -- ``R7`` after the edit above, and never as the carbon it reads
   as for its neighbour's hydrogen count.

A molecule holding an R is refused as a query, the marker matching nothing so the query could never
match, and ``inchi``, ``inchikey`` and ``pack`` refuse it too, neither format having a field for it. It
is a legitimate substructure TARGET: asking whether an ordinary molecule is a substructure of an
R-bearing one answers False rather than raising.

The sticker enumerators in :doc:`reactions` are the marker's first consumer -- they cut a molecule at a
coupling handle and cap the cut with an R.


Atom Neighbors / Environment
-----------------------------

There is no ``environment(n)`` yielding ``(neighbour, bond, atom)`` triples. The question splits into
two, and each half is answered directly rather than by a tuple whose shape depends on its arguments:

.. testcode::

    n = mol.atom_numbers[1]

    # who are the neighbours, and what is each bond?
    for m in mol.neighbors_of(n):
        print(m, mol.order_of(n, m), mol.element_of(m))

    # the Atom/Bond views, when you want them
    for m in mol.neighbors_of(n):
        atom, bond = mol.atom(m), mol.bond(n, m)

    # just the numbers -- `neighbors_of` already IS that call
    mol.neighbors_of(n)

.. testoutput::
    :hide:

    1 1 6
    3 1 8

For an environment *as a molecule*, ``augmented_substructure`` cuts one out, counting bonds from a
seed:

.. testcode::

    tol = smiles('Cc1ccccc1')
    seed = [tol.atom_numbers[1]]

    tol.augmented_substructure(seed, deep=0)   # the seed alone
    tol.augmented_substructure(seed, deep=1)   # plus its direct neighbours
    tol.augmented_substructures(seed, deep=3)  # every shell, as a list, seed first

The radius saturates rather than raising, and ``augmented_substructures`` stops as soon as a shell
adds no atom, so its list may be shorter than ``deep + 1``.

.. testcode::

    from chython.depict import AtomHalo

    depth = {}
    for i, shell in enumerate(tol.augmented_substructures(seed, deep=2)):
        for n in shell.atom_numbers:
            depth.setdefault(n, i)         # the shell an atom first appears in

    svg = tol.depict(overlays=[AtomHalo(depth, colormap='viridis', encode='color')])

.. figure:: images/augmented-shells.svg
   :width: 190px

   The shells around one ring carbon: 0 is the seed, 1 its neighbours, 2 one bond further. The atom
   with no halo is the para carbon, which ``deep=2`` does not reach.


Adjacency Matrix
-----------------

Both matrices are numpy arrays, so both need ``pip install chython[ml]``; without it they raise
``ImportError`` naming the extra.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('numpy') is None

    adj = mol.adjacency_matrix()                # 0/1
    adj = mol.adjacency_matrix(set_bonds=True)  # the stored bond order as the value

    dist = mol.distance_matrix()                # topological distances

Rows and columns are **arena positions, not atom numbers**: row ``i`` is ``mol.atom_numbers[i]``, and
``mol.index_of(n)`` is the inverse. A matrix keyed by atom number is not expressible once numbers are
sparse, which they are after any deletion.


Building Molecules
------------------

.. testcode::

    from chython import MoleculeContainer

    mol = MoleculeContainer()

    # Add atoms.  The return value is the new atom's stable id, allocated by the container --
    # there is no `n=` argument, because an id is never chosen and never reused.
    n1 = mol.add_atom('C')          # from symbol
    n2 = mol.add_atom('C')
    n3 = mol.add_atom(8)            # from atomic number (oxygen)

    # Add bonds (1=single, 2=double, 3=triple, 4=aromatic, 8=dative)
    mol.add_bond(n1, n2, 1)
    mol.add_bond(n2, n3, 2)

    # A builder states nothing about hydrogens, so the counts start unknown.  Derive them.
    mol.derive_hydrogens()
    print(mol)

.. testoutput::

    C(C)=O

``add_atom`` also takes ``charge``, ``isotope``, ``radical``, ``map_number`` and ``implicit_h`` as
keywords. Omitting ``implicit_h`` says *nothing* about hydrogens and stores the unknown sentinel; pass
``implicit_h=0`` to state that the atom carries none.

To choose the numbers, build first and relabel:

.. testcode::

    salt = MoleculeContainer()
    a, b = salt.add_atom('C'), salt.add_atom('O')
    salt.add_bond(a, b, 1)
    salt.remap({a: 10, b: 20})
    print(salt.atom_numbers)

.. testoutput::

    [10, 20]

``remap`` is in place and moves only the labels: atom order, bonds and every derived descriptor are
untouched. For a relabelled copy, ``mol.copy().remap(...)``.

Deleting, and batching several edits into one recalculation:

.. testcode::

    # Batch modifications -- derived data is recomputed once, on leaving the session
    with mol.edit() as e:
        n4 = e.add_atom('N', implicit_h=2)
        e.add_bond(n2, n4, 1)

    # Delete atom/bond
    mol.delete_bond(n2, n4)
    mol.delete_atom(n4)

    print(mol)

.. testoutput::

    C(C)=O

An edit session is the only way to defer recalculation: it happens on ``__exit__``, and an exception
inside the block discards the journal rather than leaving a half-applied molecule behind.
``with mol:`` is the same session under a shorter name, and the two nest.

An id is allocated once and **never reused**, which is what makes it safe to hold one across an edit:

.. testcode::

    chain = MoleculeContainer()
    with chain.edit() as e:
        ids = [e.add_atom('C'), e.add_atom('C'), e.add_atom('C'), e.add_atom('O')]
        for n, m in zip(ids, ids[1:]):
            e.add_bond(n, m, 1)

    chain.delete_atom(ids[0])              # 1 is gone
    with chain.edit() as e:
        e.add_bond(ids[1], e.add_atom('N'), 1)
    chain.derive_hydrogens()

    print(chain.atom_numbers)
    svg = chain.depict(overlays=[ValueLabels({n: n for n in chain}, fmt='{:.0f}')])

.. testoutput::

    [2, 3, 4, 5]

.. figure:: images/stable-ids.svg
   :width: 190px

   The numbers are sparse and mean it: deleting 1 left 2, 3 and 4 where they were, and the nitrogen
   added afterwards is 5. A matrix row, which cannot be sparse, is ``index_of(n)``.


Merging and Splitting
---------------------

SMILES uses dots to write disconnected fragments such as counterions, solvents, or separate
molecules. ``split()`` returns the connected components of the graph. See :doc:`salts` for assigning
chemical roles to them.

.. testcode::

    from chython import smiles

    # Split disconnected components -- always a list, even for one component
    anion, cation = smiles('[Cl-].[Na+]').split()
    print(anion, cation)

    # Merge molecules (union)
    both = anion | cation
    both = anion.union(cation, remap=True)  # renumber `cation` above `anion`'s highest id

    # Extract substructure by atom numbers.  Numbers are the source's, and stereo does NOT survive.
    toluene = smiles('Cc1ccccc1')
    ring = toluene.substructure(toluene.atom_numbers[1:])

    # Copy
    copied = toluene.copy()

.. testoutput::

    [Cl-] [Na+]

``union`` with ``remap=False`` **refuses** when the two sides share an atom number, rather than
quietly merging two different atoms into one.

The first carbon in this record is carbon-13, the oxygen has formal charge −1, and the sodium is its
own component.

.. testcode::

    sodium_alkoxide = smiles('[13CH3]C[O-].[Na+]')
    print(sodium_alkoxide.isotope_of(1), sodium_alkoxide.charge_of(3), len(sodium_alkoxide.split()))

.. testoutput::

    13 -1 2

``split()`` reports the components the molecule already **has**, and a salt is often not drawn as one:
``CC(=O)O[Na]`` is a single component here, because the record drew a covalent Na-O bond and calling
that bond wrong is a chemistry judgement rather than a graph one. Run ``split_salts()`` first when it
matters:

.. testcode::

    acetate = smiles('CC(=O)O[Na]')
    print(len(acetate.split()))
    acetate.split_salts()
    print(len(acetate.split()))

.. testoutput::

    1
    2

``split_salts()`` is one of the two passes reading ``chython/chemistry/tables/salts.tsv``, beside
``decompose_salts()``, which reports the record as one featurized row per component and changes nothing.
:doc:`standardize` documents both.


Enriching from Another Record
-----------------------------

``union`` puts two substances in one container. ``enrich_from`` does the other thing: two readings of the
**same** substance, each impoverished in a different way, and one of them gets what the other knows. A
molfile has a plane and no way to spell an AND collection; a SMILES has the configuration and no plane.
The atom count does not move and no component is added -- the fields are written into this molecule's own
atoms:

.. testcode::

    from chython import mol as mol_facade

    flat = mol_facade("""
      chython

      6  5  0  0  0  0            999 V2000
        0.3572    1.0312    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        0.3572    0.2062    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        1.0717   -0.2062    0.0000 N   0  0  0  0  0  0  0  0  0  0  0  0
       -0.3572   -0.2062    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
       -0.3572   -1.0312    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
       -1.0717    0.2063    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
      1  2  1  0  0  0  0
      2  3  1  0  0  0  0
      2  4  1  0  0  0  0
      4  5  2  0  0  0  0
      4  6  1  0  0  0  0
    M  END
    """)                                          # the drawing, drawn flat

    print(flat.has_coordinates, len(flat.stereogenic_units()), flat.parity_of(2))
    print(flat.enrich_from(smiles('C[C@H](N)C(=O)O')))   # the configuration, from a string with no plane
    print(flat.has_coordinates, flat.parity_of(2))
    print([x.rule for x in flat.log])

.. testoutput::

    True 1 0
    True
    True 2
    ['enrich:parity-borrowed']

The correspondence is ``isomorphism()``, so the two sides must be the same **constitution** down to the
hydrogen counts, the kekule form and the protonation. A source that is not answers ``False`` and one
``enrich:not-the-same-constitution`` line; normalising it -- ``implicify_hydrogens``, ``kekule``/``thiele``,
``neutralize`` -- is the caller's job before the call.

``stereo=`` and ``layout=`` say who wins where the two disagree. This molecule is the chemistry base, so
it wins by default:

=================== ==============================================================================
``stereo=``         at a site both sides state
=================== ==============================================================================
``'keep'``          this molecule's configuration stands; the disagreement is logged
``'override'``      the source's configuration is written
``'clear'``         the site is left **unset**, parity and collection both -- two files that
                    disagree about a centre do not establish one, and asserting either invents
                    a fact
=================== ==============================================================================

``layout='keep'`` takes the source's plane only where this molecule has none; ``'override'`` always takes
it. A wedge is a statement about a drawing, so whenever the plane changes this molecule's wedges are
**dropped** rather than carried onto a layout they were not drawn against -- nothing is lost, a writer
deriving a wedge from a parity where none is stored.

A collection is taken all-or-nothing and **renumbered**: two files numbering their ``&1`` differently must
not have their racemates merged. On a symmetric constitution several isomorphisms exist and they carry
stereo differently; where the orbits leave the choice open the site is refused and logged rather than
guessed. Everything lands on ``molecule.log`` at stage ``enrich``, so rates are log analysis rather than a
return shape -- the return value answers only *did anything come across*.


Stereochemistry
---------------

Inspecting
~~~~~~~~~~

A **stereo unit** is one record describing one place a configuration could live, whatever its kind.
One accessor covers every kind; there is no dict per kind of centre.

.. testcode::

    mol = smiles('C/C=C/C')  # trans-2-butene

    mol.stereo_units()       # every place that COULD carry a configuration
    mol.stereogenic_units()  # the subset that really can hold two configurations

    mol.chiral_atoms()       # {id: unit} for the ATOM kinds: tetrahedral centres, allene axes
    mol.chiral_bonds()       # {(n, m): unit} for the BOND kinds: cis/trans, atropisomers

    unit = mol.chiral_bonds()[(2, 3)]
    print(unit['kind'], unit['parity'], unit['refs'], unit['stereogenic'])

.. testoutput::

    1 1 (1, None, 4, None) True

A unit is a dict ``{kind, parity, n_refs, anchor, refs, unnamed_mask, stereogenic}``. ``anchor`` is the
atom the parity is stored against; ``refs`` is a 4-tuple naming the anchor's directions, and it is the
**order the parity is stated in**. ``parity`` is 0 unset, 1 even, 2 odd -- so "which centres are
configured" is a filter on this list and not a second accessor:

.. testcode::

    [u for u in mol.stereogenic_units() if u['parity']]        # configured
    [u for u in mol.stereogenic_units() if not u['parity']]    # stereogenic but unsigned

A lone pair is a direction with no atom of its own, so a pyramidal atom with three substituents and a
pair is a tetrahedral unit. An N-H or P(III)-H inverts through its hydrogen and is never a centre; at a
double bond the same N-H is an ordinary cis/trans direction.

=================  ===================================================================================
Pyramidal atom     A centre when
=================  ===================================================================================
S, Se, Te          a pair is left: sulfoxide, selenoxide, sulfonium, sulfilimine -- not a sulfone
P, As, Sb          a pair is left: phosphine, arsine -- a phosphine oxide is a centre by its four bonds
N                  at a short-bridged bridgehead or in an oxaziridine only: quinuclidine, Tröger's base --
                   never an amine, an aziridine's included
=================  ===================================================================================

.. testcode::

    pamp = smiles('COc1ccccc1[P@](C)c1ccccc1')
    print(pamp.is_chiral(9), pamp == smiles('COc1ccccc1[P@@](C)c1ccccc1'))
    print(smiles('ClN1CC1C').is_chiral(2), smiles('CCN(C)CCC').is_chiral(3))

.. testoutput::

    True False
    False False

A candidate on a double bond an **alternating cycle** can move is never stereogenic: another Kekule form
of the same compound writes that bond single, so a configuration there would be the drawing's and not the
compound's. Cyclooctatetraene's four ring bonds are all candidates and none of them holds a geometry;
``standardize_kekule()`` is what picks between the two alternations (:doc:`standardize`). The cycle is
walked wherever it runs, so it may be a fused perimeter rather than a ring — which is how both drawings of
dibenzo[a,e]cyclooctatetraene come out with no geometry on their eight-ring.

.. testcode::

    cot = smiles('C1=CC=CC=CC=C1')
    print(len(cot.chiral_bonds()), len([u for u in cot.stereo_units() if u['kind'] == 1]))

.. testoutput::

    0 4

``chiral_atoms()`` answers RDKit's ``FindPotentialStereo`` question -- every site whose configuration
this record's identity depends on, labelled or not. The labelled ones are **not** subtracted; for the
sites still needing a sign, filter on the parity.

One per-atom question, three whole-molecule ones, and the CIP descriptors:

.. testcode::

    chiral = smiles('C[C@H](O)F')

    chiral.is_chiral(2)         # does atom 2 anchor a stereogenic unit?  Labelled or not.
    chiral.is_asymmetric()      # is the automorphism group trivial?
    chiral.has_stereo_groups    # any enhanced-stereo collection present, ABS included
    chiral.stereo_groups()      # {(kind, group): [member, ...]} -- a centre is an id, an axis a pair
    chiral.stereo_truncated     # True when the symmetry search ran out of budget, so the
                                # stereogenic sets above are an over-approximation
    chiral.identity_approximate # True when a block of enhanced-stereo labels exceeds the labelling
                                # search, so one meaning can have two identities

    # the axis-only view of the same collections (double bonds, allenes, atropisomer axes):
    chiral.has_bond_stereo_groups            # True when any collection has an axis member
    chiral.stereo_group_of((2, 3))           # (kind, group) for that axis, or (0, 0) if unset
    chiral.bond_stereo_groups()              # {(kind, group): [(n, m), ...]}
    chiral.canonical_bond_stereo_groups()    # same dict with canonical group ids
    chiral.canonical_bond_stereo_group_ambiguities()  # tuple of (kind, id) keys that may permute
    chiral.stereo_group_anchor_of((2, 3))    # anchor atom id -- what an atom-only format names

    chiral.assign_cip()         # True if at least one tetrahedral R, S, r or s was computed
    chiral.atom_cips()          # {id: descriptor} including any stored input annotations
    chiral.bond_cips()          # bond descriptors supplied by the input
    chiral.cip_log              # what an edit dropped, and why

    # the sites still needing a sign
    [n for n in chiral.chiral_atoms() if chiral.parity_of(n) == 0]

``assign_cip()`` computes tetrahedral descriptors for the **drawn configuration**. A single
letter at an AND member describes the stored phase. The group still includes the opposite
phase. Run ``canonicalize_stereo_groups()`` first to label the canonical drawing.

.. testcode::

    ribo = smiles('C[C@H](O)[C@H](O)[C@H](O)C')
    xylo = smiles('C[C@H](O)[C@@H](O)[C@H](O)C')
    for triol in (ribo, xylo):
        triol.assign_cip()
        print(triol.atom_cips())

.. testoutput::

    {2: 'S', 4: 's', 6: 'R'}
    {2: 'S', 4: 'r', 6: 'R'}

The ranking uses atomic number, the distance of a duplicated atom from the root and isotope
mass (CIP rules 1a, 1b and 2). Each rule runs over the whole ligand digraph before the next
can decide a tie. For a mancude ring the duplicate carries the mean atomic number of the
possible double-bond partners (IUPAC 2013 P-92.1.4.4). At C2 of pyridin-2-yl that mean is
``(7 + 6) / 2`` in the aromatic form and either Kekulé form. The calculation leaves the bonds
unchanged.

For constitutionally tied ligands Chython takes account of double-bond geometry and computes
auxiliary descriptors along each path through the digraph. The same atom reached in opposite
directions around a ring can have different auxiliary descriptors. Rules 4 and 5 compare
stereogenic units, like and unlike descriptor pairs, and opposite configurations. Rule 6
can resolve remaining ties by choosing a reference atom. The choice must give the same
answer for every eligible reference. Only the final tetrahedral descriptors are written.
See :doc:`stereo` for the effect of reflection on ``R/S`` and ``r/s``.

An open site can make a neighbour's descriptor ambiguous. In the example below, the two
configurations of atom 8 would give atom 6 different descriptors. Its own sign stays in the
molecule.

.. testcode::

    partial = smiles('C[C@H](O)[C@H](O)[C@H](O)C(O)[C@H](O)C')
    partial.assign_cip()
    assert partial.parity_of(6) and not partial.parity_of(8)
    print(partial.atom_cips(), [r.rule for r in partial.log.by_stage('cip')])

.. testoutput::

    {2: 'S', 4: 'S', 10: 'R'} ['cip:undecided', 'cip:assigned']

Unresolved ties, unknown hydrogen counts and unsupported bonds can prevent assignment.
Ranking a site has a budget of 100,000 steps, including digraph expansion, comparisons and
checks of possible configurations. A ring system with no usable Kekulé form or more than
4,096 forms can also prevent ranking. Inspect ``log.by_stage('cip')`` for the outcome.

=============================================  ==========================================================
Rule                                           When
=============================================  ==========================================================
``cip:assigned`` (``INFO``)                    Number of descriptors computed in this run
``cip:undecided`` (``REFUSED``)                A configured site could not be ranked
``cip:disagreed`` (``REPAIRED``)               The computed descriptor replaced a different one
``cip:dropped`` (``LOST``)                     A tetrahedral descriptor lost its configuration or
                                               the new ranking could not support it
=============================================  ==========================================================

Reassignment always starts from the molecule's constitution and parities. A descriptor supplied
by the input does not influence ranking.

.. testcode::

    stated = smiles('[C@H](F)(Cl)Br')
    stated.set_atom_cip(1, 'R')
    print(stated.assign_cip(), stated.atom_cips())
    print([(r.rule, r.severity) for r in stated.log.by_stage('cip')])

.. testoutput::

    True {1: 'S'}
    [('cip:disagreed', 'repaired'), ('cip:assigned', 'info')]

Run ``assign_cip()`` again after editing a parity or an isotope. If a signed tetrahedral site
loses its stereogenicity, reassignment removes its letter, including one read from a file.
For example, the middle carbon below keeps its sign but the two arms become identical.

.. testcode::

    ribo.set_parity(6, 3 - ribo.parity_of(6))
    ribo.assign_cip()
    assert ribo.parity_of(4)
    print(ribo.atom_cips())

.. testoutput::

    {2: 'S', 6: 'S'}

If a sign is cleared altogether, reassignment removes the previously computed letter on the
same molecule or a ``copy()``. A file stores only the descriptors. Reading a file or calling
``set_atom_cip()`` makes the letter an input annotation. Annotations on unsigned sites and
bond or axial descriptors survive reassignment.

``set_bond_stereo_group(n, m, kind, group)`` is the edit-session setter — ``kind`` is 1 ABS, 2 OR,
3 AND; ``group`` is 1..63 for OR and AND, 0 for ABS.  ``kind`` 0 clears a bond's group and ignores
``group``.  The canonical methods renumber stored ids to a stable order; where
``canonical_bond_stereo_group_ambiguities()`` is non-empty the renumbering may be arbitrary — read it
before hashing.  ``set_stereo_group`` takes either spelling -- a bare atom id or an owner pair --
and ``set_bond_stereo_group`` is the pair spelling under its own name.
For the three kinds, the one id namespace, and the per-format encoding table, see :doc:`stereo`.

.. testcode::

    diene = smiles('OC(=O)/C=C/C=C/C(=O)O')
    pairs = [(b.n, b.m) for b in diene.bonds()
             if b.order == 2 and diene.atom(b.n).atomic_symbol == 'C'
             and diene.atom(b.m).atomic_symbol == 'C']
    with diene.edit() as e:
        for n, m in pairs:
            e.set_bond_stereo_group(n, m, 3, 1)
    print(len(diene.canonical_bond_stereo_groups()[(3, 1)]))

.. testoutput::

    2


Setting
~~~~~~~

Writing a configuration is a write and a check, never one call that judges inside the setter: the unit
publishes its ``refs`` order, ``set_parity`` writes a sign in that order, and ``validate_stereo()``
asks afterwards which signs the constitution can justify.

.. testcode::

    mol = smiles('CC(O)F')
    unit, = mol.stereogenic_units()
    print(unit['anchor'], unit['refs'])

    # 1 = even, 2 = odd, 0 = unset, stated in the unit's own `refs` order
    mol.set_parity(unit['anchor'], 2)
    print(mol.parity_of(unit['anchor']), mol.stereo_of(unit['anchor']))

.. testoutput::

    2 (1, 3, 4, None)
    2 True

.. testcode::

    svg = mol.depict(overlays=[ValueLabels({n: n for n in mol}, fmt='{:.0f}')])

.. figure:: images/stereo-refs.svg
   :width: 130px

   The ids ``refs`` names, on the molecule the sign was just written to: ``(1, 3, 4, None)`` is methyl,
   hydroxyl, fluorine and then the implicit hydrogen, which has no id to name. The wedge is the
   depictor reading parity 2 back -- nothing stored one.

``set_stereo(n, True/False)`` is the boolean spelling of the same write -- ``True`` is parity 2,
``False`` is parity 1 -- and cannot express "unset". Prefer ``set_parity``.

To state a parity in **your own** order rather than the unit's, ``translate_stereo`` converts between
the two:

.. testcode::

    # what is the stored parity, read in the order I care about?
    mol.translate_stereo(unit['anchor'], (3, 1, 4, None))

A parity is accepted into the arena unconditionally, because the centre that justifies it need not
exist yet while a molecule is being built. The question is asked once, on a finished molecule:

.. testcode::

    dropped = mol.validate_stereo()   # the signs it could not justify -- and they are cleared
    print(dropped)

    mol.clean_stereo()                # wipe EVERY kind of stereo state, unconditionally

.. testoutput::

    []

``clean_stereo()`` judges nothing: it drops the parities, the wedges, the ABS/AND/OR memberships and the
stored CIP descriptors, and reports what went as a dict keyed by kind -- one key per kind and a key absent
where that kind was empty, so ``{}`` means the molecule had no stereo at all. Coordinates are not stereo
and survive; ``clean2d()`` is the call that drops a layout.

``clean_stereo_groups()`` is the **narrow half**: every membership goes, atom and axis, and the parities,
the wedges and the descriptors stay. That direction is the safe one -- a membership is not a configuration,
while an AND group left holding no parity would name a configuration that no longer exists, which is why
``clean_stereo()`` drops both together. It is the call for a caller building a stereo level, or dropping a
partition a reader promoted from a label (:doc:`stereo`):

.. testcode::

    from chython import STEREO_AND

    diol = smiles('C[C@H](O)[C@@H](O)C')
    centres = [a.n for a in diol.atoms() if a.parity]
    with diol.edit() as e:
        for n in centres:
            e.set_stereo_group(n, STEREO_AND, 1)

    print(diol.clean_stereo_groups())
    print(diol.stereo_groups(), [diol.parity_of(n) for n in centres])
    print(diol.clean_stereo_groups())          # an empty report is a pure read

.. testoutput::

    {'stereo_groups': {(3, 1): [2, 4]}}
    {} [2, 1]
    {}

Wedges are a drawing, so they are written as one -- narrow end first, and the code says which way the
bond leaves the plane:

.. testcode::

    wedged = smiles('C[C@H](O)F')
    wedged.clean2d()
    wedged.set_wedge(2, 3, 1)     # 0 none, 1 up, 2 down, 3 either

    wedged.wedge_of(2, 3)         # the DIRECTIONAL read: is there a wedge pointing this way
    wedged.wedge_between(2, 3)    # (narrow_id, code), or None -- direction-agnostic
    print(wedged.wedges())

.. testoutput::

    [(2, 3, 1)]


Hashing and Comparison
-----------------------

SMILES describes a graph by walking it, so two traversals can describe the same structure. Chython
computes ``__eq__`` and ``__hash__`` from the **canonical form** of the stored structure, including
its stereochemistry. Traversal order, atom map numbers, and coordinates are independent of the
comparison. See :doc:`stereo` for how unspecified configurations and enhanced stereo groups affect
identity.

For atom correspondence between records with the same constitution, use ``mol.isomorphism(other)``.
It ignores stereo and returns ``{self_atom_id: other_atom_id}`` or ``None`` when the stored atom
properties or bond orders differ. ``mol.canonical_order(seed=None)`` returns a stereo-aware
``{atom_id: zero_based_position}`` permutation. ``mol.automorphism_orbits(seed=None)`` groups atoms
that can be exchanged by a symmetry, using dense one-based orbit numbers. The orbit numbers label
groups within that result. A ``seed`` dictionary of labels can constrain both operations. An exact
search that exhausts its budget raises ``AutomorphismBudgetExceeded``.

.. testcode::

    mol1 = smiles('CCO')
    mol2 = smiles('OCC')
    mol1.set_map_number(1, 7)

    print(mol1 == mol2, hash(mol1) == hash(mol2))
    print(mol1 == smiles('COC'))  # same formula, different connectivity
    assert mol1.isomorphism(mol2)[1] == 3  # first carbon in CCO is last in OCC

    # Use in sets and dicts
    unique = {smiles('CCO'), smiles('OCC'), smiles('c1ccccc1')}
    print(len(unique))

.. testoutput::

    True True
    False
    2

``chython.identity_memo()`` is a context manager for a batch of comparisons, hashes, or SMILES
writes. It reuses identity work on equal stored buffers and releases the cache on exit.

Because they answer for what is *stored*, on their own they mean "same drawing" and not "same
compound". ``canonicalize()`` is the pass that closes the gap, and it is the pass to run before
deduplicating a corpus:

.. testcode::

    aromatic, kekule = smiles('c1ccccc1O'), smiles('C1=CC=CC=C1O')
    print(aromatic == kekule)

    aromatic.canonicalize()
    kekule.canonicalize()
    print(aromatic == kekule)

.. testoutput::

    False
    True

``canonical_bytes`` is the identity itself -- equal bytes mean the same compound -- and it is what the
hash is built from:

.. testcode::

    identity = mol1.canonical_bytes

``bytes(mol)`` is **not** that. It is ``to_bytes()``: the arena's persistent prefix, lossless and
readable back. The lossy record has its own call, ``pack()``:

.. testcode::

    raw = bytes(mol1)                        # == mol1.to_bytes(), lossless
    back = MoleculeContainer.from_bytes(raw)
    print(back == mol1)

.. testoutput::

    True

Lossless is of this build's own arena. A buffer written by a build whose arena states a field this one
does not model still loads -- nothing is refused -- and what was narrowed goes on
``mol.log.by_stage('read')`` as ``LOST``:

=============================================  ==========================================================
Rule                                           When
=============================================  ==========================================================
``container:conformer-narrowed``               the buffer's conformer records carry three words this
                                               build does not model; each model keeps its coordinates
                                               and the number the file gave it
``container:bond-group-bits-dropped``          bonds set a reserved half-edge flag; a stereo group is
                                               stored at its unit's anchor (:doc:`stereo`), so those
                                               bits are ignored
=============================================  ==========================================================

**Warning**: avoid modifying a molecule (standardize, aromatize, add or remove atoms) after placing it
in a set or a dict. Every edit changes the canonical form, so the hash changes and the lookup breaks.
