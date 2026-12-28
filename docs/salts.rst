Salts
=====

For a hydrate, a solvate or a salt, start with ``mol.decompose_salts()``. It returns a
``SaltComposition`` with a row for each component, the roles of those components, and tags describing
the record. The analysis leaves the molecule and its log untouched.

================================ ============================================================= =====================
Call                             Purpose                                                       Returns
================================ ============================================================= =====================
``mol.split_salts()``            Cut ionic bonds and move charges in place                      ``bool``
``r = mol.decompose_salts()``    Identify the components on a normalized copy                  ``SaltComposition``
``r.without_stabilizers()``      Copy the drawing and remove whole stabilizer components       ``MoleculeContainer``
``r.compose(rows)``              Combine selected normalized components                        ``MoleculeContainer``
================================ ============================================================= =====================

For example, drying an ammonium chloride hydrate preserves the original ions. The normalized
components give the same comparison key for both protonation states.

.. testcode::

    from chython import smiles, component_key, DEFAULT_STABILIZER_CLASSES, SOLVENT_CLASSES

    mol = smiles('[NH4+].[Cl-].O')
    r = mol.decompose_salts()
    print(r.without_stabilizers(), r.equivalents_by_species())
    print(r.compose(r.parents))

.. testoutput::

    [NH4+].[Cl-] {'salts:water': 1}
    N.Cl

The salt-charge stage of :doc:`standardize` handles missing charges separately.


The Table
---------

``chython/chemistry/tables/salts.tsv`` contains atom rules and whole species. The ``match`` column
specifies how to recognize a row. The ``klass`` column groups rows by chemical function.

========= ======== ====================================================================================
``match`` pattern  recognized by
========= ======== ====================================================================================
``embed`` SMARTS   embedding; the ``:1`` atom is the one the row is about
``whole`` SMILES   canonical-key equality against the whole component
========= ======== ====================================================================================

Four classes are about an atom and the other fourteen name a species:

=================== ======================================================================================
group               classes
=================== ======================================================================================
atom rows           ``metal_cation``, ``charge_acceptor``, ``protic_acid``, ``metal_protic``
acids               ``mineral_acid``, ``sulfonic_acid``, ``short_carboxylic_acid``, ``carboxylic_acid``,
                    ``aromatic_acid``, ``fatty_acid``
bases               ``amine_base``, ``amino_acid``
solvents            ``water``, ``alcohol``, ``hydrocarbon``, ``halo_solvent``, ``aprotic_solvent``
cations             ``quaternary_ammonium``
=================== ======================================================================================

``SALT_CLASSES`` and ``SALT_MATCHES`` list the vocabulary. Several tuples are available from
``chython`` and ``chython.chemistry`` for selecting and reporting components.

* ``ACID_CLASSES`` and ``BASE_CLASSES`` contain the acid and base groups above.
* ``SOLVENT_CLASSES`` contains the four organic solvent classes. ``SOLVATE_CLASSES`` also includes water.
* ``CATION_CLASSES`` groups ``metal_cation``, ``amine_base`` and ``quaternary_ammonium`` for reports
  that count neutralized amines with cations. Use ``row.charge`` for the actual charge.

The mineral acids include boric, hydrocyanic, sulfamic, sulfurous and phosphorous acids.
Phosphorous acid has entries for both ``OP(O)O`` and the ``O=[PH](O)O`` form produced by
``standardize()``. Trichloroacetic acid belongs to ``short_carboxylic_acid``.

``metal_protic`` is the one class neither pass on this page reads. Water and an alcohol are sites only for
a free s-block metal — the :doc:`standardize` stage's question and nobody else's — so ``decompose_salts()``
still reads ``CCN.CCO`` as a solvate, a hydrate stays droppable, and neither is an ``acid_salt``. Sulfur is
an acid site: a thiol, a thiophenol, a thioacid and a xanthic acid each have a ``protic_acid`` row, so an
amine beside one is the ``acid_salt`` it is on the shelf.

The acid, base and solvent classes are the **formers** — the species a salt is *made with*, which is the
word the tags below use. ``quaternary_ammonium`` and ``metal_cation`` are not: they are the cation half of
a pair rather than something added to it.

A species row is compared by the canonical SMILES with stereo disabled, because a row names a
**constitution**: whether the tartrate is L, D or meso does not change that it is the counterion. And a
**conjugate is not a row** — the probe below neutralizes before it matches, so ``[Cl-]`` is ``Cl`` and
``CC([O-])=O`` is acetic acid by the time the key is taken. Only a species that cannot be neutral gets a
row of its own: ``salts:choline`` is a ``quaternary_ammonium`` and has nowhere to put the charge.

One more consequence of ``klass`` being the selector: **a species that is both solvent and base is
tabulated as the base.** ``salts:pyridine`` is an ``amine_base``, because as a solvent class it would
read pyridine hydrochloride as hydrochloric acid, while as a base that record answers with both
components as candidate parents — which a caller can reject.


Splitting the Ionic Bond
------------------------

``split_salts()`` cuts a metal–heteroatom bond and moves the charge onto the two ends. The atom count
does not change, and all 93 metals the core's ``[M]`` accepts are in scope:

.. testcode::

    mol = smiles('CC(=O)O[Na]')
    print(mol.split_salts(), mol)

.. testoutput::

    True C(C)([O-])=O.[Na+]

``mol.split_salts(*, keep=())`` accepts salt-table row IDs, classes, or element symbols in ``keep``.
For example, ``keep=('Na',)`` exempts sodium from cutting. ``chython.split_salts(mol, keep=...)``
runs the same pass. The return value is ``True`` if a bond was cut.

The test is **all-or-nothing per cation atom**, which is what makes generality over 93 metals safe: a
dative bond, a neighbour that matches no acceptor row, an untabulated resulting charge or an implicit
hydrogen on the cation refuses the whole atom and logs why. Cisplatin, ferrocene and the metal carbonyls
therefore come back intact rather than half-split. A dative bond is the *exemption* signal and never the
trigger — ``standardize()`` installs it to record coordination that must be preserved:

.. testcode::

    mol = smiles('N[Pt](N)(Cl)Cl')
    print(mol.split_salts(), mol)
    print(mol.log.refused()[0].rule)

.. testoutput::

    False N[Pt](Cl)(N)Cl
    salts:metal

**A drawn metal–oxygen bond states the alkoxide**, so ``salts:alkoxide`` reads the saturated case the
carboxylate and phenolate rows do not cover. Silicon and boron are outside ``[M]``, which is why a silyl
ether and a borate ester are not salts:

.. testcode::

    for s in ('CCO[Na]', 'CC(C)(C)O[K]', 'CCS[K]', 'C[Si](C)(C)O[Na]', 'CCO[Si](C)(C)C', 'CCOCC'):
        mol = smiles(s)
        print(mol.split_salts(), mol)

.. testoutput::

    True C(C)[O-].[Na+]
    True C(C)([O-])(C)C.[K+]
    True C(C)[S-].[K+]
    True C[Si]([O-])(C)C.[Na+]
    False C(C)O[Si](C)(C)C
    False C(C)OCC

That is a different question from ``CCO.[Na]``, where nothing is drawn between the two components: there
the :doc:`standardize` stage decides, and it decides on the metal.


Reading the Record
------------------

``mol.decompose_salts(*, classes=DEFAULT_STABILIZER_CLASSES, max_atoms=None, discardable=())``
returns a ``SaltComposition``. The same arguments are available on ``chython.decompose_salts``
after the molecule argument. The `Roles`_ section describes how these options affect eligibility.

The analysis folds explicit hydrogens, splits salts, neutralizes and aromatizes a copy. These four
ways of writing sodium acetate report the same components in the same roles.

.. testcode::

    for s in ['CC(=O)O[Na]', 'CC(=O)[O-].[Na+]', 'CC(=O)O.[Na+]', 'CC(=O)O.[Na]']:
        r = smiles(s).decompose_salts()
        print(len(r.parents), [row.is_lone_metal for row in r.parents].count(True), r.stabilizers)

.. testoutput::

    2 1 ()
    2 1 ()
    2 1 ()
    2 1 ()

The four examples agree on molecule, species, class and role. The probe records each component's
charge after splitting ionic bonds and before neutralization. A covalent sodium acetate therefore
reports charges of −1 and +1, while ``r.drawing`` still holds the original metal–oxygen bond.


The row
~~~~~~~

Each component is one ``ComponentRow``:

===================== =======================================================================
field                 is
===================== =======================================================================
``atoms``             original atom IDs, excluding hydrogens folded into implicit counts
``molecule``          the **normalized** component
``key``               the normalized species key, including for unlisted components
``species``           the row id it matched, ``salts:water``, or ``None``
``klass``             that row's class, or ``None``
``equivalents``       how many rows share this canonical key **and** this role
``heavy_atoms``       number of non-hydrogen atoms, excluding deuterium and tritium
``carbon_count``      count
``ring_count``        count
``charge``            the charge after splitting, before neutralization
``residual_charge``   the charge left after ``neutralize(keep_charge=False)``
``is_lone_metal``     the component is one metal atom, whatever its charge
``is_organometallic`` a carbon bonded to a metal, or to boron
``is_metal_complex``  a metal still bonded after splitting ionic bonds, including coordination
``is_ammonia``        ammonia or ammonium, including isotope-labelled forms
``role``              ``'parent'`` or ``'stabilizer'``
===================== =======================================================================

.. testcode::

    r = smiles('CC(=O)Oc1ccccc1C(=O)O.O').decompose_salts()     # aspirin monohydrate
    for row in r.components:
        print(row.role, row.species, row.klass, row.heavy_atoms, row.carbon_count, row.ring_count)

.. testoutput::

    parent None None 13 9 1
    stabilizer salts:water water 1 0 0

**One drawn component can yield two rows**. The probe splits the ionic bond first. Both rows refer
to atom IDs in the original drawing.

.. testcode::

    mol = smiles('CC(=O)O[Na]')                                 # one component as drawn
    print(len(mol.split()), [(row.atoms, str(row.molecule)) for row in mol.decompose_salts().components])

.. testoutput::

    1 [((1, 2, 3, 4), 'C(C)(=O)O'), ((5,), '[Na+]')]

``is_lone_metal`` is **charge-blind**, and that is load-bearing: a neutral ``[Na]`` has residual charge 0,
so keyed on charge it would read as droppable and sodium metal would be stripped off an acid.
``equivalents`` counts key **and** role, so a chloride on counter-ion duty and a free HCl copy in the same
record each count only their own kind:

.. testcode::

    r = smiles('C[N+](C)(C)C.[Cl-].Cl').decompose_salts()
    for row in r.components:
        print(row.role, row.species, row.equivalents, row.charge, row.residual_charge)
    print(r.equivalents_by_species())

.. testoutput::

    parent salts:hcl 1 -1 0
    stabilizer salts:hcl 1 0 0
    parent None 1 1 1
    {'salts:hcl': 1}

``equivalents_by_species()`` counts only **stabilizer** rows. Use ``classes=`` to restrict the count
and ``include_untabulated=True`` to count unlisted stabilizers under their normalized keys.


Roles
~~~~~

``components`` splits into ``parents`` and ``stabilizers``. By default, water, mineral acids, sulfonic
acids and C1–C2 carboxylic acids are eligible stabilizers. The following components stay as parents
even if selected.

* Components with residual charge after ``neutralize(keep_charge=False)`` and their counter-ions
* Lone metals, bonded metal complexes and organometallics
* Ammonia and the acids paired with it

.. testcode::

    r = smiles('CC(=O)Oc1ccccc1C(=O)O.O').decompose_salts()     # aspirin monohydrate
    print([str(row.molecule) for row in r.parents], r.equivalents_by_species())
    print([str(row.molecule) for row in smiles('CC(=O)O.O').decompose_salts().parents])
    print([str(row.molecule) for row in smiles('C[N+](C)(C)C.[Cl-]').decompose_salts().parents])

.. testoutput::

    ['O=C(Oc1c(C(O)=O)cccc1)C'] {'salts:water': 1}
    ['C(C)(=O)O', 'O']
    ['Cl', 'C[N+](C)(C)C']

If the selection would leave only lone metals, ammonia, recognized solvents or nothing at all,
every component becomes a parent and the record gets the ``stabilizer_only`` tag. This keeps
acetic acid monohydrate whole. The chloride in the third example stays on counter-ion duty.

Three keywords widen or narrow what may leave, and nothing else does:

================ ==================================================================================
keyword          is
================ ==================================================================================
``classes``      which ``klass`` values may be a stabilizer
``max_atoms``    heavy-atom ceiling on a stabilizer; ``None`` is no ceiling
``discardable``  single-component SMILES, species row IDs or additional class names
================ ==================================================================================

.. testcode::

    salt = smiles('CCN.OC(=O)c1ccccc1')                         # ethylamine benzoate
    print([str(row.molecule) for row in salt.decompose_salts().parents])
    print([str(row.molecule) for row in
           salt.decompose_salts(classes=DEFAULT_STABILIZER_CLASSES + ('aromatic_acid',)).parents])
    print([str(row.molecule) for row in
           smiles('CC(=O)Oc1ccccc1C(=O)O.O').decompose_salts(max_atoms=0).parents])

.. testoutput::

    ['c1(ccccc1)C(=O)O', 'C(C)N']
    ['C(C)N']
    ['O=C(Oc1c(C(O)=O)cccc1)C', 'O']

A benzoate is tabulated, classified and a parent by default: which of an amine and an aromatic acid is
the compound is a question about a collection, so widening it is the caller's decision and never the
pass's.

**SMILES in** ``discardable`` **can use any atom order.** ``component_key()`` accepts a molecule
or SMILES and applies the same normalization as the probe. The resulting canonical SMILES excludes
stereo, atom maps and the CXSMILES tail. Isotope labels remain significant. Invalid selectors,
unknown species IDs and SMILES that give multiple components after splitting raise ``ValueError``.

.. testcode::

    r = smiles('CCN.CCCO.C(O)CC').decompose_salts(discardable=('CCCO',))
    print(component_key('CCCO'), component_key(smiles('[Cl-]')))
    print(r.equivalents_by_species(include_untabulated=True))

.. testoutput::

    C(O)CC Cl
    {'C(O)CC': 2}

**A widening needs no caller-side pre-check.** A registry that treats solvent of crystallization as
packaging rather than substance widens by the four solvent classes, and needs no "is this record nothing
but solvent?" test in front of it:

.. testcode::

    wide = DEFAULT_STABILIZER_CLASSES + SOLVENT_CLASSES
    for s in ['CC(=O)Oc1ccccc1C(=O)O.Cc1ccccc1', 'CC(=O)Oc1ccccc1C(=O)O.CS(C)=O.CCO',
              'Cc1ccccc1', 'CCO.O']:
        r = smiles(s).decompose_salts(classes=wide)
        print([str(row.molecule) for row in r.parents], sorted(r.tags))

.. testoutput::

    ['O=C(Oc1c(C(O)=O)cccc1)C'] ['acid_salt', 'solvate']
    ['O=C(Oc1c(C(O)=O)cccc1)C'] ['acid_salt', 'competing_formers', 'solvate']
    ['c1c(C)cccc1'] ['single', 'stabilizer_only']
    ['C(C)O', 'O'] ['competing_formers', 'hydrate', 'solvate', 'stabilizer_only']

The last two lines are the one guard again: a solvent name in a reagent field is a compound to whoever
wrote it, so a record left with no parent promotes every component back and says so with
``stabilizer_only``. The widening cannot empty a record, however wide it is.


Counter-ion duty
~~~~~~~~~~~~~~~~

The following rules protect counter-ions that would otherwise be eligible stabilizers.

**An intrinsic charge keeps its counter-ion.** A component whose residual charge is zero but whose drawn
charge opposes the record's intrinsic charge stays, up to that many equivalents of it. Residual charge
alone would let a chloride leave a quaternary ammonium; charge balance alone would take the water off a
sodium sulfonate monohydrate together with the sulfonate. That is the ``C[N+](C)(C)C.[Cl-]`` line above:
the record's intrinsic charge is ``+1``, the chloride is drawn ``-1``, so it stays and the pair is an
``ion_pair``.

**A lone metal that lacks its anion** puts every anion and every neutral acid in the record on that duty,
all of them and with no budget: the missing charge is the one quantity the record does not state, so there
is nothing to count equivalents against. The metal lacks it two ways — drawn neutral it states no charge
at all, and in a record whose drawn charges do not balance, in either direction, it carries one the
drawing does not account for. The second way is why the answer does not turn on whether ``standardize()``
ran first: ``[Mg+]`` beside two acetates is a magnesium the salt-charge stage itself calls under-charged.
Water is on no duty, being neither an anion nor an acidic site, so the hydrate below still loses its
water; and a balanced sodium chloride puts nothing on duty at all, so the acetic acid beside it is a
stabilizer:

.. testcode::

    for s in ['Cl.[Na].CCBr', 'CC(=O)O.[Na+].CCBr', 'CC(=O)[O-].CC(=O)[O-].[Mg+].CCBr',
              'CC(=O)O.[Na].O.CCBr', '[Na+].[Cl-].CC(=O)O.CCBr']:
        r = smiles(s).decompose_salts()
        print([str(row.molecule) for row in r.parents], r.equivalents_by_species())

.. testoutput::

    ['[Na]', 'Cl', 'C(C)Br'] {}
    ['C(C)(=O)O', 'C(C)Br', '[Na+]'] {}
    ['C(C)(=O)O', 'C(C)(=O)O', 'C(C)Br', '[Mg+]'] {}
    ['C(C)(=O)O', '[Na]', 'C(C)Br'] {'salts:water': 1}
    ['Cl', 'C(C)Br', '[Na+]'] {'salts:acetic': 1}

**Ammonia keeps its acid.** Neutralization turns ``[NH4+].[Cl-]`` into ``N.Cl``. In both spellings
the chloride belongs to the salt. The probe looks for anions and neutral acids, including acidic
sites on unlisted molecules. It excludes solvent classes and ions already balancing another
charge. Water can leave an ammonium salt. Ammonia alone in water stays whole. A drawn hydroxide
or alkoxide stays with ammonium even if its normalized key names a solvent.

.. testcode::

    for s in ('N.Cl.O', '[NH4+].CC(=O)[O-].O', 'N.O', 'CCN.Cl.O'):
        r = smiles(s).decompose_salts()
        print('ammonium_salt' in r.tags, r.without_stabilizers())

.. testoutput::

    True N.Cl
    True C(C)([O-])=O.[NH4+]
    False N.O
    False C(C)N


Tags
~~~~

``tags`` contains every applicable description. Some tags, including ``ambiguous_salt`` and
``stabilizer_only``, depend on which components are eligible for removal.

===================== =========================================================================
tag                   the record
===================== =========================================================================
``single``            has one component
``mixture``           has several parents, none a former, a lone metal or on duty
``hydrate``           has more than one component, one of them water drawn uncharged
``solvate``           has more than one component, one of them an uncharged non-water solvent
``acid_salt``         holds an acid or an acidic site beside a component that is not a lone metal
``base_salt``         holds a tabulated base beside an acidic site
``metal_salt``        pairs a lone-metal parent with an anion or a neutral acid
``metal_complex``     contains a metal with a bond remaining after ``split_salts()``
``ammonium_salt``     contains ammonia or ammonium paired with an acid or anion
``ambiguous_salt``    has competing assignments for an acid, solvent or ammonium counter-ion
``elemental_metal``   holds a lone metal drawn neutral with nothing to pair with
``ion_pair``          has a parent still charged after neutralization: the charge is intrinsic
``competing_formers`` names more than one former species
``charge_unbalanced`` has drawn charges that do not sum to zero
``charges_undrawn``   draws a lone metal neutral beside its anion: the salt-charge stage repairs it
``stabilizer_only``   holds nothing that is a compound in its own right, so every component is a parent
===================== =========================================================================

.. testcode::

    for s in ['O', '[Na]', 'CCN.Cl', 'CCN(CC)CC.Cl', 'CC(=O)O[Na]', 'CC(=O)O.[Na]', 'CCBr.CCO',
              'CCBr.CCI', 'C[N+](C)(C)C.[Cl-]', '[Na+].[Cl-].[Cl-].CCBr', '[OH-].[Na+]',
              'CC(C)(C)[O-].[K+]']:
        print(s, sorted(smiles(s).decompose_salts().tags))

.. testoutput::

    O ['single', 'stabilizer_only']
    [Na] ['elemental_metal', 'single', 'stabilizer_only']
    CCN.Cl ['acid_salt']
    CCN(CC)CC.Cl ['acid_salt', 'base_salt', 'competing_formers']
    CC(=O)O[Na] ['ion_pair', 'metal_salt']
    CC(=O)O.[Na] ['charges_undrawn', 'metal_salt']
    CCBr.CCO ['solvate']
    CCBr.CCI ['mixture']
    C[N+](C)(C)C.[Cl-] ['acid_salt', 'ion_pair']
    [Na+].[Cl-].[Cl-].CCBr ['acid_salt', 'charge_unbalanced', 'ion_pair', 'metal_salt']
    [OH-].[Na+] ['ion_pair', 'metal_salt', 'stabilizer_only']
    CC(C)(C)[O-].[K+] ['ion_pair', 'metal_salt', 'stabilizer_only']

**The tags describe different properties.** For example, a lone permanent cation can have
``ion_pair`` even when its counter-ion is missing. A neutralized ammonium chloride record
has two parents and neither ``mixture`` nor ``ion_pair``. To check charge balance after a selection,
sum ``row.charge`` over the retained rows.

**The two solvent tags read the drawn charge, where ``klass`` reads the neutralized form.** The two last
lines are why: a conjugate is not a row, so hydroxide keys as ``water`` and an alkoxide as ``alcohol`` —
right for identity, and the wrong question for a tag that claims solvent of crystallization. Sodium
hydroxide and potassium *tert*-butoxide are ``metal_salt`` and nothing more.

Two more lines are worth reading twice. ``CCBr.CCO`` is the tag and the role saying different things,
which is the design: the record *is* a solvate, and ethanol is an ``alcohol``, a class the default does
not let leave — so both components are parents, and the tag is what tells a caller a solvate is what it is
looking at. And ``CCN.Cl`` is an
``acid_salt`` without being a ``base_salt``: the acid half is recognized from an acidic site, which every
drawing states, while the base half is recognized from a tabulated species, and ethylamine is not one
where triethylamine is.


Keeping the Drawing
-------------------

``r.without_stabilizers()`` returns a new molecule from ``r.drawing``, a snapshot of the input at
decomposition time. It deletes whole components in one edit. Retained atoms keep their IDs, map
numbers, charges, explicit hydrogens, stereo groups, wedges and coordinates. As with ``split()``,
deletion invalidates cached CIP descriptors. The normalized rows and the input stay unchanged.

.. testcode::

    from chython import ACID_CLASSES, SOLVATE_CLASSES

    r = smiles('CCN.Cl.CCO.O.O').decompose_salts(classes=wide)
    print(r.equivalents_by_species(classes=ACID_CLASSES))
    print(r.equivalents_by_species(classes=SOLVATE_CLASSES))
    print(r.without_stabilizers(classes=SOLVATE_CLASSES))
    print(r.without_stabilizers())

.. testoutput::

    {'salts:hcl': 1}
    {'salts:ethanol': 1, 'salts:water': 2}
    C(C)N.Cl
    C(C)N

The optional ``classes=`` filter selects a subset of the stabilizers already identified. If a
selected row and a retained row share a drawn component, removing one would cut a bond.
``without_stabilizers()`` then raises ``ValueError``. To work with separated ions, call
``split_salts()`` on a copy before decomposition.

Charge and hydrogen counts stay as drawn. For example, removing chloride from ``CC[NH3+].[Cl-]``
leaves ``CC[NH3+]``. To obtain the free base, explicitly call ``neutralize(keep_charge=False)`` on
the result or use the normalized components below.

**Use tags to decide when to keep the whole drawing.** The ``ambiguous_salt`` tag flags these cases.

* A removable acid accompanies a metal salt or has more than one possible parent.
* A metal or ammonium salt and a separate compound share a removable solvent.
* Ammonium has more candidate counter-ions than ammonia components, or an eligible acid
  accompanies a retained nitrogen-containing acid.

Candidate ammonium counter-ions stay as parents. The tag itself leaves the selected stabilizers
available for counting or removal. This example also keeps metal complexes and ammonium salts
in organic solvents whole.

.. testcode::

    def select_drawing(mol):
        r = mol.decompose_salts(classes=wide)
        if r.tags & {'ambiguous_salt', 'metal_complex'} or {'ammonium_salt', 'solvate'} <= r.tags:
            return mol.copy()
        return r.without_stabilizers()

    for s in ('CCN.Cl.[Na+].[Cl-].O', 'CCN.Cl.CCN(CC)CC', 'CCN.[Li]Cl.O', 'CC[Mg]Cl.C1CCOC1',
              'N.Cl.C1COCCO1', 'N.Cl.O', '[Na+].[Cl-].O'):
        mol = smiles(s)
        print(s, select_drawing(mol) == mol)

.. testoutput::

    CCN.Cl.[Na+].[Cl-].O True
    CCN.Cl.CCN(CC)CC True
    CCN.[Li]Cl.O True
    CC[Mg]Cl.C1CCOC1 True
    N.Cl.C1COCCO1 True
    N.Cl.O False
    [Na+].[Cl-].O False


Combining Normalized Components
-------------------------------

``compose()`` reassembles a chosen selection, over ``union()``, which preserves every parity and stereo
group the components carried — ``substructure()`` would drop them, a parity being stated in a frame that
cutting bonds destroys:

.. testcode::

    r = smiles('C[C@H](N)C(=O)O.O').decompose_salts()
    print(r.compose(r.parents))

.. testoutput::

    C([C@H](C)N)(=O)O

It takes rows of this composition and raises ``ValueError`` on an empty selection or a row from another
record, whose atom numbers this one never issued. What it returns is built from the **normalized**
components, so it is a key rather than a reproduction of the drawing: an ion pair recomposes with its
counter-ion neutral.


Linking Records Across Sources
------------------------------

Three sources describe one compound three ways: one delivers a single neutral molecule and states the
salt in metadata, the next delivers the salt, the third a hydrate of it. Linking them means deciding, per
record, which part is the compound — and the roles above are that decision already made, so the key is
two lines:

.. testcode::

    def parent_key(mol):
        r = mol.decompose_salts()
        parent = r.compose(r.parents)
        parent.canonicalize()
        return str(parent)

    for s in ['NCC(=O)O', 'NCC(=O)O.Cl', 'NCC(=O)O.OC(=O)C(F)(F)F.O', 'CC(=O)Oc1ccccc1C(=O)O.O']:
        print(parent_key(smiles(s)))

.. testoutput::

    C(CN)(=O)O
    C(CN)(=O)O
    C(CN)(=O)O
    O=C(Oc1c(C(O)=O)cccc1)C

Free glycine, its hydrochloride and its TFA salt monohydrate link; aspirin monohydrate links to aspirin.
The stoichiometry is not lost by linking on the parent — ``equivalents_by_species()`` is the rest of the
record, so a link can carry ``{'salts:tfa': 1, 'salts:water': 1}`` as an attribute of the association
rather than of the compound.

**A metal salt does not link to its free acid, and an ion pair does not link to its ion.** Neither needs a
clause: a lone metal is never eligible, so it is a parent and travels in the key, and an anion on
counter-ion duty travels with the cation it balances.

.. testcode::

    for s in ['CC(=O)[O-].[Na+]', 'CC(=O)O[Na]', 'CC(=O)O.[Na]', 'CC(=O)O.[Na+]']:
        print(parent_key(smiles(s)))
    print(parent_key(smiles('C[N+](C)(C)C.[Cl-]')))

.. testoutput::

    C(C)([O-])=O.[Na+]
    C(C)([O-])=O.[Na+]
    C(C)([O-])=O.[Na+]
    C(C)([O-])=O.[Na+]
    C[N+](C)(C)C.Cl

All four spellings of sodium acetate reach one key — the covalent one, the one that states no charge and
the one whose charges do not balance included — and tetramethylammonium chloride keeps both halves rather
than becoming a cation. The charge repair is
``canonicalize()``'s, not this page's: ``decompose_salts()`` reports a mis-drawn record faithfully and
tags it ``charges_undrawn``, and a pipeline is what repairs it.

The other question a corpus asks is which records are a **compound** at all and which are a reagent that
drove a reaction. ``tags`` and ``klass`` answer it, and the class names a caller counts as a driver are
the caller's list — a collection of amine syntheses and a collection of amine reactions do not draw that
line in the same place:

.. testcode::

    DRIVERS = frozenset({'mineral_acid', 'sulfonic_acid', 'short_carboxylic_acid', 'water', 'alcohol',
                         'hydrocarbon', 'halo_solvent', 'aprotic_solvent', 'amine_base'})

    def is_driver(mol):
        r = mol.decompose_salts()
        return 'elemental_metal' in r.tags or all(row.klass in DRIVERS for row in r.components)

    for s in ['Cl', 'CCOCC', 'CCN(CC)CC', '[Na]', 'ClCCl.Cl', 'NCC(=O)O.Cl',
              'CC(=O)Oc1ccccc1C(=O)O.O']:
        print(s, is_driver(smiles(s)))

.. testoutput::

    Cl True
    CCOCC True
    CCN(CC)CC True
    [Na] True
    ClCCl.Cl True
    NCC(=O)O.Cl False
    CC(=O)Oc1ccccc1C(=O)O.O False

``elemental_metal`` is the one tag that has to be named: sodium metal is a lone metal, so it is a parent
and no class covers it. Everything else falls out of a row being tabulated and classified — triethylamine
is an ``amine_base``, dichloromethane a ``halo_solvent``. Glycine hydrochloride and aspirin monohydrate
each hold a component **no row matches at all**, whose ``klass`` is ``None``, and that is the shape of a
compound in this example.

What is deliberately absent from both recipes is a threshold: an element allow-list, a cap on how many
components a record may have, a size above which a component stops being a counterion. Each is a claim
about one collection rather than a fact about a molecule, so each belongs in the caller's tree and not in
this pass. :doc:`substructure` and the screening section of :doc:`standardize` are where the rest of that
tree is built.
