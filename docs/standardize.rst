Standardization
===============

A reader stores and logs what a file says; it does not repair it. An illegal valence, a nonsense
charge, an aromatic ring with no Kekule form are all *parsed*, and what the reader thought is on
``mol.log``. Repair is this page: an explicit pipeline you run afterwards.

Two rules run through all of it. **A pass either repairs by design or refuses by design, never
both** — ``kekule()`` will separate the charges on an aromatic N-oxide to find a Kekule form and say
so, while ``thiele()`` is single-purpose and declines rather than repairing. And **a pipeline is never
stronger than its parts**: ``canonicalize()`` is literally the stages below run by hand, so each one
heals what its own writes made derivable.


The Pipeline
------------

========================= ================================================ ==========================
pass                      writes                                           returns
========================= ================================================ ==========================
``kekule()``              definite bond orders; **repairs** to find a form ``KekuleResult``
``validate_stereo()``     drops the signs the constitution cannot justify  ``list``, the ids it dropped
``implicify_hydrogens()`` hydrogen atoms folded into counts                ``int``, the count removed
``standardize()``         groups, metal bonding and missing salt charges   ``bool``
``neutralize()``          charges paired off                               ``bool``
``standardize_kekule()``  the Kekule form the small rings hold             ``bool``
``thiele()``              the aromatic form; **refuses**, never repairs    ``ThieleResult``
``standardize_isomers()`` canonical placement of a mobile hydrogen/charge  ``bool``
``canonicalize()``        chemical passes and final stereo group rewrite   ``bool``
========================= ================================================ ==========================

The passes work in place and report through ``mol.log``. For example, ``mol.standardize()`` and
``standardize(mol)`` run the same pass. See :ref:`io-diagnostics` for filtering the log by stage,
severity, or affected atoms. On 2-hydroxypyridine a single pass through the chemical
stages suffices. More generally, neutralization and mobile-hydrogen placement can expose another
repair. ``canonicalize()`` repeats the affected stages and checks stereo after changes to bonds
and hydrogens. The final ``canonicalize_stereo_groups()`` chooses the group labels and signs.

.. testcode::

    from chython import (smiles, standardize, implicify_hydrogens, neutralize,
                         standardize_kekule, standardize_isomers)

    a = smiles('Oc1ccccn1')
    a.canonicalize()

    b = smiles('Oc1ccccn1')
    b.thiele()                    # 1. aromatic first, so a drawn Kekule form is not what the rules read
    b.kekule(canonical=True)      #    then definite orders, so the group rules can match
    b.validate_stereo()           # 2. drop a sign the constitution cannot justify
    implicify_hydrogens(b)        # 3. hydrogen ATOMS are a key difference, and the rules read counts
    standardize(b)                # 4. repair the drawing
    neutralize(b)                 # 5. pair off the charges acids.tsv can pair off
    standardize_kekule(b)         # 6. which Kekule form step 7 gets to read
    b.thiele()                    # 7. back to the aromatic form
    standardize_isomers(b)        # 8. canonical mobile-hydrogen placement
    b.canonicalize_stereo_groups()

    print(a == b, a)

.. testoutput::

    True C=1C(=O)NC=CC=1

Every picture on this page is one pass drawn as an arrow: the left side is what the record stored, the
right side is what the pass left. A pass being a plain function of one molecule is all it takes.

.. testcode::

    from chython import ReactionContainer, canonicalize, explicify_hydrogens, fix_resonance, kekule

    def before_after(mol, pass_):
        after = mol.copy()
        pass_(after)
        return ReactionContainer([mol], [after]).depict()


Canonicalize
------------

``canonicalize()`` brings a molecule to the representation two drawings of one compound share, so that
``canonical_bytes``, ``__hash__`` and ``__eq__`` answer "same compound" rather than "same drawing".
The pipeline repeats the chemical stages **to a fixed point**. A repair can expose a site to an
earlier rule. For instance, restoring a pyridine ring can make a hydroxyl eligible for conversion to
a pyridone. When a fused ring holds a double bond needed by a lactim or alkylidene rule, the pipeline
checks an alternative Kekulé form on a copy and uses it only if the rule succeeds.
Neutralization and hydrogen placement can also expose new sites. If the molecule still
changes after five extra rounds, ``canonicalize:rounds`` records a ``LOST`` event. Check the log before
using that result as a deduplication key.

An acyclic enol or imidic acid can interrupt a conjugated chain when it forms a carbonyl.
In that case ``canonicalize()`` first checks the competing N-H placements on copies and prefers
those that allow the local rules to form the most C=O or C=S bonds. The local rules then
transfer the O-H or S-H on the molecule itself.

.. testcode::

    mol = smiles('OC(=O)c1ccccc1N(=O)=O')
    print(mol.canonicalize(), mol)

.. testoutput::

    True C(O)(=O)c1ccccc1[N+]([O-])=O

.. testcode::

    svg = before_after(smiles('Oc1ccccn1'), canonicalize)

.. figure:: images/standardize-canonicalize.svg
   :width: 420px

   2-hydroxypyridine as the file drew it and as ``canonicalize()`` left it. The ring is kekulized,
   the mobile hydrogen ends up on the nitrogen, and the pyridone is the form ``O=c1cccc[nH]1`` and
   ``OC1=NC=CC=C1`` also reach — which is what makes them one key.

The return value answers "was the molecule changed", not "does ``str()`` differ" — a drawing that was
already canonical is ``False`` even though the output SMILES walks the atoms in its own order:

.. testcode::

    mol = smiles('O=C(O)c1ccccc1')
    print(mol.canonicalize(), mol)

.. testoutput::

    False c1(ccccc1)C(=O)O

Step 4 includes the same salt charge repair as ``fix_salt_charges()``. It can change the net
charge. For example, a permanent cation drawn with HCl gets the same key as the charged pair.

.. testcode::

    a, b = smiles('C[N+](C)(C)C.Cl'), smiles('C[N+](C)(C)C.[Cl-]')
    print(a.canonicalize(), a == b, a)

.. testoutput::

    True True C[N+](C)(C)C.[Cl-]

Step 5 runs ``neutralize()`` to pair off charges. Glycine's
zwitterion and its neutral drawing therefore share a key, while ``neutralize()`` leaves the NET charge
untouched — sodium acetate stays sodium acetate, having no proton in it to move:

.. testcode::

    a, b = smiles('[NH3+]CC(=O)[O-]'), smiles('NCC(=O)O')
    a.canonicalize()
    b.canonicalize()
    print(a == b, a)

.. testoutput::

    True C(CN)(=O)O

What the pipeline did is on ``mol.log``, always. Each entry is a ``LogRecord(rule, atoms, message,
severity, stage, subject)`` tagged with the stage that wrote it, so one log reads as the trace:

.. testcode::

    mol = smiles('c1ccccc1N(=O)=O')
    mol.canonicalize()

    for record in mol.log:
        print(record.stage, record.rule, record.atoms)

.. testoutput::

    kekule kekule:kekulized (1, 2, 3, 4, 5, 6)
    standardize groups:12 (6, 7, 8, 9)
    thiele thiele:aromatized (1, 2, 3, 4, 5, 6)
    kekule kekule:kekulized (1, 2, 3, 4, 5, 6)
    thiele thiele:aromatized (1, 2, 3, 4, 5, 6)

The first round normalizes the nitro group with ``groups:12``. The second localizes the ring bonds
to check for further repairs and restores aromaticity. ``mol.log`` accumulates across calls. Clear it
with ``del mol.log[:]`` to read one call's records alone.

.. testcode::

    print([r.rule for r in mol.log.by_stage('standardize')])
    print(mol.log.repaired(), mol.log.lost(), mol.log.refused())

.. testoutput::

    ['groups:12']
    [] [] []

The defaults apply local tautomer repairs and canonicalize enhanced stereo groups.

.. testcode::

    mol.canonicalize(
        fix_tautomers=True,
        keep_kekule=False,
        stereo_groups=True,
        recover_racemate=False,
    )

``fix_tautomers=False`` skips local tautomer repairs and open-chain N-H transfers. For instance,
``Oc1ccccn1`` and ``O=c1cccc[nH]1`` then have different keys. Ring and amidine placements remain active.

``keep_kekule=True`` requests a final Kekulé form. ``stereo_groups=False`` keeps the stored
group ids and phases while still validating stereo. ``recover_racemate=True`` lets
``validate_stereo()`` recover an inconsistent pair of coupled bridgehead signs as a racemate
where possible. See :doc:`stereo` for examples and limitations.


Aromaticity
-----------

Aromatic systems have delocalized electrons. Aromatic SMILES uses lower-case atom symbols to encode
that representation. A Kekulé form localizes the bonds into one assignment of single and double
bonds. Chython preserves the input bond representation.

``thiele()`` writes the aromatic form and ``kekule()`` writes definite bond orders. Each returns a
result object reporting whether anything changed and which systems it could not convert.

``kekule(mol, aromatic_bonds=None, stated_h=None, *, canonical=False)`` is also available as
``mol.kekule(...)``. Give stable-ID bond pairs in ``aromatic_bonds`` to select an explicit set, or
use the stored aromatic bonds with the default. ``stated_h`` overrides stored counts for the atom
IDs in the supplied mapping. ``canonical=True`` chooses the Kekulé form in canonical atom order.

.. testcode::

    aromatic = smiles('c1ccccc1')
    localized = smiles('C1=CC=CC=C1')
    print(aromatic == localized)

    r = localized.thiele()
    print(r.changed, r.refused, localized)
    print(aromatic == localized)

    r = localized.kekule()
    print(r.changed, r.unresolved, localized)

.. testoutput::

    False
    True [] c1ccccc1
    True
    True [] C1=CC=CC=C1

Which Kekule form ``kekule()`` writes follows the atom order. ``kekule(canonical=True)`` walks the atoms
in canonical rank instead and writes one form per compound, whatever the order it was drawn in:

.. testcode::

    a = smiles('c1cc2ccc3cccc4ccc(c1)c2c34')     # pyrene, two atom orders
    b = smiles('c1cc2cccc3ccc4cccc1c4c32')
    c, d = a.copy(), b.copy()

    a.kekule()
    b.kekule()
    c.kekule(canonical=True)
    d.kekule(canonical=True)
    print(a == b, c == d)

.. testoutput::

    False True

.. testcode::

    svg = before_after(smiles('c1ccccc1'), kekule)

.. figure:: images/standardize-kekule.svg
   :width: 340px

   The dashed inner bonds are the aromatic order the reader stored; ``kekule()`` writes the definite
   alternation. Benzene is the case where ``thiele()`` takes that straight back.

``kekule()`` repairs by design
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A ring written aromatic that has no Kekule form as drawn is a mis-drawing, and ``kekule()`` is the pass
that fixes it. An aromatic N-oxide gets its charges separated, because that is the form the ring needs:

.. testcode::

    mol = smiles('c1ccn(O)cc1')
    mol.kekule()
    print(mol)
    print(mol.log[0].rule, mol.log[0].severity)

.. testoutput::

    [N+]=1([O-])C=CC=CC=1
    kekule:cation-oxide repaired

.. testcode::

    svg = before_after(smiles('c1ccn(O)cc1'), kekule)

.. figure:: images/standardize-n-oxide.svg
   :width: 420px

   The drawing on the left has no Kekule form: a six-membered aromatic ring needs a double bond at
   every atom, and a neutral nitrogen already spending two ring bonds and a hydroxyl has no valence
   left for one. ``kekule()`` separates the charges to earn it, and logs the change ``repaired``.

An unspecified bond between two aromatic atoms is aromatic per OpenSMILES, so biphenyl arrives with an
aromatic bond in no ring at all. That is the reader being right, and ``kekule()`` coping:

.. testcode::

    mol = smiles('c1ccccc1c1ccccc1')
    mol.kekule()
    print(mol)
    print([(r.rule, r.severity) for r in mol.log])

.. testoutput::

    C=1C=C(C=CC=1)C1=CC=CC=C1
    [('kekule:acyclic-bond', 'repaired'), ('kekule:kekulized', 'info'), ('kekule:kekulized', 'info')]

A system with genuinely no Kekule form does **not** raise and does not stop the pipeline. It comes back
in ``.unresolved``, is logged ``LOST``, and the atoms left in a bad state are what ``check_valence()``
finds — cyclopentadiene written aromatic without the charge that would earn it:

.. testcode::

    mol = smiles('c1cccc1')
    r = mol.kekule()
    print(r.unresolved)
    print(mol.log[0].rule, mol.log[0].severity)
    print(mol.check_valence())

.. testoutput::

    [(1, 2, 3, 4, 5)]
    kekule:no-kekule-form lost
    [(3, 'violation')]

``thiele()`` refuses instead
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``thiele()`` writes bond orders and nothing else. A ring that looks like a Kekule aromatic and is
declined for a fixable reason comes back in ``.refused`` with the reason logged. A radical brings one pi
electron and not two:

.. testcode::

    mol = smiles('C1=CC=CC=C1 |^1:0|')     # phenyl radical, in CXSMILES
    r = mol.thiele()
    print(r.changed, r.refused)
    print(mol.log[-1].rule, mol.log[-1].severity)

.. testoutput::

    False [(1, 2, 3, 4, 5, 6)]
    thiele:radical-ring refused

The two are therefore **not a symmetric round trip**. ``kekule()`` on the N-oxide above changed the
drawing for good; ``thiele()`` takes that repaired form back to aromatic, and the charge separation
stays, because undoing a repair is not aromatization's job:

.. testcode::

    mol = smiles('c1ccn(O)cc1')
    mol.kekule()
    mol.thiele()
    print(mol)

.. testoutput::

    c1[n+](cccc1)[O-]

``standardize_kekule()`` picks the form ``thiele()`` reads
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``thiele()`` reads the drawing it is handed, so a compound with more than one Kekule form has one
aromatic form per form. A candidate ring fused to a ring outside the 5–7 window — an eight-ring, a
four-ring — can absorb its neighbour's fusion carbons' double bonds, and the neighbour is then refused
for holding its double bonds outside itself. ``standardize_kekule()`` chooses first, keeping the form
with the most double bonds inside a ring ``thiele()`` considers, so the exocyclic rule stays what it
says:

.. testcode::

    a = smiles('C1=CC2=CC=C3C=CC=CC3=CC=C2C=C1')   # dibenzo[a,e]cyclooctatetraene, benzo doubles lent
    b = smiles('C1=CC=C2C=CC3=CC=CC=C3C=CC2=C1')   # the same compound, benzo doubles held

    print(a.standardize_kekule(), b.standardize_kekule())
    a.thiele()
    b.thiele()
    print(a == b, a)

.. testoutput::

    True False
    True c1cc2c(C=Cc3ccccc3C=C2)cc1

Every form it chooses between is a valid molecule, so the two choice records are ``INFO`` and nothing
here is a repair: a trial whose kekulisation had to move a hydrogen or a charge is a failed trial. The
stage is ``kekule-form`` and each record names the ring it acted on:

=============================================  ==========================================================
Rule                                           When
=============================================  ==========================================================
``kekule-form:ring-filled`` (``INFO``)         the ring was given the double bonds its atoms held
                                               outside it
``kekule-form:ring-phase`` (``INFO``)          the ring's double bonds were shifted by one bond, the
                                               alternation with the smaller canonical form
``kekule-form:canonical`` (``INFO``)           the small rings were given their canonical Kekule form,
                                               which ``thiele()`` reads differently from the one reached
``kekule-form:budget`` (``LOST``)              512 kekulisations were tried; the ring named and the
                                               ones after it were not
=============================================  ==========================================================

.. testcode::

    lent = smiles('C1=CC2=CC=C3C=CC=CC3=CC=C2C=C1')
    lent.standardize_kekule()
    print([(r.rule, r.severity) for r in lent.log.by_stage('kekule-form')])

.. testoutput::

    [('kekule-form:ring-filled', 'info')]

``kekule-form:budget`` is ``LOST`` because the molecule keeps whichever form it had reached: on that
record alone, two drawings of one compound may store different forms, so the convergence the rest of
this section describes does not hold for it.

An odd ring with one lone-pair donor can also recover its double bonds. For example, a
pyrazole fused to an eight-membered ring can recover both of its double bonds while
keeping its N-H on the same atom.

The rounds fill rings but cannot choose between forms that score alike. C60's 12500 Kekule forms all
hold every double bond inside a ring, and a porphyrinoid's forms do not all aromatise alike.
So the pass ends by re-kekulising the bonds a matching can move inside the window with
``kekule(canonical=True)`` on a copy, and stores that form when ``thiele()`` reads it differently from
the one reached. Benzene, naphthalene and pyrene aromatise alike from every form and are left as drawn.

A ring **outside** that window gets a canonical alternation instead of a score, nothing downstream
collapsing its two: the bond-shift drawings of 1,2-dimethylcyclooctatetraene are one compound, and the
one stored is the alternation with the smaller canonical form. The rings offered a phase are
``mol.rings``, the SSSR — naphthalene's two six-rings are inside the window and its ten-atom perimeter is
not in the set, so both Kekule spellings of it are left exactly as drawn and ``thiele()`` decides them.

.. testcode::

    a = smiles('CC1=CC=CC=CC=C1C')      # 1,2-dimethylcyclooctatetraene, C1=C2 written single
    b = smiles('CC1=C(C)C=CC=CC=C1')    # the same compound, C1=C2 written double

    print(a.standardize_kekule(), b.standardize_kekule())
    print(a == b, a)

.. testoutput::

    True False
    True C1(=C(C=CC=CC=C1)C)C

A cis/trans sign on such a bond is not a geometry the pass has to carry. A double bond an alternating
cycle can move is a Kekule choice, so no configuration is stereogenic on it and ``validate_stereo()``
drops the sign — which is step 2 of the pipeline, and why the two spellings above converge whether or
not either states one. Every parity the constitution *does* justify pins its bond, and a form that
cannot carry one is a failed trial.

That rule is **wider than the phase stage**: the cycle is walked wherever it runs, so a fused perimeter
counts as one. Dibenzo[a,e]cyclooctatetraene states four parities in the drawing that lends its benzo
double bonds and two in the drawing that holds them, whose eight-ring alternates around the sixteen-atom
perimeter rather than around itself; none of the six is stereogenic, so no parity decides which of the two
forms is stored.

.. testcode::

    lent = smiles(r'C1=C/C2=C/C=C3/C=CC=C/C/3=C/C=C\2/C=C1')
    print([u['parity'] for u in lent.stereo_units()])
    print([u['stereogenic'] for u in lent.stereo_units()])
    print(lent.validate_stereo())

.. testoutput::

    [1, 1, 2, 2]
    [False, False, False, False]
    [3, 5, 11, 13]


Functional Groups
-----------------

``standardize(mol, *, fix_hydrogens=True, fix_tautomers=True)`` normalizes functional groups and
metal–ligand bonds and returns whether it changed the molecule. The equivalent method is
``mol.standardize(...)``. Set ``fix_hydrogens=False`` to skip recomputing implicit H counts on
edited atoms. Set ``fix_tautomers=False`` to skip table rules that move hydrogen between heavy
atoms. Use ``canonicalize()`` for the full pipeline.

Each table row supplies a SMARTS pattern, edits, and a reason reported in ``mol.log``.

========================== ========== =========================================================
table                      ids        is
========================== ========== =========================================================
``standardize_groups.tsv`` ``groups`` a functional group drawn some other way than the one form
``standardize_metals.tsv`` ``metals`` a metal-ligand bond drawn covalent that is dative
========================== ========== =========================================================

.. testcode::

    mol = smiles('c1ccccc1N(=O)=O')   # nitro drawn as a pentavalent nitrogen
    print(mol.standardize(), mol.log[0].rule, mol.log[0].severity)
    print(mol.log[0].message.split(';')[0])

.. testoutput::

    True groups:12 info
    A pentavalent nitrogen carrying an N=O and a second double bond

.. testcode::

    svg = before_after(smiles('c1ccccc1N(=O)=O'), standardize)

.. figure:: images/standardize-nitro.svg
   :width: 460px

   ``groups:12`` on nitrobenzene. Both drawings are accepted input; the charge-separated one is the
   single form the rest of the library then matches against.

A nitrogen left with four bonds and no charge has no hydrogen count a reader can derive, so it is stored
unknown and written ``[N]``; ``standardize()`` gives it the charge its bonds imply. A nitro spelled with a
hydroxyl, an azide drawn uncharged and a diazonium drawn neutral:

.. testcode::

    for text in ('ON(=O)c1ccccc1', 'c1ccccc1N=N=N', 'c1ccccc1N#N'):
        mol = smiles(text)
        print(mol, '->', end=' ')
        mol.standardize()
        print(mol, [r.rule for r in mol.log if r.rule.startswith('groups')])

.. testoutput::

    c1c([N](O)=O)cccc1 -> c1c([N+]([O-])=O)cccc1 ['groups:82']
    c1ccccc1N=[N]=N -> c1cc(ccc1)N=[N+]=[N-] ['groups:23']
    c1(ccccc1)[N]#N -> c1(ccccc1)[N+]#N ['groups:85']

The diazonium gains a net charge: its counterion is not in the record, and none is invented.

Both tables log ``INFO``: the group was drawn in one of its accepted forms and is now in the chosen one.
A ``metals`` row installs the **dative bond** (order 8) that records coordination, which is
exactly the bond ``split_salts()`` reads as its exemption signal — so the two passes compose, the second
declining what the first said to preserve:

.. testcode::

    mol = smiles('C(#N)[Fe]')             # a cyanide ligand drawn with a covalent Fe-C bond
    mol.standardize()
    print(mol, mol.order_of(1, 3))
    print(mol.split_salts(), [(r.rule, r.severity) for r in mol.log])

.. testoutput::

    [C-](#N)~[Fe+] 8
    False [('metals:01', 'info'), ('salts:metal', 'refused')]

``remove_coordinate_bonds()`` is the complement of that row: it deletes every order-8 bond in place and
answers how many went, for a consumer whose representation has no dative bond to give — a fingerprint
scheme, a format field, another toolkit. It is the deletion only; the charges the ``metals`` row wrote
stay written.

.. testcode::

    print(mol.remove_coordinate_bonds(), mol)

.. testoutput::

    1 [C-]#N.[Fe+]

``fix_tautomers=False`` skips the rows marked ``tautomer``. They cover local shifts such as an isolated
primary ring enamine to an imine, an alkylidene dihydropyridine to an alkylpyridine and a
para-nitrosophenol to a quinone monoxime. Acyclic enols of acids, esters and amides take their
carbonyl form when the receiving carbon has no heteroatom neighbour and both alkene carbons
are outside rings. Conjugated ring enols such as dimedone's enol keep their
hydroxyls. Each shift is checked on a copy for valence, hydrogen balance and net charge.
A shift that would consume an explicit deuterium is declined and logged as ``REFUSED``.

Hydroxyamino thiazolinones and N-hydroxyisocytosines take the hydroxyimino form.
The corresponding O-alkyl thiazolinones form oxime ethers. Diazenyl triazinones
and their thione analogues take the hydrazino form.
Hydralazine and dihydralazine take the aromatic hydrazino form. A beta-imino acyl
carbamate takes the conjugated enamine form.

In a 5-amino-2H-benzimidazole, a hydrogen moves from C2 to a ring nitrogen.
In the corresponding imino drawing, it moves from C2 to the exocyclic nitrogen.
Both shifts give the amino form with both fused rings aromatic.

A tetrahedral sign or double-bond geometry does not prevent a hydrogen shift. A sign
disappears when its centre becomes planar or its double bond becomes single. Configurations
elsewhere can survive the shift.

.. testcode::

    for drawn, target in [('C[C@H]1N=NC=C1', 'Cc1[nH]ncc1'),
                          (r'N/N=C(\O)/C', 'NNC(=O)C')]:
        m = smiles(drawn)
        m.canonicalize()
        assert m == smiles(target)
        assert not m.canonicalize()

A neutral nitrogen drawn with two single bonds and one double bond to heavy atoms is
already overvalent. When a shift reduces the double bond, the nitrogen has no room for
hydrogen. The rule corrects any invalid implicit H count there and logs the change as
``REPAIRED``. For example, ``CN1=CCC=N1`` gives neutral 1-methylpyrazole (``Cn1nccc1``).

Before a tautomer shift, ``standardize()`` checks the patterns in ``hydrogen_repairs.tsv``.
They cover excess implicit hydrogens on neutral two-coordinate nitrogen and selected
missing counts, including a 3H-indole methylene and an amidoxime amino group.
The pass derives the counts from valence and logs each correction as ``REPAIRED``.
It skips explicitly marked radicals and coordinated sites. Passing ``fix_hydrogens=False``
skips these corrections.

.. testcode::

    m = smiles('C1=CC=C2[CH]C=NC2=C1')
    assert m.canonicalize() and m == smiles('c1ccc2[nH]ccc2c1')
    assert any(r.rule == 'hydrogens:indole' for r in m.log.repaired())

A terminal ``HN=C=C`` transfers its hydrogen to the far carbon to form a nitrile. A terminal
``HN=C=N`` gives a cyanamide. An ynamine can reach the same nitrile through a ketenimine.
The transfer requires an available N-H. Fully substituted carbodiimides, isocyanates and
isothiocyanates keep their cumulated bonds.

.. testcode::

    for drawn, target in [('NC1=CCCCC1', 'N=C1CCCCC1'), ('CC=C1C=CC=CN1', 'CCc1ccccn1'),
                          ('C=C(O)OC', 'CC(=O)OC'), ('C#CN', 'CC#N'), ('CC=C=N', 'CCC#N'),
                          ('CN=C=N', 'CNC#N')]:
        a, b = smiles(drawn), smiles(target)
        a.canonicalize()
        b.canonicalize()
        assert a.canonical_bytes == b.canonical_bytes
        assert not a.canonicalize()


Reagents Drawn Apart
--------------------

``standardize()`` closes with two stages that are **not** rule tables, third and fourth after the ``groups``
and ``metals`` tables above. A one-coordinate zinc or magnesium holding a carbon is an incomplete drawing,
and the third completes it: a free halide in the record is bonded to the metal, and a metal left without
one is charged. All four charge spellings are accepted, including the two that do not conserve net charge —
a lone ``[Zn+]`` beside a neutral halogen sits at ``+1`` — because the drawing dropped a sign rather than
meaning a cation and a radical. The record says which way the total moved.

.. testcode::

    mol = smiles('CC[Zn+].[Cl-]')
    print(mol.functional_groups())
    mol.standardize()
    print(mol, mol.functional_groups())

.. testoutput::

    {'alkyl_zinc': 1, 'metalate_carbanion': 1}
    C(C)[Zn]Cl {'alkyl_zinc': 1}

It cannot be a row, for two reasons. ``bonds_fix`` changes the order of a bond that already exists, and
a table applies whichever match the isomorphism search returned first — so a drawing offering several
free halides would be settled by its atom order. **The result never depends on input order.** Two
orderings decide it, and a tie is left tied because equal-ranked candidates are automorphic:

======================= ======================================================================
side                     order
======================= ======================================================================
halide                   ``Cl > Br > I > F``, a fact about the reagents and not about the graph
metal                    canonical rank, so two different reagents sharing one halide agree
======================= ======================================================================

.. testcode::

    for s in ('CC[Zn+].[Cl-].[Br-]', '[Br-].[Cl-].CC[Zn+]'):   # the chloride wins either way
        mol = smiles(s)
        mol.standardize()
        print(mol)

.. testoutput::

    C(C)[Zn]Cl.[Br-]
    C(C)[Zn]Cl.[Br-]

A metal that goes without is **charged** instead, zinc and magnesium alike: a neutral one-coordinate
metal is not a species, so the halide is taken to be missing from the drawing rather than from the
compound. ``standardize()`` moves the net charge here, as does the salt-charge stage below. It is a
separate record — ``organometallics:charge`` rather than ``organometallics:unite`` — so a consumer can
filter out the halide nobody drew while keeping the ones that were drawn.

.. testcode::

    for s in ('CC[Zn]', 'C[Zn].CC[Zn].[Cl-]'):       # nothing to pair with, then one chloride short
        mol = smiles(s)
        mol.standardize()
        print(mol, [r.rule for r in mol.log if r.rule.startswith('organometallics')])

.. testoutput::

    C(C)[Zn+] ['organometallics:charge']
    C(C)[Zn]Cl.C[Zn+] ['organometallics:unite', 'organometallics:charge']

The fourth stage repairs missing salt charges for free metals, permanent cations and ammonium.
It runs after organometallic completion so that only free halides count as available counter-ions.
For example, ``CC(=O)O.[Na]`` and ``CC(=O)O.[Na+]`` are both sodium acetate. The stage infers a
missing charge on sodium and selects the most acidic site in ``chython/chemistry/tables/salts.tsv``
to supply the missing anion.

.. testcode::

    for s in ('CC(=O)O.[Na]', 'CC(=O)O.[Na+]', 'CC(=O)O.[Zn]', '[Na]'):
        mol = smiles(s)
        mol.standardize()
        print(mol, [r.rule for r in mol.log.refused()])

.. testoutput::

    C(C)([O-])=O.[Na+] []
    C(C)([O-])=O.[Na+] []
    C(C)(=O)O.[Zn] ['salts:metal-charge']
    [Na] ['salts:charge-transfer']

The two refusals are the point: **no ionic charge follows from zinc's electron count**, and a lone metal is
the metal. The zinc record is stored as drawn and ``decompose_salts()`` tags it ``charges_undrawn``, so the
population stays countable. A covalent ``CC(=O)O[Na]`` stays covalent — a missing charge is a drawing error
and this stage repairs errors, while a metal–oxygen bond is a representation choice ``split_salts()`` owns.

**The free metal stage considers water and alcohols only for s-block metals.** These sites belong
to the ``metal_protic`` class, which joins the acidity ladder only when every free metal
in the record is group 1 or group 2 and none is beryllium. So ``CCO.[Na]`` is sodium ethoxide, ``O.[Na]``
is sodium hydroxide, and ``CCO.[Zn]`` is left as drawn. Their rung is 6, below every acid, which is what
spends a single metal on the acid when one record holds both:

.. testcode::

    for s in ('CCO.[Na]', 'O.[Na]', 'CC(=O)O.CCO.[Na]', 'CCO.[Zn]'):
        mol = smiles(s)
        mol.standardize()
        print(mol)

.. testoutput::

    C(C)[O-].[Na+]
    [OH-].[Na+]
    C(=O)([O-])C.CCO.[Na+]
    C(C)O.[Zn]

A thiol needs none of that gate. It is an acid row like the carboxylic acid, so ``CCS.[Na]`` is sodium
ethanethiolate for the same reason and for any metal whose electron count states a charge.


Hydrogens
---------

**A parsed molecule already has its implicit hydrogen counts**, filled at read time by one algorithm
every reader shares. Nothing here has to be called to get them:

.. testcode::

    mol = smiles('CCO')
    print({n: mol.implicit_h_of(n) for n in mol})

.. testoutput::

    {1: 3, 2: 2, 3: 1}

``explicify_hydrogens()`` turns those counts into atoms and ``implicify_hydrogens()`` folds them back.
Both answer how many hydrogens they moved:

.. testcode::

    print(mol.explicify_hydrogens(), mol)
    print(mol.implicify_hydrogens(), mol)

.. testoutput::

    6 O(C([H])(C([H])([H])[H])[H])[H]
    6 C(C)O

.. testcode::

    svg = before_after(smiles('CCO'), explicify_hydrogens)

.. figure:: images/standardize-explicit-h.svg
   :width: 420px

   The same six hydrogens, first as counts on three heavy atoms and then as six atoms with their own
   ids. Hydrogen atoms are a key difference, which is why ``canonicalize()`` folds them back.

Exactly one class of atom is left unknown at read time: the aromatic pnictogen whose class the ring
decides — pyrrole's nitrogen carries a hydrogen, pyridine's does not, and an aromatic ring alone does
not say which. The count is a registered *unknown* rather than a silent zero, so it reads back as
``None``, ``check_valence()`` calls it ``'unknown'`` rather than a violation, and ``thiele()`` refuses
the ring because that count **is** the atom's aromatic class:

.. testcode::

    from chython import MoleculeContainer

    mol = MoleculeContainer()
    with mol.edit():
        ring = [mol.add_atom('N')] + [mol.add_atom('C') for _ in range(4)]
        for i in range(5):
            mol.add_bond(ring[i], ring[(i + 1) % 5], 4)      # 4 is the aromatic order

    print(mol.implicit_h_of(1), mol.check_valence())
    print(mol.thiele().refused, mol.log[0].rule)

.. testoutput::

    None [(1, 'unknown')]
    [(1, 2, 3, 4, 5)] thiele:unknown-h

``unknown_h_count`` asks the same question about the whole record, and it is the one check to run before
trusting anything a hydrogen count feeds: a formula, a mass (a lower bound while the count is non-zero),
or an ``h``/``H`` query primitive, which cannot match such an atom in either direction. A count and not a
list -- the atoms themselves are the ones whose ``implicit_h_of`` is ``None``. Five here and not one,
because ``add_atom`` states no count and a hand edit derives nothing: every reader runs the derivation,
and a caller building a molecule by hand runs it when the structure is finished. The same ring read from
a CTAB with order-4 bonds reports 1, the carbons derived and only the pnictogen left to the ring:

.. testcode::

    print(mol.unknown_h_count, mol.implicit_h_of(1))
    mol.derive_hydrogens(fill_only=True)      # the read-time pass; it answers {n: reason} for the rest
    print(mol.unknown_h_count, mol.implicit_h_of(2))

.. testoutput::

    5 None
    1 1

``kekule()`` closes that class itself — its definite orders are exactly what decides the count — which
is why ``canonicalize()`` needs no separate hydrogen-filling stage:

.. testcode::

    mol.kekule()
    print(mol.implicit_h_of(1), mol.unknown_h_count, mol)

.. testoutput::

    1 0 C=1C=CNC=1

``mol.calc_implicit(n)`` recomputes one atom's count and is the call to reach for after an edit that
changed a bond order — unlike ``derive_hydrogens(fill_only=True)`` it replaces a count already stored.
It answers ``None`` where nothing local derives one, storing ``H_UNKNOWN`` rather than a guessed zero,
and it never raises:

.. testcode::

    mol = smiles('CCO')
    mol.set_hydrogens(1, 0)
    print(mol.calc_implicit(1), mol.calc_implicit(3))

.. testoutput::

    3 1

``chython.calc_implicit(mol, n)`` and ``check_valence`` delegate to the same derivation, so there is no
second copy to disagree with this one.


Neutralize
----------

Adding a proton to a molecule raises its net formal charge by one.

``neutralize()`` moves a proton from a cation that has one onto an anion that can take one, leaving both
ends neutral. Charges and implicit hydrogen counts change. When a substituted nitrogen
carries the positive charge of an amidinium or guanidinium ion, a conjugated N-H can
donate the proton. The intervening double bonds shift in the same edit.
For a ring amidinium, the transfer can use another valid Kekulé form of that ring.
This gives the same neutral imine from either placement of the ring double bonds.
``canonicalize()`` runs this step
so a zwitterion and its neutral drawing share a key. If a salt is missing charges, use
``fix_salt_charges()`` as described in :doc:`salts`.

.. testcode::

    mol = smiles('[NH3+]CC(=O)[O-]')       # glycine, zwitterionic
    print(mol.neutralize(), mol)

    salt = smiles('C[NH3+].[Cl-]')         # methylammonium chloride
    salt.neutralize()
    print(salt)

.. testoutput::

    True C(CN)(=O)O
    CN.Cl

.. testcode::

    svg = before_after(smiles('[NH3+]CC(=O)[O-]'), neutralize)

.. figure:: images/standardize-neutralize.svg
   :width: 430px

   Glycine's zwitterion and its neutral drawing are one compound, and the proton moves within it: no
   bond is cut, no atom is added or deleted, and the net charge was zero on both sides.

Nothing overshoots zero: a component is only ever taken closer to neutral. Both oxygens of a nitrate
match, and only one is protonated, because the second would take the nitrate to +1; sulfate has two
charges to spend and takes two protons:

.. testcode::

    for s in ['[NH3+]CC[NH3+].[O-][N+](=O)[O-]', '[NH3+]CC[NH3+].[O-]S(=O)(=O)[O-]']:
        mol = smiles(s)
        mol.neutralize()
        print(mol)

.. testoutput::

    [N+](=O)(O)[O-].C([NH3+])CN
    O=S(O)(=O)O.C(N)CN

The default ``keep_charge=True`` moves protons in pairs, so the net charge is preserved exactly and a
record that cannot be balanced comes back partly neutral, as the nitrate above did. A cation with no
proton to give — a quaternary ammonium, a metal — keeps its counterion, and every site left charged is
logged with the row that recognized it:

.. testcode::

    mol = smiles('[NH3+]CC[NH3+].[Cl-]')
    mol.neutralize()
    print(mol.log.refused()[0].rule)

.. testoutput::

    acids:ammonium

``keep_charge=False`` lets one side act alone, as far as its own component's charge allows, which is how
a lone ion is neutralized:

.. testcode::

    mol = smiles('C[NH3+]')
    print(mol.neutralize(), mol.neutralize(keep_charge=False), mol)

.. testoutput::

    False True CN

The negative nitrogen of an azide or nitrile imine belongs to the charge-separated group.
It cannot take an ammonium proton as an amide anion would. A protonated imine can still
donate its own hydrogen to an adjacent anionic nitrogen.

Free cyanide accepts a proton at carbon. This gives ``[C-]#N`` and ``C#N`` the same
normalized salt key. A cyanide ligand coordinated through carbon or nitrogen stays charged.

.. testcode::

    m = smiles('[NH3+]CC#[N+][N-]C.[Cl-]')
    assert m.neutralize() and m == smiles('NCC#[N+][N-]C.Cl')
    m = smiles('[NH4+].[C-]#N')
    assert m.neutralize() and m == smiles('N.C#N')

The sites are ``chython/chemistry/tables/acids.tsv``, whose ``h`` primitive reads implicit hydrogens —
call ``implicify_hydrogens()`` first on a molecule that carries hydrogen atoms. Whether the neutral form
is allowed at all is asked of the shared valence collection rather than written into the table, so a
matched row can still refuse:

.. testcode::

    mol = smiles('[O-]')
    print(mol.neutralize(keep_charge=False), mol)
    print(mol.log[0].rule, mol.log[0].message)

.. testoutput::

    False [O-]
    acids:hydroxide atom 1 at charge +0 with 1 implicit hydrogen(s) would be a valence violation


Mobile Hydrogens and Charges
----------------------------

In prototropic tautomerism, a hydrogen moves from one atom to another and bond orders change with
it. Tautomer and protonation state can affect substructure matches and descriptors such as
hydrogen-bond donor and acceptor counts.

``standardize_isomers()`` places mobile hydrogens and charges in aromatic rings, conjugated rings
stored in Kekulé form, amidines and guanidines. It also places mobile hydrogens along open
conjugated chains. The same ring placement works for a lactam whose carbonyl keeps the ring
from being stored as aromatic.

.. testcode::

    for a, b in [('Cc1cnc[nH]1', 'Cc1c[nH]cn1'),           # aromatic: 4-methylimidazole
                 ('CC1=CC=NC(=O)N1', 'CC1=NC(=O)NC=C1'),   # Kekule: 4-methylpyrimidin-2-one
                 ('CC(N)=NC', 'CC(=N)NC')]:                # acyclic: N-methylacetamidine
        ma, mb = smiles(a), smiles(b)
        ma.standardize_isomers()
        mb.standardize_isomers()
        assert ma.canonical_bytes == mb.canonical_bytes, (a, b)

An exocyclic imine can **take a hydrogen from a ring nitrogen** anywhere along a conjugated path.
In 4-aminopyridine the donor is three ring bonds from the imine carbon. Saturated carbons interrupt
conjugation. The pass considers competing imines and their conjugated chains together.
It checks each hydrogen distribution by finding compatible bond orders. It favours intact
benzene rings first. In 4-aminoalkylidene and 4-hydrazono pyrazolones matching
``pyrazolone_preferences.tsv``, it then favours the conjugated side-chain N-H that can
hydrogen-bond to the ring carbonyl. Each trial is checked after aromatization, so an
aryl group can start in a quinoid form.
The remaining preferences are fewer exocyclic C=N and C=C bonds, more aromatic bonds
and more acyclic amide N-H sites. Ring carbonyls stay in place.

Cyclic amidines favour a C=N within the ring. Creatinine therefore takes the amino form
and keeps its C=O. When either ring nitrogen of a dihydropyrimidine can take the double
bond, the N-H next to the ring alkene favours the 1,4 form. Nitrogens bound to a metal
are excluded from amidine placement.

The E/Z signs on an amidoxime, oxime ether or amidrazone survive when the chosen form
retains the configured C=N. The C=N of a guanidine with three nitrogen neighbours is labile.
``isomers:exocyclic-imine`` records a shift. A system with more than 512 candidate distributions
skips this search and records ``isomers:placement-budget`` as ``LOST``.

On an open chain, a proton can move between neutral nitrogens along alternating single and
double bonds. The same 512-distribution limit applies to branched and linear systems, with
no cutoff on path length. The search favours an N-H on an amide, thioamide or sulfonamide,
then an oxime C=N, a hydrazone C=N and a terminal amino group, in that order. Amidines use
the same oxime and hydrazone preferences. Ties use canonical ranks with mobile hydrogens
and bond orders removed, then the canonical bytes of the candidate.
These preferences choose a reproducible representation for registration. They do not predict
tautomer populations in a solvent. ``isomers:chain`` records the transfer.

In a monosubstituted carbohydrazide or thiocarbohydrazide, two hydrogens can move between
the N-N groups through an imidic or thioimidic acid form. The final C=O or C=S stays in place.
In the quinoline derivative below this gives the aromatic hydrazone.

.. testcode::

    for drawn, preferred in [('N=CC=CNC', 'NC=CC=NC'), ('NC=CC=NC(=O)C', 'N=CC=CNC(=O)C'),
                             ('CN=NC=CN', 'CNN=CC=N'), ('CN=CC=CNO', 'CNC=CC=NO'),
                             ('N=C(O)C=CNC', 'NC(=O)CC=NC'),
                             ('N=NC(=S)NNC=C1C=Cc2ccccc2N1', 'NNC(=S)NN=Cc1ccc2ccccc2n1')]:
        m = smiles(drawn)
        m.canonicalize()
        assert m == smiles(preferred) and not m.check_valence()
        assert not m.canonicalize()

Placement checks the requested hydrogen counts, charges and valences on the localised bonds.
It leaves azides, nitriles and cumulated groups such as isocyanates intact beside a mobile N-H.
The functional group rules can still normalise an azide drawn as ``R-[N-][N+]#N`` to
``R-N=[N+]=[N-]`` or convert cyanic acid to isocyanic acid.

.. testcode::

    for group in ('N=[N+]=[N-]', 'C#N', 'N=C=O', 'C#[N+][O-]'):
        m = smiles('N=C1C=CNC=C1' + group)
        m.canonicalize()
        assert m == smiles('Nc1ccncc1' + group)
        assert not m.kekule().unresolved and not m.check_valence()

.. testcode::

    from chython import canonicalize

    for name, drawings in [('cytosine', ['Nc1cc[nH]c(=O)n1', 'N=c1cc[nH]c(=O)[nH]1']),
                           ('2-aminopyridine', ['Nc1ccccn1', 'N=C1C=CC=CN1']),
                           ('4-aminopyridine', ['Nc1ccncc1', 'N=C1C=CNC=C1']),
                           ('tetrahydronaphthyridine', ['C1CNc2ccncc2C1', 'C1CN=C2C=CNC=C2C1']),
                           ('creatinine', ['CN1CC(=O)N=C1N', 'CN1CC(=O)NC1=N'])]:
        forms = set()
        for text in drawings:
            m = smiles(text)
            canonicalize(m)
            forms.add(str(m))
        print(name, *forms)

.. testoutput::

    cytosine O=C1NC=CC(N)=N1
    2-aminopyridine c1cccnc1N
    4-aminopyridine c1cc(N)ccn1
    tetrahydronaphthyridine c1ncc2CCCNc2c1
    creatinine O=C1N=C(N)N(C)C1

Hydrogen and charge can move independently in a ring, amidine or guanidine. In
1-methylimidazolium the methylated nitrogen can take a positive charge while the hydrogen stays
on the other nitrogen. This makes ``Cn1cc[nH+]c1`` and ``C[n+]1cc[nH]c1`` one ion. The placement
preserves each component's formula and net charge.

.. testcode::

    for a, b in [('Cc1c[nH+]c[nH]1', 'Cc1c[nH]c[nH+]1'),   # aromatic: 4-methylimidazolium
                 ('Cn1cc[nH+]c1', 'C[n+]1cc[nH]c1'),       # the charge alone: 1-methylimidazolium
                 ('NC(=[NH2+])N', '[NH3+]C(=N)N'),         # acyclic cation: guanidinium
                 ('CN(C)C(=[NH2+])N', 'C[NH+](C)C(=N)N'),  # a tertiary nitrogen holds a cation's H
                 ('CC(=N)[NH-]', 'CC(N)=[N-]')]:           # acyclic anion: acetamidate
        ma, mb = smiles(a), smiles(b)
        ma.standardize_isomers()
        mb.standardize_isomers()
        assert ma.canonical_bytes == mb.canonical_bytes, (a, b)

.. testcode::

    svg = before_after(smiles('Cc1cnc[nH]1'), standardize_isomers)

.. figure:: images/standardize-isomers.svg
   :width: 400px

   4-methylimidazole: the hydrogen moves to the ring nitrogen further from the methyl. Neither side is
   a mis-drawing, so the records are ``INFO`` and the choice is only about which one both drawings of
   this compound store.

Successful placements are logged as ``INFO``. Calling ``standardize_isomers()`` directly includes
open chains. In ``canonicalize()``, the open-chain search respects ``fix_tautomers`` because it
overlaps the local azoalkene rule.


.. _tautomer-enumeration:

Tautomer enumeration
--------------------

Call ``mol.canonicalize()`` first to establish the reference. The enumerator uses the supplied
placement and verifies proposed variants against it. An unprepared drawing can miss variants.

``mol.enumerate_tautomers(limit=32, max_candidates=256)`` yields the supplied reference followed
by distinct prototropic variants. The search proposes ring and amidine placements and hydrogen
transfers along paths of changing bond orders. Every variant has valid valences and preserves the
reference's connectivity, formula, formal charges, atom numbers and map numbers. Applying default
``canonicalize()`` to any returned molecule recovers the reference's ``canonical_bytes`` and
implicit hydrogen count at every atom number.

The search covers a bounded subset of the forms that canonicalization can unify. ``limit`` includes
the reference. ``max_candidates`` counts proposed changes across the whole search, including failed
Kekule trials and duplicate forms. The search skips unchanged placements before counting proposals.
Invalid valence or unknown hydrogen counts give an empty iterator. The equivalent function
is ``chython.enumerate_tautomers(mol)``.

For per-atom prediction, ``chython.tautomer_targets(form, reference)`` returns two lists in
``form.atom_numbers`` order, the same order as the rows of ``form.state_view()``. Take both molecules
from the same iterator. The first list holds the reference's implicit H counts. The second is a
boolean mask. Include only rows marked ``True`` in the loss.

.. testcode::

    from chython import smiles, tautomer_targets

    for seed in ('CC(=O)C', 'NC#N'):
        molecule = smiles(seed)
        molecule.canonicalize()
        forms = molecule.enumerate_tautomers()
        reference = next(forms, None)
        for form in forms:
            target_h, mask = tautomer_targets(form, reference)
            drawn_h = [form.implicit_h_of(n) for n in form.atom_numbers]
            print(drawn_h, target_h, mask)

.. testoutput::

    [2, 0, 1, 3] [3, 0, 0, 3] [True, True, True, True]
    [1, 0, 1] [2, 0, 0] [False, True, False]

Acetone supplies unambiguous targets for its enol. In ``N=C=N``, the two nitrogens look identical
but the reference gives them different targets. The mask excludes both. It keeps equivalent atoms
when their targets agree. For a loss restricted to mobile sites, also require the H count to vary
across the forms and skip samples with no eligible sites.

The mask uses the element, drawn H count and connectivity visible in the default ``state_view()``.
Extra inputs such as bond orders may distinguish some masked atoms. Removing input features can
introduce further ambiguities. If the exact symmetry search exceeds its budget, the mask uses
the coarser refined atom classes. Store the labels and mask alongside the input rows. Reading
a SMILES string back can change atom order and the choice between symmetric sites.
See :doc:`ml` for the tensor layout.


.. _microstate-graph:

Microstate graph
----------------

``mol.microstate_graph(charge_range=None, max_states=64, max_candidates=1024)`` explores proton
exchange with solution, proton relocation within the molecule, and prototropic tautomers. The
equivalent function is ``chython.microstate_graph(mol)``. The first state comes from the input
drawing after ordinary explicit hydrogens are folded and aromatic bonds normalized. Each state
keeps the retained atom IDs and map numbers. Its ``charge`` is the molecule's total formal charge.

Call ``canonicalize()`` explicitly to choose a consistent starting structure. For example,
canonicalization neutralizes zwitterionic glycine before the graph search. The graph keeps
proton placements distinct and compares localized bond orders to merge equivalent drawings.

Ionization rules cover carboxylic and sulfonic acids, phosphates, phenols, thiols, sulfonamides,
imides, tetrazoles, aliphatic amines, amidines, guanidines and aromatic nitrogen bases.
A single exchange changes hydrogen count and formal charge by the same amount,
one in either direction. The search applies the rules again at each new state.

.. testcode::

    from chython import smiles

    glycine = smiles('NCC(=O)O')
    glycine.canonicalize()
    graph = glycine.microstate_graph(charge_range=(-1, 1))
    print(sorted(state.charge for state in graph.states))
    print(any(move.delta_protons == 0 for move in graph.transitions))

.. testoutput::

    [-1, 0, 0, 1]
    True

Each transition's ``source`` and ``target`` index ``graph.states``. A deprotonation has
``delta_protons == -1``. Protonation has ``+1``, and relocation has ``0``. ``atoms`` and
``target_atoms`` identify the participating sites in the respective drawings. Equivalent sites
can give separate transitions to the same product state. ``rule_ids`` records the rules used.

Pass one connected molecule with known hydrogen counts and valid valence. The inclusive
``charge_range`` includes the input charge. ``max_states`` includes the first state, and
``max_candidates`` counts proposed moves, including duplicates and refusals. Check
``graph.truncated`` before using the result as a state set. The rules describe structural
candidates. A pKa or population model can use the resulting states and transitions.


Resonance
---------

**Resonance forms** (mesomers) differ in electron placement while the nuclei keep their positions.
A **meso compound** is achiral despite having stereogenic units. When checking for meso symmetry,
first bring equivalent ligands to the same chemical representation. Different positions of charges
or double bonds can obscure their equivalence.

``fix_resonance()`` moves charges and radicals along an alternating path so that a dipolar or
biradical drawing becomes the covalent one. This pass is separate from ``canonicalize()``.

.. testcode::

    for s in ['[O-]C=[NH+]C',                  # N-methylformamide as its zwitterion
              '[CH2]C=C[CH2] |^1:0,3|']:       # a biradical four atoms apart
        mol = smiles(s)
        print(mol.fix_resonance(), mol, [r.rule for r in mol.log])

.. testoutput::

    True C(NC)=O ['resonance:donor_anion']
    True C(C=C)=C ['resonance:radical']

.. testcode::

    svg = before_after(smiles('[O-]C=[NH+]C'), fix_resonance)

.. figure:: images/standardize-resonance.svg
   :width: 410px

   N-methylformamide drawn as its zwitterion and left covalent. Two atoms lose a charge and the two
   bonds along the path swap orders — one path, written whole or not at all.

Some dipolar drawings converge during ordinary canonicalization. In the following secondary
amide, neutralization gives an imidic acid (``OC=N...``). A further repair pass restores the
carbonyl. The neighbouring OR sign survives, and inverting that sign gives a distinct record.

.. testcode::

    def amide(text):
        m = smiles(text + ' |o7:3|')
        m.canonicalize()
        assert not m.canonicalize()
        return m


    dipolar = amide('[O-]C=[NH+][C@H](C)CC')
    carbonyl = amide('O=CN[C@H](C)CC')
    inverted = amide('O=CN[C@@H](C)CC')
    print(dipolar == carbonyl, dipolar == inverted, dipolar)

.. testoutput::

    True False C(N[C@@H](CC)C)=O |o1:2|

Here a second formamido group makes the two arms at atom 6 constitutionally identical
after canonicalization. With opposite configurations at atoms 4 and 8 they are mirror
images, so atom 6 has a lowercase descriptor. With matching configurations the arms
are identical and the middle sign disappears. Both amide drawings give the same result.

.. testcode::

    for middle, end in [('@', '@'), ('@@', '@'), ('@', '@@')]:
        body = f'[C@H](C)[C{middle}H](O)[C{end}H](C)NC=O |a:3,5,7|'
        a, b = (smiles(prefix + body) for prefix in ('O=CN', '[O-]C=[NH+]'))
        for m in (a, b):
            m.canonicalize()
            m.assign_cip()
        assert a == b and a.atom_cips() == b.atom_cips()
        print(a.atom_cips(), a.stereo_groups())

.. testoutput::

    {4: 'R', 6: 'r', 8: 'S'} {(1, 0): [4, 6, 8]}
    {4: 'R', 6: 's', 8: 'S'} {(1, 0): [4, 6, 8]}
    {4: 'R', 8: 'R'} {(1, 0): [4, 8]}

In a tertiary amide the nitrogen has no proton to transfer. When a source uses this dipolar
spelling, call ``fix_resonance()`` explicitly before canonicalizing. Check the resulting stereo
after the repair. Two equivalent formamido groups on one carbon remove the basis for a sign there.

.. testcode::

    tertiary = smiles('[O-]C=[N+](C)[C@H](C)CC |o7:4|')
    print(tertiary.fix_resonance(), tertiary == smiles('O=CN(C)[C@H](C)CC |o7:4|'))
    tertiary.canonicalize()
    print(tertiary == smiles(str(tertiary)), tertiary.stereo_groups())

    equivalent_arms = smiles('C[C@H](NC=O)[NH+]=C[O-] |o1:1|')
    equivalent_arms.canonicalize()
    print(equivalent_arms == smiles('CC(NC=O)NC=O'), equivalent_arms.parity_of(2), equivalent_arms.stereo_groups())

.. testoutput::

    True True
    True {(2, 1): [5]}
    True 0 {}

The walk is bounded by bond order alone: only orders 1 to 3 are crossed and only orders 1 to 3 are
produced, so an aromatic bond (4) and a dative one (8) are impassable and a resonance path never runs
through a ring the aromatizer has claimed. Every atom the path touches then has to pass the shared
valence collection, and one that does not refuses the whole path — nothing is written half-way.


Salts
-----

Three passes read ``chython/chemistry/tables/salts.tsv``. Each preserves all atoms
in the drawing.

======================== =========================================================== ====================
pass                     does                                                        returns
======================== =========================================================== ====================
``split_salts()``        cuts ionic bonds and moves the charge onto the two ends     ``bool``
``fix_salt_charges()``   runs the salt charge repair stage of standardization        ``bool``
``decompose_salts()``    reports each component and its role on a normalized copy    ``SaltComposition``
======================== =========================================================== ====================

.. testcode::

    mol = smiles('CC(=O)O[Na]')
    print(mol.split_salts(), mol)

.. testoutput::

    True C(C)([O-])=O.[Na+]

Both ``standardize()`` and ``canonicalize()`` include salt charge repair. Call ``fix_salt_charges()``
to run that stage on its own. Decomposition preserves the drawing as it receives it.
To remove stabilizers from a copy of the input drawing, use
``mol.decompose_salts().without_stabilizers()``. See :doc:`salts` for component selection,
counter-ions and normalized comparison keys.


Stereo and Isotopes
-------------------

``clean_stereo()`` drops every stereo annotation, leaving the constitution; ``clean_isotopes()`` drops
every isotope label. Both are how you ask a question about a constitution rather than about a specific
labelled stereoisomer:

.. testcode::

    mol = smiles('C[C@H](N)C(=O)O')
    mol.clean_stereo()
    print(mol)

    mol = smiles('[13CH4]')
    mol.clean_isotopes()
    print(mol)

.. testoutput::

    C(C(C)N)(=O)O
    C

.. testcode::

    svg = before_after(smiles('C[C@H](N)C(=O)O'), lambda m: m.clean_stereo())

.. figure:: images/standardize-clean-stereo.svg
   :width: 430px

   One enantiomer of alanine, then alanine. The wedge is gone because the parity behind it is gone,
   and the constitution is untouched.

Neither is a ``canonicalize()`` stage: a stereoisomer and a labelled compound are different compounds,
so discarding either is the caller's decision and never the pipeline's.


Bond Perception
---------------

A file that states coordinates returns a record of atoms and coordinates rather than a molecule, and two
passes turn one into chemistry. They answer different questions and are called in this order:

===================  ===============================================  ==========================
pass                 the question                                     what it reads
===================  ===============================================  ==========================
``perceive_bonds``   which pairs of atoms are bonded                  one stored 3D model
``saturate``         at what order the bonds already there are        the hydrogen counts
===================  ===============================================  ==========================

Neither runs on read, and neither has a method: their callers are the coordinate readers, and where
those hand their record over is still being designed; a method now would pin the shape first.

PDB and mmCIF state connectivity, so ``chython.formats.pdb.build_molecule()`` hands ``saturate()`` a
molecule that already has its bonds and ``perceive_bonds()`` is not in that path. XYZ states no bond at
all, so a frame goes through both.


``perceive_bonds()`` finds the pairs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

One threshold and nothing else: a pair of atoms closer than ``radius_multiplier`` times the sum of their
covalent radii is bonded, and a pair further apart is not. No element special case, no ring closure and
no hydrogen rule, so the answer is a function of the geometry the file stated. The radii are
``chython/chemistry/tables/covalent_radii.tsv`` and cover elements 1–96; an atom whose element has no row
— the ``R`` marker among them — takes no bond and is named in a ``perceive:no-radius`` record.

Every bond it adds is **order 1**, the order no valence rule has to justify, and a bond the molecule
already holds is left exactly as it is, order included. ``model=`` picks which stored geometry is read,
and a molecule carrying none raises ``IndexError`` rather than being handed an invented one.

.. testcode::

    from chython import implicify_hydrogens, perceive_bonds, saturate, xyz
    from chython.formats.xyz import build_molecule

    acetonitrile = """6
    from a geometry optimization: C-C 1.458, C-N 1.157, C-H 1.087 A
    C    0.000000    0.000000    0.000000
    C    0.000000    0.000000    1.458000
    N    0.000000    0.000000    2.615000
    H    1.024000    0.000000   -0.362000
    H   -0.512000   -0.887000   -0.362000
    H   -0.512000    0.887000   -0.362000
    """
    mol = build_molecule(xyz(acetonitrile)[0])
    print(perceive_bonds(mol), mol)      # five bonds, every one single
    print(saturate(mol), mol)            # the zeroed hydrogen counts force the nitrile
    implicify_hydrogens(mol)             # XYZ writes hydrogens as atoms; a chemist does not
    print(mol == smiles('CC#N'))         # as a STRUCTURE: the writer emits the file's atom order

.. testoutput::

    True [C]([N])C([H])([H])[H]
    True C(#N)C([H])([H])[H]
    True

The default multiplier of ``1.25`` answers every bond length and every nonbonded contact in
``chython/chemistry/test/test_covalent_radii_tsv.py``, two corpora of measured geometries that leave it
the window **1.2386 to 1.2961** — the floor being fluorine's long F–F bond and the ceiling
cyclobutadiene's tight transannular C···C, which a looser threshold turns into a bicyclobutane. That is a
4.6% window, so the knob is not a free parameter; a caller reading a metal cluster or a stretched
transition state moves it and reads the log.

**One threshold cannot answer every geometry.** Bicyclo[1.1.1]pentane's bridgehead carbons are 1.845 Å
apart and not bonded, and no multiplier rejects that pair while still reaching F–F: the pass bonds them.
A single distance rule is what ``perceive_bonds()`` is, and where a structure is strained enough for a
contact and a bond to overlap, the ``perceive:bonds`` record is what says how many bonds the geometry
was read as having.


``saturate()`` finds the orders
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

It perceives **orders and never connectivity**: it raises existing bonds and never adds one. The stated
hydrogen counts are what it reads — a count is what *forces* a multiple bond:

.. testcode::

    from chython import saturate

    mol = smiles('CC=N')
    with mol.edit():                  # state that neither heavy atom carries a hydrogen
        mol.set_hydrogens(2, 0)
        mol.set_hydrogens(3, 0)

    svg = before_after(mol, saturate)  # the same pass, drawn on a copy
    print(saturate(mol), mol)

.. testoutput::

    True C(C)#N

.. figure:: images/standardize-saturate.svg
   :width: 340px

   Nothing in the left drawing says the nitrogen is a nitrile; the two zeroed hydrogen counts do, by
   leaving the order sum no other way to close. The double bond already there is a stated fact, so it
   is raised and never lowered.

Where nothing pins the sum every bond stays single, and the pass says which case that was. An
``H_UNKNOWN`` count is slack, not zero, so a ring of six carbons none of whose hydrogens are known is
cyclohexane and not benzene — the smallest answer, never invented unsaturation:

.. testcode::

    from chython import H_UNKNOWN, MoleculeContainer

    mol = MoleculeContainer()
    with mol.edit():
        ring = [mol.add_atom('C') for _ in range(6)]
        for i in range(6):
            mol.add_bond(ring[i], ring[(i + 1) % 6], 1)
        for n in ring:
            mol.set_hydrogens(n, H_UNKNOWN)

    print(saturate(mol), mol, mol.log[0].rule, mol.log[0].severity)

.. testoutput::

    True C1CCCCC1 saturate:unforced info

Assignment is **all-or-nothing per connected fragment**, and writes bond orders only — never a charge, a
radical, a hydrogen count or the set of bonds, and never a lowered order, a multiple bond already in the
molecule being a stated fact. An unsatisfiable fragment is ``False`` plus a log, never a silently
unbalanced answer:

.. testcode::

    mol = smiles('C1CCCC1')
    with mol.edit():                  # five atoms each needing one unit of extra order: five is odd
        for n in mol.atom_numbers:
            mol.set_hydrogens(n, 1)
    print(saturate(mol))
    print(mol.log.refused()[0].rule)

.. testoutput::

    False
    saturate:no-valence-state


Contracted Groups
-----------------

A drawing that writes ``OMe`` on one atom has stated a methoxy group, and the reader invents neither the
oxygen nor the methyl: the text is kept as the atom's alias and the atom itself is the marker, element 0.
``expand_abbreviations()`` turns the labels ``chython/chemistry/tables/abbreviations.tsv`` knows into
atoms. It is the third pass on this page with **no method** — what a drawing wrote on an atom is a fact
about a file, so the pass belongs beside the reader that stored the label and not on every molecule.

.. testcode::

    from chython import expand_abbreviations

    mol = smiles('c1ccc(*)cc1* |$;;;;OMe;;;NO2$|')
    print(mol.aliases)
    print(expand_abbreviations(mol), mol)
    print([r.rule for r in mol.log.repaired()])

.. testoutput::

    {5: b'OMe', 8: b'NO2'}
    True c1([N+](=O)[O-])cccc(OC)c1
    ['abbreviations:OMe', 'abbreviations:NO2']

The label survives as an alias until a row claims it, so a spelling the table does not hold costs nothing
and the table is safe to grow. The absences are deliberate: ``R``, ``X``, ``Pol``, ``Ar`` and ``PEG`` name
a marker or a family rather than a structure, and stay R atoms carrying their label — see :doc:`io` for
what a marker is.

.. testcode::

    mol = smiles('CC(C)C |$;;;Pol$|')
    print(expand_abbreviations(mol), mol, list(mol.log))

.. testoutput::

    False C(C)(C)C |$;Pol;;$| []

Each row's fragment is a molecule with one ``*``, and that marker is what makes the hydrogen counts come
out right: ``*NS(=O)(=O)c1ccc(C)cc1`` gives the nitrogen one hydrogen, being the count for an atom that
already carries the bond to the rest of the structure. The labelled atom is then **transmuted** into the
fragment's attachment atom and the rest grafted on, rather than deleted and rebuilt — its stable id stays,
so a neighbouring stereocentre's parity remains a statement about the frame it was written over:

.. testcode::

    mol = smiles('*[C@@H](N)CBr |$OMe;;;;$|')
    print(expand_abbreviations(mol), mol)

.. testoutput::

    True [C@@H](CBr)(N)OC

The group takes the place the label held, mirror image included. Per site the pass is all-or-nothing: a
label reached by anything but one single bond, or on an atom the record also gave a charge, a radical or
an isotope, keeps its alias and gets a ``REFUSED`` record — two statements about one atom, and nothing
here ranks them. Grafted atoms take the labelled atom's coordinates, so a record with a depiction needs
``clean2d()`` afterwards.


Valence Checking
----------------

``check_valence()`` returns ``(atom, verdict)`` pairs against the same valence collection every other
pass consults. Two verdicts, and the difference matters: ``'violation'`` is a state no rule admits,
``'unknown'`` is a state nothing has decided yet.

.. testcode::

    print(smiles('C=N=Cc1ccccc1').check_valence())    # a pentavalent nitrogen
    print(smiles('O(C)(C)C').check_valence())         # trimethyloxonium drawn neutral
    print(smiles('c1ccccc1').check_valence())         # nothing wrong
    print(smiles('c1cc[nH]c1').check_valence())       # pyrrole: the ring decided
    print(smiles('F[Xe]F').check_valence())           # a hypervalent noble gas is tabulated

.. testoutput::

    [(2, 'violation')]
    [(1, 'violation')]
    []
    []
    []

Only the aromatic pnictogen above answers ``'unknown'``, and it stops doing so as soon as ``kekule()``
has run. A ``'violation'`` is also how the atoms an unresolved aromatic system left behind are found,
``kekule()`` having logged the system itself as ``LOST`` rather than raising.


Deduplication
-------------

``__eq__``, ``__hash__`` and ``canonical_bytes`` answer for what the molecule is **storing**, so on
their own they mean "same drawing" — see :doc:`molecule`. ``canonicalize()`` is what turns them into
"same compound", which makes deduplicating a corpus one call per molecule and then a set:

.. testcode::

    mols = [smiles('Oc1ccccn1'), smiles('O=c1cccc[nH]1'), smiles('OC1=NC=CC=C1')]
    print(len(set(mols)))

    for m in mols:
        m.canonicalize()
    print(len(set(mols)), mols[0])

.. testoutput::

    3
    1 C=1C(=O)NC=CC=1

``str(mol)`` after the pass is that same key as a string, for a corpus that has to be keyed across
processes; ``canonical_bytes`` is it as bytes, and is what the container hashes.

The pass has to run on **every** side of the comparison. Canonicalizing one and not the other compares a
canonical form against a drawing, which is not a weaker answer but a wrong one.


Screening a Record
------------------

A screen asks a different question from a repair — not "what did this drawing get wrong" but "should
this record be registered at all". Two of the questions a screen asks are already answered by the
pipeline above, so neither needs knowledge of its own.

**A charge that survives the pipeline is a charge that could not be paired off.** ``neutralize()`` moves
a proton between components and never creates or destroys one, so a species with nowhere to put its
charge keeps it while a salt drawn apart does not:

.. testcode::

    for s in ('C[N+](C)(C)C.[Cl-]',       # quaternary ammonium: nowhere to put the charge
              'C[N+](C)(C)[O-]',          # an N-oxide is charge-separated by construction
              'CN=[N+]=[N-]',             # so is an azide
              'C[NH3+].CC(=O)[O-]',       # ammonium acetate: two components, one salt
              'C(C(=O)[O-])[NH3+]',       # glycine's zwitterion
              'c1cc[nH+]cc1.[Cl-]'):      # pyridine hydrochloride
        m = smiles(s)
        m.canonicalize()
        print(sum(1 for a in m.atoms() if a.charge), m)

.. testoutput::

    2 C[N+](C)(C)C.[Cl-]
    2 C[N+]([O-])(C)C
    2 CN=[N+]=[N-]
    0 C(O)(C)=O.NC
    0 C(CN)(=O)O
    0 c1ccccn1.Cl

"Does this record carry an unexpected charge" is therefore ``any(a.charge for a in mol.atoms())`` after
the pass, and the roster of legitimately charged groups a screen looks like it needs is a consequence of
``acids.tsv`` rather than a table on its own.

**A radical is a drawing error unless the corpus names it.** ``functional.tsv`` names the persistent
ones, with the substituents that make each isolable written into the pattern — so a transient radical is
one of that row's decoys and not a match — and every radical row covers exactly one radical atom. That
makes the question a count:

.. testcode::

    RADICALS = ('nitroxide', 'hindered_aryloxyl', 'hydrazyl', 'triarylmethyl_radical')

    for s in ('CC1(C)CCCC(C)(C)N1[O] |^1:10|',                    # TEMPO
              '[C](c1ccccc1)(c1ccccc1)c1ccccc1 |^1:0|',           # the trityl radical
              'CC1(C)CCCC(C)(C)N1[O].C[CH2] |^1:10,11|',          # TEMPO and one stray
              'C[CH2] |^1:1|'):                                   # a primary alkyl radical
        m = smiles(s)
        m.canonicalize()
        groups = m.functional_groups()
        named = sum(groups.get(name, 0) for name in RADICALS)
        total = sum(1 for a in m.atoms() if a.is_radical)
        print(total, named, total == named)

.. testoutput::

    1 1 True
    1 1 True
    2 1 False
    1 0 False

``functional_group_hits()`` is the same answer carrying each row's id, for a screen that records *why*
it accepted a record.

What is deliberately absent is the rest of a screen. An element allow-list, a cap on how many components
a record may have, a size above which a component stops being small enough to be a counterion: each is a
threshold about one collection rather than a fact about a molecule. Residual charge is the same past a
point — it separates the salt drawn apart from the species that cannot be neutral, but a lone
``[C-]#C.[Na+]`` and a lone ``[CH3-].[Na+]`` both keep their charges, and which of the two is a
plausible record is a claim about the collection. ``decompose_salts()`` answers the salt half of a screen
by name, and :doc:`salts` is where it is documented.
