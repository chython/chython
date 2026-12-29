Stereochemistry
===============

Stereoisomers have the same connectivity and differ in the spatial arrangement of their atoms.
They include mirror-image pairs and isomers that differ in configuration without being mirror images.
Chython stores configuration on individual stereo units. Enhanced stereo groups add information
about which configurations a record represents and how the configurations of several units are related.


The figures on this page are drawn by helpers in a hidden setup block of its source: ``grid`` sets
captioned cells at one scale, and ``wedged`` lays a SMILES out and reads it back from V3000, so its
wedges are stored ones, as a file's are.

.. testsetup::

    from chython import smiles
    from chython.depict import Box, DepictStyle, Group, Path, Scene, Text, TextRun, ValueLabels
    from chython.depict.scene import rounded_box
    from chython.formats import mol as mdl


    def wedged(text):
        """`text` laid out and read back from V3000, so its wedges are stored ones, as a file's are; the
        stereo groups are set again as `text` states them, ids and dead members included."""
        m = smiles(text)
        m.clean2d()
        back = mdl(mdl(m))
        back.clean_stereo_groups()
        with back.edit() as e:
            for (kind, group), members in m.stereo_groups().items():
                for x in members:
                    e.set_stereo_group(x, kind, group)
        return back


    def groups(m):
        """The stored collections as `&2: 2, 5`, one per line, atoms by id."""
        kinds = {1: 'a', 2: 'o', 3: '&'}
        return [f"{kinds[k]}{g if k > 1 else ''}: {', '.join(map(str, v))}"
                for (k, g), v in sorted(m.stereo_groups().items())] or ['no collection']


    def grid(panels, columns=4, ids=False, cip=False, style=None):
        """Draw `(molecule, caption lines)` cells at one scale with the first caption line in bold.
        `ids` numbers every atom, `cip` draws the stored CIP descriptors."""
        if style is None:
            style = DepictStyle.preset('screen')
        if cip:
            style = style.tuned(**{'atom.stereo_labels': True})
        scenes = []
        for m, lines in panels:
            if not m.has_coordinates:
                m.clean2d()
            overlays = [ValueLabels({n: n for n in m}, fmt='{:.0f}')] if ids else ()
            scenes.append((m.scene(style=style, overlays=overlays), lines))
        columns = min(columns, len(scenes))
        width = max(s.bounds.width for s, _ in scenes) + 1.2
        height = max(s.bounds.height for s, _ in scenes) + .5 + .34 * max(len(lines) for _, lines in scenes)
        children = []
        for i, (scene, lines) in enumerate(scenes):
            row, column = divmod(i, columns)
            x0, y0 = column * width, -row * height
            children.append(Path([rounded_box(Box(x0, y0, x0 + width, y0 + height), .12)], stroke='#dddddd',
                                 width=.02))
            for k, line in enumerate(lines):
                run = TextRun(line, size=.26, weight='bold' if k == 0 else 'normal')
                children.append(Text([run], x=x0 + .2, y=y0 + .25 + .34 * (len(lines) - 1 - k), fill='#444444'))
            box = scene.bounds
            children.append(Group(scene.children).translated(x0 + (width - box.width) / 2. - box.min_x,
                                                             y0 + height - box.height - .25 - box.min_y))
        rows = -(-len(scenes) // columns)
        bounds = Box(-.2, -(rows - 1) * height - .2, columns * width + .2, height + .2)
        return Scene(children, bounds=bounds).to_svg(style=style)


Configuration and chirality
---------------------------

A tetrahedral carbon with four distinguishable ligands can carry either of two configurations.
A molecule is chiral when its mirror image cannot be superimposed on it. Two distinct mirror images
are **enantiomers**. Stereoisomers that are neither identical nor mirror images are
**diastereomers**. A **meso** compound has stereogenic units and is achiral as a whole. For example,
the cis form of cyclohexane-1,2-diol has two stereogenic carbons and is identical to its mirror image.

In SMILES, ``@`` and ``@@`` specify the arrangement relative to the order in which the SMILES lists
the neighbours. Reordering the neighbours can change the token while preserving the configuration.
Omitting the token leaves the configuration unspecified, even when Chython can identify the
stereogenic site. In this example the two equivalent walks describe the same enantiomer of butan-2-ol.

.. testcode::

    s_butanol = smiles('C[C@H](O)CC')
    reordered_butanol = smiles('CC[C@@H](O)C')
    r_butanol = smiles('C[C@@H](O)CC')
    unknown_butanol = smiles('CC(O)CC')

    print(s_butanol == reordered_butanol, s_butanol == r_butanol, s_butanol == unknown_butanol)

.. testoutput::

    True False False

The Cahn–Ingold–Prelog (CIP) rules rank ligands by their constitution and, where needed, isotope mass
and other distinguishing features. At a tetrahedral centre, view the arrangement with the lowest
priority ligand pointing away. The order from highest to third-highest priority is clockwise for
*R* and counterclockwise for *S*. For butan-2-ol the priorities are OH, ethyl, methyl, then H.
``assign_cip()`` also uses the configurations of other units to distinguish ligands when necessary.
It uses lowercase ``r`` and ``s`` for pseudo-asymmetric centres.
See `Meso forms and pseudo-asymmetric centres`_ for an example.

.. testcode::

    s_butanol.assign_cip()
    r_butanol.assign_cip()
    print(s_butanol.atom_cips(), r_butanol.atom_cips())

.. testoutput::

    {2: 'S'} {2: 'R'}

A double bond can have geometric stereoisomers when each end has two distinguishable ligands.
The higher-priority ligand at each end determines the CIP descriptor. The two higher-priority
ligands are on the same side in *Z* and on opposite sides in *E*. The slash and backslash in SMILES
set directions on bonds adjacent to the double bond, relative to the traversal. But-2-ene has methyl
as the higher-priority ligand at each end, so its trans form is *E* and its cis form is *Z*.

.. testcode::

    e_butene = smiles('C/C=C/C')
    print(e_butene == smiles(r'C\C=C\C'), e_butene == smiles(r'C/C=C\C'), e_butene == smiles('CC=CC'))

.. testoutput::

    True False False

A **conformation** is one geometry of a structure with a given configuration. A cyclohexane chair flip
exchanges axial and equatorial positions while preserving which substituents are on the same face.
Some rotations are hindered enough that the resulting configurations are isolable on the timescale of
an experiment. This is the basis of atropisomerism. Chython's supported stereo classes and detection
rules are listed under `Stereo units`_.

Read descriptors supplied by a record with ``mol.atom_cip_of(n)`` or ``mol.bond_cip_of(n, m)``.
``set_atom_cip(n, descriptor)`` stores ``R``, ``S``, ``r``, ``s``, ``M``, ``P``, ``m`` or ``p``.
``set_bond_cip(n, m, descriptor)`` stores ``E``, ``Z``, ``M`` or ``P`` and accepts the bond in
either direction. Pass ``None`` to clear a descriptor. These setters record labels as supplied.
Use ``assign_cip()`` for computed tetrahedral descriptors or ``audit_stereo()`` to review labels.

.. _enhanced-stereo:

Reading an enhanced stereo record
---------------------------------

``parity_of()`` reports the stored local configuration and ``stereo_groups()`` reports the additional
group labels. Parity ``0`` leaves the unit unconfigured. A nonzero parity with no group label carries
a configuration whose reliability the record leaves unstated. Group labels add these meanings.

- **ABS** specifies the drawn configuration.
- **AND** represents both configurations of the group. Reverse every member together to draw the
  same group from its other phase. With multiple groups, each group can reverse independently.
- **OR** represents one configuration with unknown absolute assignment. Chython keeps the drawn
  signs of OR groups to distinguish separate records for the possible isomers.

For a racemic pair of a molecule with several stereogenic units, put the units that invert together
in one AND group. Inverting a proper subset can give another diastereomer. An unspecified sign leaves
that unit's configuration open. These cases have different comparison and export behaviour, described
under `Racemates and relative stereo: pitfalls`_ and `Format support`_.


Comparing two records
---------------------

Use ``str(mol)`` to see the stored drawing as CXSMILES. For deduplication, choose the comparison
you need before taking ``canonical_bytes`` or adding a molecule to a set.

* Compare the records directly to retain group ids and the drawn phase of an AND group.
* Run ``canonicalize_stereo_groups()`` on **both** molecules to compare the configurations and
  mixtures their labels describe. This step can change signs, labels and group ids.
* Run ``canonicalize()`` on both to include chemical standardization. It runs the stereo rewrite
  last by default. See :doc:`standardize` for resonance drawings and the tautomer switch.

Both methods work in place. Use a copy to keep the input. Here one AND group spans both centres of
butane-2,3-diol. Reversing both signs gives the same racemate. Reversing only one gives a meso form.

.. testcode::

    def stereo_key(record):
        m = record.copy()
        if m.stereo_truncated or m.identity_approximate:
            raise ValueError('Stereo search limit reached on input')
        m.canonicalize_stereo_groups()
        if m.stereo_truncated or m.identity_approximate:
            raise ValueError('Stereo search limit reached')
        return m.canonical_bytes


    first = smiles('C[C@H](O)[C@@H](O)C |&63:1,3|')
    second = smiles('C[C@@H](O)[C@H](O)C |&1:1,3|')
    single_flip = smiles('C[C@H](O)[C@H](O)C |&1:1,3|')
    print(first == second, stereo_key(first) == stereo_key(second))
    print(stereo_key(first) == stereo_key(single_flip), first.stereo_groups())

.. testoutput::

    False True
    False {(3, 63): [2, 4]}

The two search flags let a workflow set aside records that need review. Also inspect
``record.log.lost()`` for input the reader could not represent. A canonical key cannot recover
a configuration lost during import. See `Limits`_ and `What identity includes`_.


Stereo units
------------

A **stereo unit** is one two-state choice.  Its parity is 1 or 2, stored at the unit's anchor, and 0 is
unset.  ``stereo_units()`` lists every candidate; ``stereogenic_units()`` keeps those whose two states are
two compounds (:doc:`molecule`).

==============  ========  ========================================================================
Kind            ``kind``  Perceived on
==============  ========  ========================================================================
tetrahedral     0         an atom with four directions, a lone pair counting as one: C, Si, Ge,
                          B⁻, N⁺, a tetrahedral metal; S, Se, Te, P, As and Sb with a pair left;
                          a four-coordinate P(V), a hydrogen among its four; N with a pair only
                          at a bridgehead of a short-bridged bicycle or in an oxaziridine.  Never
                          an N-H, a P(III)-H, any other amine (an aziridine's included), O or Bi
cis/trans       1         a double bond or an even cumulated chain, outside rings smaller than 8;
                          never a bond an alternating cycle can move, and never a labile one: a
                          C=N with no O or N on the nitrogen, an N=N holding a hydrogen, or a C=C
                          with an O-H or an N-H not acylated
allene          2         the middle atom of an odd cumulated chain: ``C=C=C``, ``C=C=C=C=C``
atropisomer     3         a single bond between two hydrogen-free aryl atoms whose ortho score
                          reaches its ring pair's bar (`Atropisomer axes`_), and through which no
                          ring of six atoms or fewer runs; stereogenic only when at each end the
                          two ortho atoms are constitutionally distinct
helical         4         an [n]helicene, n >= 5, of angularly fused six-rings
planar          5         a substituted atom of an η5 ring under a metal, a substituted
                          [2.2]paracyclophane deck atom, or a C=C terminal of a trans-cycloalkene
                          of 8 or 9 ring atoms; the last is dead while the bond is Z
==============  ========  ========================================================================

``stereogenic_units()`` uses the constitution and stored configuration. A benzenoid ring's two Kekulé phases
are one constitution, so fluoren-9-one oxime has no E/Z however its benzo rings are drawn. A coupled bridgehead
set realises one relative configuration, so its one freedom is its phase, and that states nothing on a cage
that is its own mirror image: norbornane, tropinone and adamantane have no stereogenic bridgehead, camphor
keeps its pair.

A labile double bond has a geometry the compound does not keep: E and Z interconvert through nitrogen
inversion or tautomerism, so a sign on an imine, an amidine, a diazene, an enol or a secondary enamine
names the drawing and states nothing.  An O or N on the nitrogen end raises the inversion barrier past
isolation, so an oxime, its ether, a nitrone, a hydrazone and an acylhydrazone keep theirs, as azobenzene
does; so do a tertiary enamine, with no hydrogen to move, and an enamide, whose N-H does not tautomerise:

.. testcode::

    for e, z in (('C/C=N/C', 'C/C=N\\C'), ('C/C=C/O', 'C/C=C\\O'), ('C/C=N/OC', 'C/C=N\\OC'),
                 ('C/C=N/NC(C)=O', 'C/C=N\\NC(C)=O'), ('c1ccccc1/N=N/c1ccccc1', 'c1ccccc1/N=N\\c1ccccc1'),
                 ('C/C=C/N(C)C', 'C/C=C\\N(C)C'), ('C/C=C/NC(C)=O', 'C/C=C\\NC(C)=O')):
        print(e, smiles(e) == smiles(z), smiles(e))

.. testoutput::

    C/C=N/C True N(C)=CC
    C/C=C/O True CC=CO
    C/C=N/OC False C/C=N/OC
    C/C=N/NC(C)=O False O=C(N/N=C/C)C
    c1ccccc1/N=N/c1ccccc1 False c1cccc(/N=N/c2ccccc2)c1
    C/C=C/N(C)C False N(/C=C/C)(C)C
    C/C=C/NC(C)=O False C(=O)(N/C=C/C)C

Each kind reads and writes as follows.  CXSMILES is the tail ``str(mol)`` writes; plain SMILES is the
``!x`` format spec.

==============  ===========================  ======================  ==========================  ======================
Kind            SMILES                       CXSMILES tail           MOL V2000 / V3000           InChI
==============  ===========================  ======================  ==========================  ======================
tetrahedral     ``@``/``@@``; ``@TH1``/      --                      wedge at the centre, 3D     ``/t``, ``/m``, ``/s``
                ``@TH2`` read                                        coordinates, or the V2000
                                                                     atom parity field
cis/trans       ``/`` and ``\``              ``ctu:`` on an          coordinates                 ``/b``
                                             unconfigured bond its
                                             neighbours' tokens
                                             would configure
allene          ``@``/``@@`` on the middle   --                      wedge from a terminal to    ``/t`` on the middle
                atom; ``@AL1``/``@AL2``                              its substituent             atom
                read
atropisomer     dropped, LOST                ``wU``/``wD`` on a      the same wedge              dropped, no record
                                             ring bond at a pivot
helical         dropped, LOST                ``wU``/``wD`` at a      the same wedge              dropped, LOST
                                             fjord atom
planar          dropped, LOST                ``wU``/``wD`` at the    the same wedge              dropped, LOST
                                             anchor
==============  ===========================  ======================  ==========================  ======================

The three axial-like kinds have no SMILES token, so CXSMILES carries them as wedges in the tail, read
without coordinates, and plain SMILES drops them with one ``smiles:stereo-not-written`` record each.
InChI has no layer for a helix or a planar unit and logs ``inchi:stereo-kind-not-represented``.  The
wedge rules per kind are in `Format support`_.  ``@SP``, ``@TB`` and ``@OH``
are read as unconfigured and logged LOST ``smiles:chiral-class-unsupported``.  The sample is
(+)-butan-2-ol (CID 444683), 2-methoxyphenyl(methyl)phenylphosphine (CID 4643316),
trans-but-2-ene (CID 62695), penta-2,3-diene (CID 136378),
6,6'-dimethylbiphenyl-2,2'-diol (CID 10198261), [6]helicene (CID 98863) and
[2.2]paracyclophane-4-carboxylic acid (CID 4614666), each configured and laid out:

.. testcode::

    from chython.core._core import write_smiles

    KINDS = [('tetrahedral C', 'C[C@H](O)CC'), ('tetrahedral P', 'COc1ccccc1[P@](C)c1ccccc1'),
             ('cis/trans', 'C/C=C/C'), ('allene', 'CC=[C@]=CC'),
             ('atropisomer', 'Cc1cccc(O)c1-c1c(C)cccc1O'), ('helical', 'c1ccc2c(c1)ccc1ccc3ccc4ccc5ccccc5c4c3c12'),
             ('planar', 'OC(=O)c1cc2ccc1CCc1ccc(cc1)CC2')]
    print(f"{'kind':14} {'CXSMILES':9} {'SMILES':7} {'MOL':6} InChI")
    for name, text in KINDS:
        m = smiles(text)
        unit = next(u for u in m.stereogenic_units() if u['kind'] or name.startswith('tetra'))
        if not m.parity_of(unit['anchor']):
            m.set_parity(unit['anchor'], 1)
        m.clean2d()
        flat = write_smiles(m, '!x')
        layers = ''.join(sorted({x[0] for x in m.inchi.split('/')[3:] if x[0] in 'btms'})) or '-'
        records = [r.rule for r in m.log if r.stage == 'inchi']
        print(f'{name:14} {smiles(str(m)) == m!s:9} {smiles(flat) == m!s:7} {mdl(mdl(m)) == m!s:6} {layers} {records}')

.. testoutput::

    kind           CXSMILES  SMILES  MOL    InChI
    tetrahedral C  True      True    True   mst []
    tetrahedral P  True      True    True   mst []
    cis/trans      True      True    True   b []
    allene         True      True    True   mst []
    atropisomer    True      False   True   - []
    helical        True      False   True   - ['inchi:stereo-kind-not-represented']
    planar         True      False   True   - ['inchi:stereo-kind-not-represented']

A trans-cycloalkene and an extended cis/trans chain do not survive MOL after ``clean2d()``; see
`Limits`_.


Axial signs on cumulenes
~~~~~~~~~~~~~~~~~~~~~~~~

For a chain of four consecutive double bonds the middle carbon carries the axial sign.
Chython also accepts a sign on another interior carbon of a perceived axis. It moves the sign
and its group to the midpoint and logs ``smiles:stereo-allene-recentred``. The two terminal
substituent pairs define the configuration. Exchanging the two pairs preserves the sign,
while exchanging the substituents at just one end reverses it.

.. testcode::

    axial = smiles('CC=[C@AL2]=C=C=CC |o9:2|')
    centred = smiles('CC=C=[C@@]=C=CC |o9:3|')
    print(axial == centred, axial.stereo_groups(), [r.rule for r in axial.log])
    print(smiles(str(axial)) == axial, axial == smiles('CC=C=[C@]=C=CC |o9:3|'))

.. testoutput::

    True {(2, 9): [(2, 6)]} ['smiles:stereo-allene-recentred']
    True False

The group accessor names this axis by its two terminals. Conflicting interior signs leave
the axis unconfigured and log ``smiles:stereo-allene-conflict``. A CXSMILES ``w:`` mark on
either terminal or any interior atom also leaves the axis unconfigured. It overrides a
drawn sign and logs ``smiles:cx-wavy-bond``.

The reader checks explicit classes against the perceived unit. Only ``@TH1`` and ``@TH2`` on
a tetrahedral unit and ``@AL1`` and ``@AL2`` on an axial cumulene specify configurations.


The three kinds
---------------

============  ====================  =====================  =========================================
Kind          Atom-member spelling  Bond-member spelling   Meaning
============  ====================  =====================  =========================================
absolute      ``STEABS``            ``STEBABS``            the configuration is as drawn
mixture       ``STERACn``           ``STEBRACn``           AND group *n*: both configurations present
relative      ``STERELn``           ``STEBRELn``           OR group *n*: one configuration, unknown which
============  ====================  =====================  =========================================

For an axis member, ``STERACn`` is used when the chain midpoint is an atom and ``STEBRACn`` when it
is a bond.  An atropisomer axis is written as an atom member on its anchor pivot, since the pivot bond
is single and a ``STEB*`` collection names double bonds; a helix, whose owners are not bonded, is
written as an atom member on its anchor fjord atom.

**STERAC maps to AND and STEREL maps to OR.** The two configurations in an AND group can
be enantiomers, as in racemic butan-2-ol, or diastereomers, as in an E/Z mixture.

.. testcode::

    butanol = 'C[C@H](O)CC'
    svg = grid([(smiles(butanol), ['no label', '(S), reliability unstated']),
                (smiles(butanol + ' |a:1|'), ['ABS', '(S), as drawn']),
                (smiles(butanol + ' |&1:1|'), ['AND', '(S) + (R), the racemate']),
                (smiles(butanol + ' |o1:1|'), ['OR', '(S) or (R), one of them'])])

.. figure:: images/stereo-kinds.svg
   :width: 640px

   Butan-2-ol under each kind.  An unlabelled sign is stored and compared, and states nothing about
   its reliability.


Anchor and owners
-----------------

A group is stored at its unit's **anchor** slot, one byte per slot, exactly as a parity is; the
converse holds equally: a byte at a slot is read as the collection of whatever unit anchors there.
pach's bond-group entry keys the collection on the unit's **owners** instead, and a decode resolves
owners back to the anchor once the unit table is built.  The two are not always the same atom.

=========================  ============================  =======================================
Unit                       Owners (how it is named)      Anchor (where the byte lives)
=========================  ============================  =======================================
tetrahedral centre         the centre                    the centre
cis/trans double bond      the two chain terminals       the lower terminal
extended cis/trans         the two chain terminals,      the lower terminal
                           which are not bonded
allene, cumulated even     the two chain terminals       the chain's midpoint ATOM, which is
                                                         neither owner
atropisomer axis           the two pivots                one pivot, not always the lower
helix                      the two fjord atoms, which    one fjord atom, not always the lower
                           are not bonded
planar unit                the substituted ring atom,    the owner
                           or the later C=C terminal
=========================  ============================  =======================================

.. testcode::

    units = [('centre', 'C[C@H](O)CC'), ('cis/trans', 'COC(=O)/C=C/C(=O)OC'),
             ('extended cis/trans', 'C/C=C=C=C/C'), ('allene', 'C[CH]=[C@]=[CH]C'),
             ('atropisomer axis', 'Cc1cccc(O)c1-c1c(C)cccc1O'),
             ('helix', 'c1ccc2c(c1)ccc1ccc3ccc4ccc5ccccc5c4c3c12')]
    cells = []
    for name, text in units:
        m = smiles(text)
        unit = next(u for u in m.stereo_units() if u['stereogenic'])
        if not unit['parity']:
            m.set_parity(unit['anchor'], 1)
        with m.edit() as e:
            e.set_stereo_group(unit['owners'], 3, 1)
        owners = unit['owners'] if isinstance(unit['owners'], tuple) else (unit['owners'],)
        cells.append((m, [name, f"owners {', '.join(map(str, owners))}", f"anchor {unit['anchor']}"]))
    svg = grid(cells, columns=3, ids=True)

.. figure:: images/stereo-units.svg
   :width: 720px

   One unit of each shape in AND 1, atoms numbered.  The label is drawn at the anchor; the
   allene's anchor is its middle atom, which is neither owner.

The anchor is a **slot choice**, not a name: a seal derives the unit table again, so an edit can move a
unit's anchor -- breaking the ring double bond at a biaryl pivot frees that pivot and the axis moves to
it -- and the group byte is migrated with it.  Owners are constitution and survive that, which is why a
wire keys on them.

``stereo_groups()`` spells a one-owner unit as an ``int`` and a two-owner unit as an ascending pair,
and ``bond_stereo_groups()`` is the pair-spelled subset of the same dict -- a view, not a namespace.
``stereo_group_anchor_of(element)`` converts either spelling to the anchor, which is what a format
whose member list is atom-only needs.

A collection stated on an axis is a collection, so both readers see it:

.. testcode::

    from chython import smiles

    mol = smiles('COC(=O)/C=C\\C(=O)OC')
    with mol.edit() as e:
        e.set_bond_stereo_group(5, 6, 2, 1)
    print(mol.stereo_groups())
    print(mol.bond_stereo_groups())
    print(mol.stereo_group_anchor_of((5, 6)))

.. testoutput::

    {(2, 1): [(5, 6)]}
    {(2, 1): [(5, 6)]}
    5


Group ids are labels
--------------------

An id identifies a collection within one record and carries no meaning across records: it is
not a rank, not a count, and two records' ``OR 1`` are unrelated.  Three consequences:

- An id above 63 read from a file is renumbered to the lowest free id of its kind rather than
  dropped, and dropped only when all 63 ids of that kind are already taken.
- There is **one** id space.  A centre and an axis in ``AND 1`` are one collection with two members.
  V3000 spells the two halves ``STERAC1`` and ``STEBRAC1``, so a file that used both for two different
  mixtures has them renumbered apart on read, and an AND or OR collection that needs both spellings is
  split on write with its bond half renumbered (ABS carries no id, so it never splits).  Both are
  logged.
- ``canonical_stereo_groups()`` and ``canonical_bond_stereo_groups()`` assign the ids a caller should
  compare, ranking by member count and then by members' refinement classes ascending.
  ``canonical_bond_stereo_groups()`` is the pair-spelled view of ``canonical_stereo_groups()`` and
  shares its ids.

Ids, like an AND phase, are stored and written as stored: two records differing in them but not in meaning
are equal after ``canonicalize_stereo_groups()`` (`What identity includes`_).  The samples on this page read
such records through ``canonical``:

.. testcode::

    def canonical(text):
        """`text` read and canonicalized: its meaning, by the explicit rewrite."""
        m = smiles(text)
        m.canonicalize_stereo_groups()
        return m

.. testcode::

    diols = 'C[C@H](O)CC.C[C@H](N)CC'
    cells = [(canonical(f'{diols} |{tail}|'), [tail, note]) for tail, note in [('o1:1,o2:6', 'two pure isomers'),
                                                                           ('o2:1,o1:6', 'the same two'),
                                                                           ('o1:1,6', 'as drawn or both inverted')]]
    first = cells[0][0]
    svg = grid([(m, [*lines, f'== first: {m == first}']) for m, lines in cells], columns=3)

.. figure:: images/stereo-ids.svg
   :width: 640px

   Swapped ids state the same two isomers.  One OR group over both centres is another
   record: the two are as drawn or both inverted, never one of each.


What identity includes
----------------------

``stereogenic_units()`` describes the drawn configuration. A sign can also matter in a different
group phase, in a reading of an unlabelled neighbour, or together with another sign on a ring.
``canonical_bytes``, ``hash(mol)``, ``mol == other`` and ``str(mol)`` preserve such signs.
For isobutane the three methyl groups are equivalent in every reading. The writer omits its
spurious sign and reports ``smiles:stereo-not-stereogenic`` when given a log.

.. testcode::

    print(smiles('C[C@H](C)C') == smiles('CC(C)C'), str(smiles('C[C@H](C)C')))

.. testoutput::

    True C(C)(C)C

**Record identity includes stored collections.** Comparison and CXSMILES take the kind, id and
membership of an ABS, OR or AND group and the phase of its drawn signs into account. Even a label
on an unconfigured site is part of the record. Use ``canonicalize_stereo_groups()`` to drop dead
labels and choose one spelling of an equivalent mixture (`Storing the canonical labelling`_).
The last column uses the ``canonical`` helper from `Group ids are labels`_. For exact recovery of
stored parities and wedges through Chython's CXSMILES reader, see the ``p`` format in :doc:`pach`.

==================================================  ========  ==========================
Pair                                                ``==``    after ``canonical``
==================================================  ========  ==========================
``C[C@H](O)CC |&1:1|`` and ``C[C@H](O)CC``           False     False
``C[C@H](O)CC |&1:1|`` and ``C[C@H](O)CC |o1:1|``    False     False
``C[C@H](O)CC |a:1|`` and ``C[C@H](O)CC``            False     False
``...|o1:1,o2:3|`` and ``...|o2:1,o1:3|``            False     True
==================================================  ========  ==========================

An explicit ABS label asserts the absolute configuration. An unlabelled sign leaves its reliability
unstated. A **dead** member contributes no configuration and the rewrite drops it. If inverting
all members of a group always gives back the same isomer, the group can be written as ABS.
For meso-pentane-2,4-diol, ``C[C@H](O)C[C@H](O)C``, the labels ``|&1:1,4|``, ``|o1:1,4|`` and
``|a:1,4|`` all canonicalize to ``|a:1,4|``. The unlabelled drawing remains distinct.
``|&1:1,&2:4|`` lets either centre invert independently and keeps both groups.

Two signs on a ring may together impose a constraint. On cyclopropane-1,2,3-triol a trans pair
excludes the all-cis isomer, even with the third centre open. When all three centres are signed
and one OH is on the opposite face to the other two, either of the repeated faces can be omitted.
Omitting both would admit the all-cis isomer. In the example the whole group is equivalent to ABS.

.. testcode::

    mixed = canonical('O[C@H]1[C@H](O)[C@H]1O |&63:1,2,4|')
    trans_pair = canonical('OC1[C@H](O)[C@H]1O |a:2,4|')
    all_cis = canonical('O[C@H]1[C@@H](O)[C@H]1O |a:1,2,4|')
    print(mixed == trans_pair, mixed == all_cis, mixed)
    print(smiles(str(mixed)) == mixed, mixed.canonicalize_stereo_groups())

.. testoutput::

    True False C1(O)[C@H](O)[C@H]1O |a:2,4|
    True False

With a cis pair and the third centre open, both isomers are possible. In one AND group the
pair represents both phases together, giving a mixture of the two isomers.

On a meso core whose fusion is fixed, a group on the equivalent bridgeheads with the centre between them open
and the same group on that centre alone name one relative configuration, written on the centre:
``NC1[C@H]2CNC[C@@H]12 |&1:2,6|`` and ``N[C@H]1C2CNCC12 |&1:1|`` are both the exo and endo mixture of
6-amino-3-azabicyclo[3.1.0]hexane, and under ``o1`` either is the unlabelled compound.  Where a trans fusion
exists, as in bicyclo[4.1.0]heptane, the pair also states the fusion and the two stay apart.
``mol.stereo_is_live(x)`` checks whether the record retains a sign at an atom or axis.
``mol.live_stereo_groups()`` reports the collections paired with the drawn signs, using canonical
ids. ``mol.dead_stereo_groups()`` reports excluded members under their stored ids. These calls
leave the molecule unchanged. The explicit rewrite can also move signs and labels.

.. testcode::

    racemate = smiles('C[C@H](O)CC |&1:1|')
    print(racemate == smiles('C[C@H](O)CC'), smiles('C[C@H](O)CC |a:1|') == smiles('C[C@H](O)CC'))

.. testoutput::

    False False

.. testcode::

    pair, centre = canonical('NC1[C@H]2CNC[C@@H]12 |&1:2,6|'), canonical('N[C@H]1C2CNCC12 |&1:1|')
    assert canonical('N[C@H]1[C@H]2CNC[C@@H]12 |&1:2,6|') == centre
    print(pair == centre, str(pair), pair == canonical('NC1C2CNCC12'))

.. testoutput::

    True C1NCC2[C@@H](N)C12 |&1:4| False

.. testcode::

    print(str(smiles('CC(O)CC |o1:1|')), str(smiles('CCCC |a:1|')), str(smiles('C[C@H](C)C |&1:1|')))
    print(str(canonical('CC(O)CC |o1:1|')), str(canonical('CCCC |a:1|')), str(canonical('C[C@H](C)C |&1:1|')))
    print(smiles('CC(O)CC |o1:1|').stereo_groups(), smiles('CC(O)CC |o1:1|').live_stereo_groups())

.. testoutput::

    C(C)C(O)C |o1:2| C(C)CC |a:2| C(C)(C)C |&1:0|
    C(C)C(O)C C(C)CC C(C)(C)C
    {(2, 1): [2]} {}

Depiction draws what is stored, so a sign on a unit that is not stereogenic is drawn as a wedge that
identity ignores; the figure compares each record, canonicalized, with its unlabelled drawing.

.. testcode::

    cells = []
    for text, plain, note in [('C[C@H](C)O', 'CC(C)O', 'a sign, no stereogenic unit'),
                              ('CC(O)CC |o1:1|', 'CC(O)CC', 'an OR on an open centre'),
                              ('C[C@H](O)C[C@H](O)C |&1:1,4|', 'C[C@H](O)C[C@H](O)C', 'a meso pair in one group'),
                              ('C[C@H](O)C[C@H](O)C |&1:1,&2:4|', 'C[C@H](O)C[C@H](O)C', 'the pair split in two')]:
        m = canonical(text)
        cells.append((m, [note, text.split()[-1] if '|' in text else text, f'== unlabelled: {m == canonical(plain)}']))
    svg = grid(cells, columns=4)

.. figure:: images/stereo-dead.svg
   :width: 640px

   Each record compared with its unlabelled drawing.  The meso pair in one group states the drawn
   diastereomer, as ABS does, and the split pair states more; the two labels on unconfigured or
   non-stereogenic units state nothing.

Atropisomer axes
----------------

A biaryl bond is an axis when the hindrance at its four ortho positions reaches a bar set by the two rings
it joins.  Each ortho position scores by size, and the four are summed:

====  ===========================================================================================
size  ortho position
====  ===========================================================================================
0     C-H; ring N, with or without H; ring O
1     F; C≡N, C≡C; exocyclic =O; OR; ring S; a fusion atom whose fused five-ring neighbour is an
      aromatic CH, NH or N
2     OH; NH2; C=O carbon; Cl, Br; CH3; aryl; CF3; a fusion atom whose fused five-ring neighbour is
      substituted or sp3; quinolin-8-yl's peri N
3     CH2R (a bridge or macrocycle linker included), iPr, cyclopropyl, tBu; I; NR2; the peri
      position of a fused six-ring (1-naphthyl, quinolin-4-yl)
====  ===========================================================================================

=========================  ===  ======================  ===
ring pair, by pivot        bar  ring pair               bar
=========================  ===  ======================  ===
6C-6C                      5    5C-6C                   7
6C-6N, 5C-6N, 6N-6N        8    5N-6C (N-aryl azoles)   9
5C-5C                      9    5C-5N, 5N-5N, 5N-6N     10
=========================  ===  ======================  ===

The bars are where a relaxed MMFF94 rotation scan, corrected against measured barriers of biphenyl,
2,2'-dimethylbiphenyl, 1,1'-binaphthyl and BINOL, reaches LaPlante class 2, about 20 kcal/mol: an axis that
holds its configuration for hours at room temperature.  The rule is topological; no force field runs.  A
bridge of four atoms or fewer holds the rings coplanar (fluorene, 9,10-dihydrophenanthrene) and makes no
axis; a longer bridge is an ortho substituent.  An axis is then stereogenic only when each end is
unsymmetric about it.

.. testcode::

    for name, text in (('2,2\'-dimethylbiphenyl', 'Cc1ccccc1-c1ccccc1C'),
                       ('2,6-dimethyl-2\'-chlorobiphenyl', 'Cc1cccc(C)c1-c1ccccc1Cl'),
                       ('1,1\'-binaphthyl', 'c1ccc2c(c1)cccc2-c1cccc2ccccc12')):
        print(name, [u['owners'] for u in smiles(text).stereo_units() if u['kind'] == 3])

.. testoutput::

    2,2'-dimethylbiphenyl []
    2,6-dimethyl-2'-chlorobiphenyl [(8, 9)]
    1,1'-binaphthyl [(10, 11)]

Coupled bridgeheads
-------------------

The two bridgeheads of a short-bridged bicycle are one stereo choice: its bridges are too short for
in/out isomers, so both are *out* and one sign implies the other.

=======  ================================================  ==========================================
Family   Bridges                                           Instances
=======  ================================================  ==========================================
bridged  every bridge 1-3 atoms                            camphor, cocaine, pinenes, tropine
fused    one zero bridge, the other two 1 and 1-3, or 2    bicyclo[1.1.0]butane, [3.1.0]hexane,
         and 2 atoms                                       ladderanes
=======  ================================================  ==========================================

A trans-fused 3/6 or 4/5 bicycle is made but strained -- trans-bicyclo[4.1.0]heptane and [3.2.0]heptane --
so its two signs stay free and ``audit_stereo`` warns ``fused-strained``.

=========================================================  ==========================================
Rule                                                       Instance
=========================================================  ==========================================
one signed bridgehead states its partner too, and the      camphor signed at C1 alone is (+)-camphor
writer writes both
two signs no out,out bicycle realises read as unknown in   camphor with C4 inverted is camphor
identity and on write; identity, SMILES and InChI log      unsigned; the stored drawing is kept
``stereo:bridgehead-unrealisable`` once
``validate_stereo()`` clears such a pair, or with          the cleared pair, or the racemate of
``recover_racemate`` reads it as the racemate              (+)-camphor
a set whose inversion restates the molecule states         adamantane signed out,out is adamantane
nothing
a set is one element: it takes the strongest label of      canonicalized, ``|&1:4|`` and
its signed members -- AND, OR, ABS, none -- two groups     ``|a:1,&1:4|`` on camphor are
of one kind on it merge, and the rewrite writes it on      ``|&1:1,4|``, written so
every member
a nitrogen bridgehead of a bridged bicycle is a            Tröger's base; indolizidine's fused N
lone-pair centre; a fused one is not                       inverts
=========================================================  ==========================================

``stereo_units()`` names the other anchors of a unit's set under ``coupled``, ``()`` for a free unit.
InChI is written from the same reading, so equal drawings write one InChI; a set that states nothing
writes ``?``, as PubChem's (2R)-bicyclo[2.2.2]octane-2-carboxylic acid (CID 6928769) does in
``/t6?,7?,8-``.

.. testcode::

    camphor = smiles('C[C@@]12CC[C@@H](C1(C)C)CC2=O')
    half, inverted = smiles('C[C@@]12CCC(C1(C)C)CC2=O'), smiles('C[C@@]12CC[C@H](C1(C)C)CC2=O')
    print(half == camphor, str(half))
    print(inverted == smiles('CC12CCC(C1(C)C)CC2=O'), [r.rule for r in inverted.log])
    print(str(canonical('C[C@@]12CC[C@@H](C1(C)C)CC2=O |&1:1|')), camphor.unit_of(2)['coupled'])

.. testoutput::

    True C1[C@H]2CC[C@@](C)(C1=O)C2(C)C
    True ['stereo:bridgehead-unrealisable']
    C1[C@@H]2CC[C@](C)(C1=O)C2(C)C |&1:1,4| (5,)

.. testcode::

    camphor = smiles('C[C@@]12CC[C@@H](C1(C)C)CC2=O')
    cells = []
    for text, note in [('C[C@@]12CC[C@@H](C1(C)C)CC2=O', '(+)-camphor, both signed'),
                       ('C[C@@]12CCC(C1(C)C)CC2=O', 'C1 signed alone'),
                       ('C[C@@]12CC[C@H](C1(C)C)CC2=O', 'C4 inverted'),
                       ('CC12CCC(C1(C)C)CC2=O', 'unsigned')]:
        m = smiles(text)
        cells.append((m, [note, f'== (+)-camphor: {m == camphor}', f'coupled {m.unit_of(2)["coupled"]}']))
    svg = grid(cells, columns=4, ids=True)

.. figure:: images/stereo-bridgehead.svg
   :width: 640px

   Camphor (CID 2537).  C2 and C5 are one choice: one sign states both, two signs no out,out bicycle
   realises state neither, and the inverted drawing equals the unsigned one.

The unrealisable record is logged once per molecule, at stage ``stereo``, whichever answer asks first;
the stored parities are kept as drawn:

.. testcode::

    bad = smiles('C[C@@]12CC[C@H](C1(C)C)CC2=O')
    str(bad), hash(bad), bad == camphor, bad.inchi
    print([(r.rule, r.severity, r.stage) for r in bad.log], bad.parity_of(2), bad.parity_of(5))

.. testoutput::

    [('stereo:bridgehead-unrealisable', 'lost', 'stereo')] 1 2

``validate_stereo()`` gives an unsigned stereogenic unit alone in an AND group a sign and keeps the
group. Either sign represents both configurations. The repair logs ``stereo:racemate-unsigned``,
including for an E/Z mixture. An unsigned member sharing its group stays unsigned because its
relation to the other members is unknown.

An unrealisable pair whose signed members are all in AND groups holding nothing else is stated racemic,
and its relation to the rest of the molecule is stated by nothing, so either realisable signing says the
same: ``validate_stereo()`` heals it into the lowest of those groups, logged REPAIRED
``stereo:bridgehead-racemate``.  An AND group shared with another centre is not healed by default -- for a
norbornene imide the choice would put the imide exo or endo.

Any other unrealisable pair ``validate_stereo()`` clears from the stored molecule and logs the same rule, so the drawing no longer carries what no bicycle builds.  A drawer who signed both
bridgeheads that way most likely meant the racemate; ``recover_racemate=True`` reads it so, giving the
pair its realisable signing in a new AND group, logged REPAIRED ``stereo:bridgehead-racemate``:

.. testcode::

    cleared, recovered = smiles('C[C@@]12CC[C@H](C1(C)C)CC2=O'), smiles('C[C@@]12CC[C@H](C1(C)C)CC2=O')
    print(cleared.validate_stereo(), cleared == smiles('CC12CCC(C1(C)C)CC2=O'))
    print(recovered.validate_stereo(recover_racemate=True), str(recovered))
    print([(r.rule, r.severity) for r in recovered.log if r.rule == 'stereo:bridgehead-racemate'])

.. testoutput::

    [2, 5] True
    [] C1[C@H]2CC[C@@](C)(C1=O)C2(C)C |&1:1,4|
    [('stereo:bridgehead-racemate', 'repaired')]

A nitrogen bridgehead of a bridged bicycle couples the same way.  Quinine (CID 3034034) is drawn with
its quinuclidine nitrogen unsigned; the writer states the sign the bicycle implies, and the other sign
is unrealisable, so it clears the pair:

.. testcode::

    quinine = smiles('COc1ccc2nccc([C@@H](O)[C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)c2c1')
    print(str(quinine), quinine.parity_of(18), quinine.unit_of(18)['coupled'])
    impossible = smiles(str(quinine).replace('[N@@]', '[N@]'))
    print(str(impossible), [r.rule for r in impossible.log])
    print(impossible == smiles(str(quinine).replace('[N@@]', 'N').replace('[C@H]2', 'C2')))

.. testoutput::

    C1C[C@H]2C[C@@H]([C@@H](c3ccnc4ccc(cc34)OC)O)[N@@]1C[C@@H]2C=C 0 (15,)
    C1CC2C[C@@H]([C@@H](c3ccnc4ccc(cc34)OC)O)N1C[C@@H]2C=C ['stereo:bridgehead-unrealisable']
    True


Spiro centres and alkylidene terminals
--------------------------------------

The spiro atom of a 2,6-disubstituted spiro[3.3]heptane or a 3,9-disubstituted spiro[5.5]undecane, and
the C=C of a 4-substituted cyclohexylidene, are the axis of an axially chiral molecule whose far ends are
centres.  Each is a stereo unit of its own -- a tetrahedral spiro atom, a cis/trans bond -- and so is
each terminal, and all of them are stereogenic.

======================================================  ====================================================
Rule                                                    Instance
======================================================  ====================================================
a terminal's sign counts only when the axis is          both acid carbons of spiro[3.3]heptane-2,6-
configured: the spiro centre, or the C=C; the rewrite   dicarboxylic acid signed, the spiro atom not, is
drops it                                                the unsigned compound once canonicalized
with the axis signed, every sign is written and         inverting one acid carbon gives the enantiomer;
compared                                                inverting both is the same compound
======================================================  ====================================================

.. testcode::

    SPIRO = 'OC(=O)[C%sH]1C[C%s]2(C[C%sH](C(=O)O)C2)C1'        # C3, the spiro C5 and C7, 0 unsigned
    plain = canonical(SPIRO % ('', '', ''))
    drawn = canonical(SPIRO % ('@', '@', '@'))
    print(f"{'C3 C5 C7':12} {'== plain':9} {'== @ @ @':9} str")
    for signs in [('@', '', '@'), ('@', '', '@@'), ('@', '@', '@'), ('@', '@', '@@'), ('@@', '@', '@@')]:
        m = canonical(SPIRO % signs)
        print(f"{' '.join(x or '0' for x in signs):12} {m == plain!s:9} {m == drawn!s:9} {m}")

.. testoutput::

    C3 C5 C7     == plain  == @ @ @  str
    @ 0 @        True      False     OC(=O)C1CC2(CC(C(=O)O)C2)C1
    @ 0 @@       True      False     OC(=O)C1CC2(CC(C(=O)O)C2)C1
    @ @ @        False     True      OC(=O)[C@@H]1C[C@]2(C[C@@H](C(=O)O)C2)C1
    @ @ @@       False     False     OC(=O)[C@@H]1C[C@]2(C[C@H](C(=O)O)C2)C1
    @@ @ @@      False     True      OC(=O)[C@@H]1C[C@]2(C[C@@H](C(=O)O)C2)C1

The cyclohexylidene's axis is its C=C, configured here through ``set_parity`` on its anchor:

.. testcode::

    ACID = 'C[C%sH]1CCC(=CC(=O)O)CC1'                     # the C=C is anchored at atom 5
    plain = canonical(ACID % '')
    terminal = canonical(ACID % '@')
    axis = smiles(ACID % '@')
    axis.set_parity(5, 1)
    axis.canonicalize_stereo_groups()
    print(terminal == plain, str(terminal))
    print(axis == plain, str(axis))

.. testoutput::

    True C(C(O)=O)=C1CCC(C)CC1
    False C(/C(O)=O)=C/1\CC[C@H](C)CC1

.. testcode::

    unsigned = canonical(SPIRO % ('', '', ''))
    cells = []
    for signs, note in [(('@', '', '@'), 'terminals signed'), (('@', '@', '@'), 'spiro atom signed too')]:
        m = canonical(SPIRO % signs)
        cells.append((m, [note, f'== unsigned: {m == unsigned}']))
    cells += [(terminal, ['terminal signed', f'== unsigned: {terminal == plain}']),
              (smiles(str(axis)), ['C=C configured too', f'== unsigned: {axis == plain}'])]
    svg = grid(cells, columns=4)

.. figure:: images/stereo-spiro.svg
   :width: 640px

   Spiro[3.3]heptane-2,6-dicarboxylic acid (CID 240836) and (4-methylcyclohexylidene)acetic acid
   (CID 4169398).  A terminal's sign states nothing until the axis between the terminals is configured.

Signs inside a group
--------------------

- **AND** includes both the drawn configuration and the configuration obtained by inverting every
  member together. The rewrite stores one canonical phase. Inverting just some members can change
  the mixture. With a single member, either sign gives the same result after canonicalization.
  For example, ``C[C@H](O)CC |&1:1|`` and ``C[C@@H](O)CC |&1:1|`` both give racemic butan-2-ol.
- **OR** specifies a single isomer with uncertain absolute configuration. Chython keeps the drawn
  phase to distinguish isolated isomers. Even a one-member OR group keeps its sign.

When a group covers every chiral unit, inverting the group gives the mirror image. A meso form
superimposes on its mirror image. A twofold rotation axis alone does not establish that symmetry.
For example, trans-cyclohexane-1,2-diol is chiral and the two OR drawings distinguish its enantiomers.

================================================================  ======  ======  =============
Pair, second drawing with every group member's sign inverted      ``&1``  ``o1``  ``*1`` = none
================================================================  ======  ======  =============
butan-2-ol ``C[C@H](O)CC |*1:1|``                                 True    False   False
pseudoephedrine ``C[C@H](NC)[C@@H](O)c1ccccc1 |*1:1,4|``          True    False   False
trans-cyclohexane-1,2-diol ``O[C@@H]1CCCC[C@H]1O |*1:1,6|``       True    False   False
cis-cyclohexane-1,2-diol ``O[C@@H]1CCCC[C@@H]1O |*1:1,6|``, meso  True    True    False
================================================================  ======  ======  =============

Each pair is compared canonicalized.  ``*1`` stands for the group in the column; ``*1`` = none compares the
labelled drawing with the unlabelled one under ``&1``, ``o1`` and ``a`` alike.  Unlabelled is unknown, so a label is never the unlabelled
drawing, the meso form's included: there the three kinds state one thing, the drawn diastereomer, and are
written ``|a:...|``.  Inverting one member of a two-member group is unequal under both kinds:
pseudoephedrine becomes ephedrine.

.. testcode::

    import re

    def inverted(text):
        """Swap the tetrahedral signs in these examples."""
        return re.sub(r'@@?', lambda sign: '@' if sign[0] == '@@' else '@@', text)

    for kind in ('&1', 'o1'):
        drawn = f'C[C@H](NC)[C@@H](O)c1ccccc1 |{kind}:1,4|'
        print(kind, canonical(drawn) == canonical(inverted(drawn)), str(canonical(drawn)))
    cis = 'O[C@@H]1CCCC[C@@H]1O'
    labelled = {str(canonical(f'{cis} |{kind}:1,6|')) for kind in ('&1', 'o1', 'a')}
    print(labelled, canonical(f'{cis} |&1:1,6|') == canonical(cis))

.. testoutput::

    &1 True N([C@H](C)[C@@H](c1ccccc1)O)C |&1:1,3|
    o1 False N([C@@H](C)[C@H](c1ccccc1)O)C |o1:1,3|
    {'C1C[C@@H]([C@H](O)CC1)O |a:2,3|'} False

.. testcode::

    cells = []
    for name, text in [('butan-2-ol', 'C[C@H](O)CC |*1:1|'),
                       ('pseudoephedrine', 'C[C@H](NC)[C@@H](O)c1ccccc1 |*1:1,4|'),
                       ('trans-cyclohexane-1,2-diol', 'O[C@@H]1CCCC[C@H]1O |*1:1,6|'),
                       ('cis-cyclohexane-1,2-diol', 'O[C@@H]1CCCC[C@@H]1O |*1:1,6|')]:
        for kind in ('&1', 'o1'):
            one, other = canonical(text.replace('*1', kind)), canonical(inverted(text).replace('*1', kind))
            cells += [(one, [name, kind]), (other, [f'{kind} inverted', f'== drawn: {one == other}'])]
    svg = grid(cells, columns=4)

.. figure:: images/stereo-signs.svg
   :width: 640px

   Inverting a whole AND group leaves its meaning unchanged. In these examples the inverted OR
   drawing is the other isomer unless the molecule is meso.

**An AND group on a double bond states both geometries.**  Its two phases are E and Z, so dimethyl
maleate in ``AND 1`` and dimethyl fumarate in ``AND 1`` are one E + Z mixture and, canonicalized, write one
string, in the canonical phase.  An OR group on a double bond keeps its drawn geometry, as on a centre.

.. testcode::

    #: dimethyl maleate laid out cis by hand, atoms as numbered in 'COC(=O)/C=C\C(=O)OC'
    CIS = {1: (-1, 2.598), 2: (-.5, 1.732), 3: (-1, .866), 4: (-2, .866), 5: (-.5, 0),
           6: (.5, 0), 7: (1, .866), 8: (2, .866), 9: (.5, 1.732), 10: (1, 2.598)}


    def maleate(tail=''):
        m = smiles(f'COC(=O)/C=C\\C(=O)OC {tail}'.strip())
        with m.edit() as e:
            for n, (x, y) in CIS.items():
                e.set_xy(n, x, y)
        return m


    fumarate = canonical('COC(=O)/C=C/C(=O)OC |&1:4|')
    mixture = maleate('|&1:4|')
    mixture.canonicalize_stereo_groups()
    cells = [(maleate(), ['dimethyl maleate', 'Z']), (smiles('COC(=O)/C=C/C(=O)OC'), ['dimethyl fumarate', 'E']),
             (maleate('|&1:4|'), ['maleate, &1', 'Z + E', f'== fumarate &1: {mixture == fumarate}']),
             (fumarate, ['fumarate, &1', 'E + Z', f'str: {fumarate}'])]
    svg = grid(cells, columns=4)

.. figure:: images/stereo-and-cis-trans.svg
   :width: 640px

   Maleate and fumarate, plain and in AND 1.  The maleate is laid out by hand.

``canonical_bond_stereo_group_ambiguities()`` reports two groups the colouring cannot
separate, and it errs toward reporting: a caller may be told two ids are unreliable where
the molecule's symmetry could not in fact exchange them.  A caller loses a guarantee and
never gets a wrong answer.


Racemates and relative stereo: pitfalls
---------------------------------------

Each row is one pair the sample below compares canonicalized, as ``canonical`` reads it; ``str`` is what
each side then writes.  Read and not rewritten, two different spellings are two records.

===  ===============================================  ======  ===============================================
Row  Pitfall                                          ``==``  Reading
===  ===============================================  ======  ===============================================
1    a one-member ``&1`` on either enantiomer         True    racemic butan-2-ol from both drawings; the sign
                                                              is written in one canonical phase
2    ``&1`` on an unsigned centre                     True    a dead member: the record is the unsigned one
3    ``&1`` against the unsigned drawing              False   a racemate is a statement; no sign is not one
4    two AND groups in one component, one member      True    each centre is racemic on its own, so all four
     inverted                                                 isomers are present either way
5    the same record against the unsigned drawing     False
6    one AND group over both centres, one member      False   the pseudoephedrine racemate against the
     inverted                                                 ephedrine one
7    OR on one centre, the two enantiomers            False   OR keeps its sign: two isolated isomers
8    explicit ABS against no label                    False   an explicit ABS label is identity
9    no label against ``o1``                          False   no label states the sign with unknown
                                                              reliability, which is neither ABS nor OR
10   no label against the unsigned drawing            False   an unlabelled sign is stored and compared
===  ===============================================  ======  ===============================================

Rows 4 to 6 are (+)-pseudoephedrine, ``C[C@H](NC)[C@@H](O)c1ccccc1`` (CID 7028).

.. testcode::

    PE = 'C[C@H](NC)[C@%sH](O)c1ccccc1'                 # '' inverts C4, '@' keeps it
    PAIRS = [('C[C@H](O)CC |&1:1|', 'C[C@@H](O)CC |&1:1|'), ('CC(O)CC |&1:1|', 'CC(O)CC'),
             ('C[C@H](O)CC |&1:1|', 'CC(O)CC'), (PE % '@' + ' |&1:1,&2:4|', PE % '' + ' |&1:1,&2:4|'),
             (PE % '@' + ' |&1:1,&2:4|', 'CC(NC)C(O)c1ccccc1'), (PE % '@' + ' |&1:1,4|', PE % '' + ' |&1:1,4|'),
             ('C[C@H](O)CC |o1:1|', 'C[C@@H](O)CC |o1:1|'), ('C[C@H](O)CC |a:1|', 'C[C@H](O)CC'),
             ('C[C@H](O)CC', 'C[C@H](O)CC |o1:1|'), ('C[C@H](O)CC', 'CC(O)CC')]
    for row, (left, right) in enumerate(PAIRS, 1):
        a, b = canonical(left), canonical(right)
        print(f'{row:<2} {a == b!s:5} {a!s:40} {b}')

.. testoutput::

    1  True  C(C)[C@H](O)C |&1:2|                     C(C)[C@H](O)C |&1:2|
    2  True  C(C)C(O)C                                C(C)C(O)C
    3  False C(C)[C@H](O)C |&1:2|                     C(C)C(O)C
    4  True  N([C@H](C)[C@H](c1ccccc1)O)C |&1:3,&2:1| N([C@H](C)[C@H](c1ccccc1)O)C |&1:3,&2:1|
    5  False N([C@H](C)[C@H](c1ccccc1)O)C |&1:3,&2:1| N(C(C)C(c1ccccc1)O)C
    6  False N([C@H](C)[C@@H](c1ccccc1)O)C |&1:1,3|   N([C@H](C)[C@H](c1ccccc1)O)C |&1:1,3|
    7  False C(C)[C@@H](O)C |o1:2|                    C(C)[C@H](O)C |o1:2|
    8  False C(C)[C@@H](O)C |a:2|                     C(C)[C@@H](O)C
    9  False C(C)[C@@H](O)C                           C(C)[C@@H](O)C |o1:2|
    10 False C(C)[C@@H](O)C                           C(C)C(O)C


Storing the canonical labelling
-------------------------------

``str(mol)`` writes the stored collections and signs.  ``mol.canonicalize_stereo_groups()`` is the explicit
rewrite to the canonical labelling of their meaning; every writer, ``stereo_groups()``, ``to_bytes()`` and
pach then carry it, and ``==``, ``hash``, ``canonical_bytes`` and ``str(mol)``, which follow the stored
labels, move with it.  It returns whether anything changed, and a second call returns False.  A record with
no collection is rewritten too: a sign that states nothing beside an open partner is dropped.

=====================  =====================================================================
Step                   Rewrite
=====================  =====================================================================
dead members           dropped, with their parity where the unit is not stereogenic
relabelling            the least labelling of the same meaning
AND phase              each AND collection inverted into its canonical phase
ids                    OR and AND ids numbered canonically per kind
=====================  =====================================================================

Ids and phases follow the order in which ``str(mol)`` writes the result, so the string reads back
in canonical form. Inverting a unit reverses its wedges. An ``R`` or ``S`` determined by constitution
and isotope mass reverses with it. When a ranking depends on other configurations, Chython
recomputes the stored descriptor even if only a neighbour changed phase. It drops and logs a
descriptor the new phase cannot support and a wedge on a unit left unconfigured.
``live_stereo_groups()`` gives the labelling the rewrite would keep against the stored signs.
The canonical form may hold an AND collection in its other phase to state fewer labels, as on
``C[C@H](O)[C@H](O)[C@@H](O)C |&1:3,5|``, stored with C3 as ABS.

Two signs on a ring can specify a relative configuration. An ordinary sign at just one end
leaves cis and trans open and can be cleared. An AND group that inverts one end while the
other stays fixed states a mixture of both isomers. The canonical spelling keeps both ends
explicit so the mixture survives a round trip.

.. testcode::

    mixture = smiles('C[C@@H]1C[C@@H](C)C1 |a:3,&1:1|')
    mixture.canonicalize_stereo_groups()
    assert mixture.parity_of(2) and mixture.parity_of(4)
    assert smiles(str(mixture)) == mixture

Each changed atom is one INFO record on ``mol.log`` at stage ``stereo-groups``.  It is the last stage of
``canonicalize()``; ``canonicalize(stereo_groups=False)`` skips it, and ``ReactionContainer.canonicalize()``
skips it for every molecule, since a racemic input's drawn sign against the product's can tell retention
from inversion.

.. testcode::

    one, other = smiles('C[C@H](O)CC |&1:1|'), smiles('C[C@@H](O)CC |&2:1|')
    print(one == other, one.stereo_groups(), other.stereo_groups())
    print(one.canonicalize_stereo_groups(), other.canonicalize_stereo_groups(), other.canonicalize_stereo_groups())
    print(one.to_bytes() == other.to_bytes(), other.stereo_groups(), format(other, 'i'), str(other))

.. testoutput::

    False {(3, 1): [2]} {(3, 2): [2]}
    True True False
    True {(3, 1): [2]} C[C@@H](O)CC |&1:1| C(C)[C@H](O)C |&1:2|

.. testcode::

    def rewritten(m):
        """A copy of `m` after `canonicalize_stereo_groups()`, and the rules it logged."""
        after = m.copy()
        after.canonicalize_stereo_groups()
        return after, sorted({r.rule.split(':')[1] for r in after.log.by_stage('stereo-groups')})


    butanol = wedged('C[C@H](O)CC |&2:1|')
    butanol.assign_cip()
    pseudoephedrine = wedged('C[C@H](NC)[C@@H](O)c1ccccc1 |&1:1,4|')
    with pseudoephedrine.edit() as e:
        e.set_atom_cip(2, 'R')
    triol = wedged('C[C@@H](O)[C@H](O)[C@@H](O)C |&1:1,&2:5,o1:3|')
    cells = []
    for m in (butanol, pseudoephedrine, triol):
        after, rules = rewritten(m)
        cells += [(m, ['drawn']), (after, ['stored', ', '.join(rules)])]
    svg = grid(cells, columns=2, cip=True)

.. figure:: images/stereo-canonical.svg
   :width: 560px

   Before and after, stored R/S drawn.  Butan-2-ol: ``&2`` becomes ``&1`` in the other phase, its
   wedge and (S) inverted with it.  (1S,2S)-Pseudoephedrine: the other phase is (1R,2R), and the stored
   (R) on C2 becomes (S) with it.  The meso triol: C3 is dead, so its parity and its wedge are dropped.

The method moves signs, wedges and descriptors, never coordinates.  A double bond inverted into its
canonical phase keeps the geometry it was drawn with, so its parity and its coordinates disagree, and
depiction draws it crossed and logs ``depict:crossed-contradiction``.

.. testcode::

    after = maleate('|&1:4|')
    after.canonicalize_stereo_groups()
    log = []
    after.depict(log=log)
    cells = [(maleate('|&1:4|'), ['drawn', 'cis parity, cis coordinates']),
             (after, ['stored', 'trans parity, cis coordinates', *sorted({r.rule for r in log})])]
    svg = grid(cells, columns=2)

.. figure:: images/stereo-canonical-coordinates.svg
   :width: 480px

   Dimethyl maleate in AND 1, before and after.  The canonical phase is E; the coordinates
   are still Z.


Meso forms and pseudo-asymmetric centres
----------------------------------------

A meso form is its own mirror image.  Its centres are stereogenic -- inverting one gives another
compound -- while inverting all of them restates it, so every collection over all of them states the drawn
diastereomer as ABS does.  Unlabelled is unknown: the labelled meso form is not the unlabelled drawing.

==============================================  ==============================================================
Rule                                            meso-Tartaric acid (CID 447315)
==============================================  ==============================================================
the full inversion is the same compound         ``==`` its inversion is True; L-tartaric acid (CID 444305)
                                                inverted is D-tartaric acid
``&1``, ``o1`` or ``a`` over both centres       canonicalized, one compound written ``|a:...|``; not the
                                                unlabelled drawing
a collection over one centre                    live: ``|&1:0|`` is the meso form mixed with one enantiomer
``assign_cip()``                                R and S
==============================================  ==============================================================

A **pseudo-asymmetric** tetrahedral centre has one pair of enantiomorphic ligands. For example,
C3 of ribo-pentane-2,3,4-triol carries an OH, a hydrogen and two hydroxyethyl arms. Rule 5 ranks the
``R`` arm above the ``S`` arm. Reflecting the whole molecule reverses both the local configuration
and the order of those arms, so C3 keeps its lowercase descriptor. Inverting only C3 exchanges
``r`` and ``s``. If both arms have the same configuration, C3 has no descriptor.

.. testcode::

    MESO, L = '[C@@H]([C@@H](C(=O)O)O)(C(=O)O)O', '[C@@H]([C@H](C(=O)O)O)(C(=O)O)O'
    meso = smiles(MESO)
    print(meso == smiles(inverted(MESO)), smiles(inverted(L)) == smiles(L), str(meso))
    for tail in ('&1:0,1', 'o1:0,1', 'a:0,1', '&1:0'):
        m = canonical(f'{MESO} |{tail}|')
        print(f'{tail:7} {m == meso!s:5} {m}')
    meso.assign_cip()
    print([meso.atom(n).cip for n in (1, 2)])

.. testoutput::

    True False C([C@@H](O)[C@H](C(O)=O)O)(=O)O
    &1:0,1  False C([C@@H](O)[C@H](C(O)=O)O)(=O)O |a:1,3|
    o1:0,1  False C([C@@H](O)[C@H](C(O)=O)O)(=O)O |a:1,3|
    a:0,1   False C([C@@H](O)[C@H](C(O)=O)O)(=O)O |a:1,3|
    &1:0    False C(O)([C@H]([C@@H](C(O)=O)O)O)=O |&1:2|
    ['R', 'S']

.. testcode::

    ribo = 'C[C@H](O)[C@H](O)[C@H](O)C'
    triol = smiles(ribo)
    mirror = smiles(inverted(ribo))
    for m in (triol, mirror):
        m.assign_cip()
        print(m.atom_cips())

.. testoutput::

    {2: 'S', 4: 's', 6: 'R'}
    {2: 'R', 4: 's', 6: 'S'}

The middle carbon is atom 4 in Chython's atom numbering. The chain locant C3 counts only carbons.

.. testcode::

    cells = [(smiles(MESO), ['meso-tartaric acid', f'== inverted: {smiles(MESO) == smiles(inverted(MESO))}']),
             (smiles(L), ['L-tartaric acid', f'== inverted: {smiles(L) == smiles(inverted(L))}']),
             (meso, ['meso-tartaric acid', 'R, S']),
             (triol, ['ribo-pentane-2,3,4-triol', 'C3 pseudo-asymmetric (s)'])]
    style = DepictStyle.preset('screen').tuned(**{'label.annotation_rise': .24, 'label.pad': .20})
    svg = grid(cells, columns=4, cip=True, style=style)

.. figure:: images/stereo-meso.svg
   :width: 720px

   Tartaric acid and the triol illustrate two kinds of meso compound. The triol has a
   pseudo-asymmetric centre at C3.

The spiro carbon in 2,6-dichlorospiro[3.3]heptane has **two** pairs of paths whose
priorities reverse on reflection. Those two exchanges cancel each other. The local
configuration still reverses, so the descriptor at atom 4 changes from ``S`` to ``R``.
The first drawing is the example in IUPAC's *Blue Book*, P-93.5.3.5 (record ``VS298``).

.. testcode::

    spiro = 'Cl[C@H]1C[C@@]2(C[C@@H](Cl)C2)C1'
    left, right = smiles(spiro), smiles(inverted(spiro))
    assert left != right
    for m in (left, right):
        m.assign_cip()
        print(m.atom_cips())

.. testoutput::

    {2: 'R', 4: 'S', 6: 'R'}
    {2: 'S', 4: 'R', 6: 'S'}


Testing the symmetry
~~~~~~~~~~~~~~~~~~~~

For a meso compound the two mirror drawings superimpose by a symmetry of the **whole** structure.
In this traversal of butane-2,3-diol, identical SMILES signs give opposite configurations at the
two carbons. Labelling just one methyl carbon with carbon-13 prevents exchanging the two ends.
The inverted OR drawing then represents the other enantiomer. An AND group still includes both.

.. testcode::

    diol = 'C[C@H](O)[C@H](O)C'
    labelled_diol = '[13CH3][C@H](O)[C@H](O)C'
    for body in (diol, labelled_diol):
        for kind in ('a', 'o63', '&63'):
            text = body + f' |{kind}:1,3|'
            print(kind, canonical(text) == canonical(inverted(text)))

.. testoutput::

    a True
    o63 True
    &63 True
    a False
    o63 False
    &63 True


Handbook: pentane-2,3,4-triol
-----------------------------

Pentane-2,3,4-triol, ``CC(O)C(O)C(O)C``, is the smallest molecule where every rule above bites at once:
two constitutionally equivalent centres, C2 and C4, and between them a pseudo-asymmetric C3 that is
stereogenic only when C2 and C4 differ.  This section enumerates every drawing of it and every labelling
of every drawing, and prints what each states and what ``str()`` writes for it.  The helpers ``zigzag``
(the chain on one zigzag, each OH off it so every wedge sits on a C-O bond) and ``grid`` (one figure of
captioned cells at one scale) are in a hidden setup block of this page's source.

.. testsetup::

    from itertools import product


    def zigzag(text):
        """The triol on one zigzag with every OH off the chain, so each wedge sits on a C-O bond."""
        m = smiles(text)
        carbon = {n for n in m.atom_numbers if m.atom(n).atomic_symbol == 'C'}
        chain = [min(n for n in carbon if m.degree_of(n) == 1)]
        while len(chain) < 5:
            chain.append(next(n for n in m.neighbors_of(chain[-1]) if n in carbon and n not in chain))
        oxygen = {n: [o for o in m.neighbors_of(n) if o not in carbon] for n in chain}
        with m.edit() as e:
            for i, n in enumerate(chain):
                y = .5 * (i % 2)
                e.set_xy(n, .866 * i, y)
                for o in oxygen[n]:
                    e.set_xy(o, .866 * i, y + (1. if i % 2 else -1.))
        return m


The four stereoisomers
~~~~~~~~~~~~~~~~~~~~~~

The names use carbohydrate configurational prefixes. D and L are the two arabino enantiomers.
The CIP column numbers the carbon chain from left to right in the displayed SMILES.
``assign_cip()`` gives C3 a lowercase descriptor in the two meso forms.

==========  ============  ==================================  ======  =====================================
Name        CIP           SMILES                              Chiral  C3
==========  ============  ==================================  ======  =====================================
ribo        (2S,3s,4R)    ``C[C@H](O)[C@H](O)[C@H](O)C``      no      pseudo-asymmetric, ``s``
xylo        (2S,3r,4R)    ``C[C@H](O)[C@@H](O)[C@H](O)C``     no      pseudo-asymmetric, ``r``
D           (2R,4R)       ``C[C@@H](O)[C@H](O)[C@H](O)C``     yes     not stereogenic: its sign states nothing
L           (2S,4S)       ``C[C@H](O)[C@H](O)[C@@H](O)C``     yes     not stereogenic: its sign states nothing
==========  ============  ==================================  ======  =====================================

Eight sign combinations name four isomers: each meso form is its own mirror image, and D or L is
drawn with either sign at C3.

.. testcode::

    TRIOL = 'C[C%sH](O)[C%sH](O)[C%sH](O)C'           # C2, C3 and C4 are SMILES atoms 1, 3 and 5
    ISOMERS = {'ribo': ('@', '@', '@'), 'xylo': ('@', '@@', '@'), 'D': ('@@', '@', '@'), 'L': ('@', '@', '@@')}
    NAME = {str(smiles(TRIOL % signs)): name for name, signs in ISOMERS.items()}
    assert len(NAME) == 4
    expected = {'ribo': {2: 'S', 4: 's', 6: 'R'}, 'xylo': {2: 'S', 4: 'r', 6: 'R'},
                'D': {2: 'R', 6: 'R'}, 'L': {2: 'S', 6: 'S'}}
    for name, signs in ISOMERS.items():
        m = smiles(TRIOL % signs)
        m.assign_cip()
        assert m.atom_cips() == expected[name]


    def isomer(signs):
        return NAME[str(smiles(TRIOL % signs))]


    for signs in product(['@', '@@'], repeat=3):
        print(f'{TRIOL % signs:32} {isomer(signs)}')
    svg = grid([(zigzag(TRIOL % signs), [name]) for name, signs in ISOMERS.items()])

.. testoutput::

    C[C@H](O)[C@H](O)[C@H](O)C       ribo
    C[C@H](O)[C@H](O)[C@@H](O)C      L
    C[C@H](O)[C@@H](O)[C@H](O)C      xylo
    C[C@H](O)[C@@H](O)[C@@H](O)C     L
    C[C@@H](O)[C@H](O)[C@H](O)C      D
    C[C@@H](O)[C@H](O)[C@@H](O)C     xylo
    C[C@@H](O)[C@@H](O)[C@H](O)C     D
    C[C@@H](O)[C@@H](O)[C@@H](O)C    ribo

.. figure:: images/stereo-triol-isomers.svg
   :width: 640px

   The four isomers, drawn by ``zigzag``.

Drawings without labels
~~~~~~~~~~~~~~~~~~~~~~~

To enumerate possible isomers with the signs held as drawn, fill each unsigned centre both ways.
The 27 drawings, each centre ``@``, ``@@`` or unsigned, give 12 such sets. Each set writes one
string. The absence of an explicit ABS label remains part of record identity.

.. testcode::

    ORDER = list(ISOMERS)


    def listed(names):
        return ', '.join(sorted(names, key=ORDER.index))


    def may_be(signs):
        """Every isomer a drawing admits: an unconfigured centre ('') takes either sign."""
        return frozenset(isomer(tuple(s or f for s, f in zip(signs, fill))) for fill in product(['@', '@@'], repeat=3))


    plain = {}
    for signs in product(['@', '@@', ''], repeat=3):
        plain.setdefault(may_be(signs), set()).add(str(smiles(TRIOL % signs)))
    plain = sorted(plain.items(), key=lambda kv: (len(kv[0]), sorted(ORDER.index(x) for x in kv[0])))
    print(len(plain), 'meanings,', sum(len(written) for _, written in plain), 'strings')
    for names, (written,) in plain:
        print(f'{listed(names):26} {written}')
    svg = grid([(zigzag(written), [listed(names)]) for names, (written,) in plain])

.. testoutput::

    12 meanings, 12 strings
    ribo                       [C@H]([C@@H]([C@@H](C)O)O)(O)C
    xylo                       [C@H]([C@H]([C@@H](C)O)O)(O)C
    D                          [C@@H](O)(C)C(O)[C@@H](C)O
    L                          [C@H](O)(C)C(O)[C@H](C)O
    ribo, xylo                 [C@H](C([C@@H](C)O)O)(O)C
    ribo, D                    [C@@H]([C@H](C(C)O)O)(O)C
    ribo, L                    [C@H]([C@@H](C(C)O)O)(O)C
    xylo, D                    [C@@H]([C@@H](C(C)O)O)(O)C
    xylo, L                    [C@H]([C@H](C(C)O)O)(O)C
    ribo, xylo, D              [C@@H](C(C(C)O)O)(O)C
    ribo, xylo, L              [C@H](C(C(C)O)O)(O)C
    ribo, xylo, D, L           C(O)(C)C(O)C(C)O

.. figure:: images/stereo-triol-plain.svg
   :width: 640px

   The twelve plain meanings, each captioned with the isomers it may be.

When the middle sign matters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Here C2 has a sign with no group, C4 is ABS and C3 is in OR. With the ends as drawn, C3 makes
no difference. Inverting C2 alone makes the two arms of C3 enantiomorphic, and C3 distinguishes
ribo from xylo. The OR sign must survive validation and the trip through a V3000 wedge drawing.
CXSMILES uses zero-based positions, so C3 is position 3 in this string and atom 4 in the molecule.

.. testcode::

    from chython.formats import mol

    def through_v3000(middle, group):
        text = TRIOL % ('@', middle, '@@') + f' |{group}:3,a:5|'
        m = smiles(text)
        assert m.stereo_is_live(4) and m.validate_stereo() == []
        m.clean2d()
        back = mol(mol(m, version=3000))
        assert back == m and back.parity_of(4) == m.parity_of(4) != 0
        back.canonicalize_stereo_groups()
        return back


    for group in ('o63', '&63'):
        print(group, through_v3000('@', group) == through_v3000('@@', group))

.. testoutput::

    o63 False
    &63 True

With C3 alone in AND, its two signs describe the same mixture.


Labelled drawings
~~~~~~~~~~~~~~~~~

Each of the three centres is ABS, in an AND group or in an OR group. The 47 labellings up to
group ids are applied to all eight sign combinations, including both drawings of each meso form.

====================  ==================================================================================
Notation              States
====================  ==================================================================================
``ribo + xylo``       one AND mixture: the isomers reached by inverting AND groups, OR groups as drawn
first item            the drawn world, since an OR group keeps its signs
``or D``              another world an OR group allows: the same AND mixture with that OR group inverted
====================  ==================================================================================

A meaning is the drawn world with the set of every world, so ``D or L`` and ``L or D`` are two
isolated isomers, each of unknown absolute configuration.  The listing prints each meaning once with
every string its labellings write.

.. testcode::

    FLIP = {'@': '@@', '@@': '@'}


    def labellings():
        """Each centre ABS, in an AND group or in an OR group; ids numbered by first appearance per kind."""
        out = set()
        for raw in product(['a', '&1', '&2', '&3', 'o1', 'o2', 'o3'], repeat=3):
            ids = {}
            for x in raw:
                if x != 'a' and x not in ids:
                    ids[x] = x[0] + str(1 + sum(y[0] == x[0] for y in ids))
            out.add(tuple(ids.get(x, x) for x in raw))
        return sorted(out)


    def tail(labels):
        members = {}
        for atom, label in zip((1, 3, 5), labels):
            members.setdefault(label, []).append(str(atom))
        order = sorted(members, key=lambda label: ('a&o'.index(label[0]), label))
        return ' |%s|' % ','.join(f"{label}:{','.join(members[label])}" for label in order)


    def meaning(signs, labels):
        """(the drawn world, every world).  A world fixes each OR group's phase, and holds the mixture over
        the AND groups' phases; the drawn world has every OR group as drawn, since an OR group keeps its signs."""
        ands = sorted({x for x in labels if x[0] == '&'})
        ors = sorted({x for x in labels if x[0] == 'o'})
        worlds = []
        for phases in product([0, 1], repeat=len(ors)):
            mixture = set()
            for more in product([0, 1], repeat=len(ands)):
                flip = {group for group, p in zip(ors + ands, phases + more) if p}
                mixture.add(isomer(tuple(FLIP[s] if x in flip else s for s, x in zip(signs, labels))))
            worlds.append(frozenset(mixture))
        return worlds[0], frozenset(worlds)


    def mixture(world):
        return ' + '.join(sorted(world, key=ORDER.index))


    def alternatives(m):
        drawn, worlds = m
        rest = sorted(worlds - {drawn}, key=lambda w: (len(w), sorted(ORDER.index(x) for x in w)))
        return [mixture(drawn)] + ['or ' + mixture(world) for world in rest]


    strings = {}
    for signs in product(FLIP, repeat=3):
        for labels in labellings():
            m = smiles(TRIOL % signs + tail(labels))
            m.canonicalize_stereo_groups()
            strings.setdefault(meaning(signs, labels), set()).add(str(m))
    merged = [s for s in set().union(*strings.values()) if sum(s in w for w in strings.values()) > 1]
    assert all(smiles(s) == canonical(s) for written in strings.values() for s in written)
    print(2**3 * len(labellings()), 'labelled drawings,', len(strings), 'meanings,',
          sum(map(len, strings.values())), 'strings,', len(merged), 'shared by two meanings')
    table = sorted(strings.items(), key=lambda kv: (len(kv[0][1]), len(kv[0][0]), alternatives(kv[0])))
    for m, written in table:
        for i, text in enumerate(sorted(written)):
            print(f"{' '.join(alternatives(m)) if i == 0 else '':48} {text}")

.. testoutput::

    376 labelled drawings, 68 meanings, 68 strings, 0 shared by two meanings
    D                                                [C@@H](O)(C)C(O)[C@@H](C)O |a:0,5|
    L                                                [C@H](O)(C)C(O)[C@H](C)O |a:0,5|
    ribo                                             [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:0,1,2|
    xylo                                             [C@H]([C@H]([C@@H](C)O)O)(O)C |a:0,1,2|
    D + L                                            [C@@H](O)(C)C(O)[C@@H](C)O |&1:0,5|
    ribo + D                                         [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:1,2,&1:0|
    ribo + L                                         [C@H](O)(C)[C@@H](O)[C@H](C)O |a:3,5,&1:0|
    ribo + xylo                                      [C@H](C([C@@H](C)O)O)(O)C |&1:0,2|
    xylo + D                                         [C@@H](O)(C)[C@@H](O)[C@@H](C)O |a:3,5,&1:0|
    xylo + L                                         [C@H](O)(C)[C@@H](O)[C@H](C)O |a:0,3,&1:5|
    ribo + D + L                                     [C@H]([C@@H]([C@@H](C)O)O)(O)C |&1:0,&2:1,2|
    ribo + xylo + D                                  [C@H]([C@H]([C@@H](C)O)O)(O)C |a:2,&1:0,&2:1|
    ribo + xylo + L                                  [C@H](O)(C)[C@@H](O)[C@H](C)O |a:5,&1:3,&2:0|
    xylo + D + L                                     [C@H]([C@H]([C@@H](C)O)O)(O)C |&1:0,&2:1,2|
    ribo + xylo + D + L                              [C@H](C([C@@H](C)O)O)(O)C |&1:2,&2:0|
    D or L                                           [C@@H](O)(C)C(O)[C@@H](C)O |o1:0,5|
    D or ribo                                        [C@@H](O)(C)[C@@H](O)[C@@H](C)O |a:0,3,o1:5|
    D or ribo + xylo                                 [C@@H](O)(C)[C@@H](O)[C@@H](C)O |a:0,&1:3,o1:5|
    D or xylo                                        [C@@H](O)(C)[C@@H](O)[C@@H](C)O |a:3,5,o1:0|
    L or D                                           [C@H](O)(C)C(O)[C@H](C)O |o1:0,5|
    L or ribo                                        [C@H](O)(C)[C@@H](O)[C@H](C)O |a:3,5,o1:0|
    L or ribo + xylo                                 [C@H](O)(C)[C@@H](O)[C@H](C)O |a:0,&1:3,o1:5|
    L or xylo                                        [C@H](O)(C)[C@@H](O)[C@H](C)O |a:0,3,o1:5|
    ribo or D                                        [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:1,2,o1:0|
    ribo or L                                        [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:0,1,o1:2|
    ribo or xylo                                     [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:0,2,o1:1|
    xylo or D                                        [C@H]([C@H]([C@@H](C)O)O)(O)C |a:1,2,o1:0|
    xylo or L                                        [C@H]([C@H]([C@@H](C)O)O)(O)C |a:0,1,o1:2|
    xylo or ribo                                     [C@H]([C@H]([C@@H](C)O)O)(O)C |a:0,2,o1:1|
    ribo + D or ribo + L                             [C@H]([C@@H]([C@@H](C)O)O)(O)C |&1:0,o1:1,2|
    ribo + D or xylo + D                             [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:2,&1:0,o1:1|
    ribo + D or xylo + L                             [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:1,&1:0,o1:2|
    ribo + L or ribo + D                             [C@H](O)(C)[C@@H](O)[C@H](C)O |&1:3,5,o1:0|
    ribo + L or xylo + D                             [C@H](O)(C)[C@@H](O)[C@H](C)O |a:3,&1:0,o1:5|
    ribo + L or xylo + L                             [C@H](O)(C)[C@@H](O)[C@H](C)O |a:5,&1:0,o1:3|
    ribo + xylo or D                                 [C@H]([C@H]([C@@H](C)O)O)(O)C |a:2,&1:1,o1:0|
    ribo + xylo or L                                 [C@H]([C@H]([C@@H](C)O)O)(O)C |a:0,&1:1,o1:2|
    xylo + D or ribo + D                             [C@@H](O)(C)[C@@H](O)[C@@H](C)O |a:5,&1:0,o1:3|
    xylo + D or ribo + L                             [C@@H](O)(C)[C@@H](O)[C@@H](C)O |a:3,&1:0,o1:5|
    xylo + D or xylo + L                             [C@H]([C@H]([C@@H](C)O)O)(O)C |&1:0,1,o1:2|
    xylo + L or ribo + D                             [C@H](O)(C)[C@@H](O)[C@H](C)O |a:3,&1:5,o1:0|
    xylo + L or ribo + L                             [C@H](O)(C)[C@@H](O)[C@H](C)O |a:0,&1:5,o1:3|
    xylo + L or xylo + D                             [C@H](O)(C)[C@@H](O)[C@H](C)O |&1:5,o1:0,3|
    ribo + xylo + D or ribo + xylo + L               [C@H]([C@H]([C@@H](C)O)O)(O)C |&1:0,&2:1,o1:2|
    ribo + xylo + L or ribo + xylo + D               [C@H](O)(C)[C@@H](O)[C@H](C)O |&1:3,&2:0,o1:5|
    D or L or ribo + xylo                            [C@@H](O)(C)[C@@H](O)[C@@H](C)O |&1:3,o1:5,o2:0|
    D or ribo or L                                   [C@@H](O)(C)[C@@H](O)[C@@H](C)O |o1:5,o2:0,3|
    D or ribo or xylo                                [C@@H](O)(C)C(O)[C@@H](C)O |a:5,o1:0|
    D or xylo or L                                   [C@@H](O)(C)[C@@H](O)[C@@H](C)O |o1:0,o2:3,5|
    L or D or ribo + xylo                            [C@H](O)(C)[C@@H](O)[C@H](C)O |&1:3,o1:5,o2:0|
    L or ribo or D                                   [C@H](O)(C)[C@@H](O)[C@H](C)O |o1:0,o2:3,5|
    L or ribo or xylo                                [C@H](O)(C)C(O)[C@H](C)O |a:5,o1:0|
    L or xylo or D                                   [C@H](O)(C)[C@@H](O)[C@H](C)O |o1:5,o2:0,3|
    ribo or D or L                                   [C@H]([C@@H]([C@@H](C)O)O)(O)C |o1:2,o2:0,1|
    ribo or xylo or D                                [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:2,o1:0,o2:1|
    ribo or xylo or L                                [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:0,o1:1,o2:2|
    xylo or D or L                                   [C@H]([C@H]([C@@H](C)O)O)(O)C |o1:2,o2:0,1|
    xylo or ribo or D                                [C@H]([C@H]([C@@H](C)O)O)(O)C |a:2,o1:0,o2:1|
    xylo or ribo or L                                [C@H]([C@H]([C@@H](C)O)O)(O)C |a:0,o1:1,o2:2|
    ribo + xylo or D or L                            [C@H]([C@H]([C@@H](C)O)O)(O)C |&1:1,o1:0,o2:2|
    D or ribo or xylo or L                           [C@@H](O)(C)C(O)[C@@H](C)O |o1:5,o2:0|
    L or ribo or xylo or D                           [C@H](O)(C)C(O)[C@H](C)O |o1:5,o2:0|
    ribo or xylo or D or L                           [C@H]([C@@H]([C@@H](C)O)O)(O)C |a:1,o1:0,o2:2|
    xylo or ribo or D or L                           [C@H]([C@H]([C@@H](C)O)O)(O)C |a:1,o1:0,o2:2|
    ribo + D or ribo + L or xylo + D or xylo + L     [C@H]([C@@H]([C@@H](C)O)O)(O)C |&1:0,o1:1,o2:2|
    ribo + L or ribo + D or xylo + D or xylo + L     [C@H](O)(C)[C@@H](O)[C@H](C)O |&1:0,o1:5,o2:3|
    xylo + D or ribo + D or ribo + L or xylo + L     [C@@H](O)(C)[C@@H](O)[C@@H](C)O |&1:0,o1:3,o2:5|
    xylo + L or ribo + D or ribo + L or xylo + D     [C@H](O)(C)[C@@H](O)[C@H](C)O |&1:5,o1:0,o2:3|

The listing is the handbook's table of rules in instances:

=====================================================  ================================================
Line                                                   Rule
=====================================================  ================================================
``D`` writes ``|a:0,5|``, the plain D drawing no tail  an explicit ABS label is identity
``ribo`` and ``xylo`` write ``|a:0,1,2|``              a meso form's label states it as ABS does
``D + L`` writes ``&1:0,5`` without C3                 C3's sign states nothing when C2 and C4 are free
``ribo + xylo`` writes ``&1:0,5`` without C3           the pair's other phase turns C3's r into s
``D or L`` and ``L or D``, one tail each               an OR group keeps its signs
=====================================================  ================================================

Each meaning writes one string, no string names two meanings, and every string reads back to itself;
the same enumeration over hexane-2,3,4,5-tetrol is ``test_no_string_states_two_meanings`` in
``chython/core/test/test_stereo_group_signs.py``.

Chython searches each block independently. A block comprises a connected component and any
other components linked to it through AND or OR groups. ABS states each member separately.
For example, three copies of hexane-2,3,4,5-tetrol with no shared group give three searches of
four units each.

When the constitution distinguishes each signed centre and its ligand directions, no
symmetry can exchange or invert the signs. Chython skips the table of pure stereoisomers
in this case, even if a peptide has an unconfigured residue or symmetric side chains.

For a block with symmetry, the search first identifies the pure stereoisomers obtained by
setting every sign. A set of bridgeheads with a fixed fusion has only one independent
choice. Its phase determines the signs of all the members.
The search uses those identities to find which AND groups can give the drawn
mixture, which sites can stay open and which OR groups reproduce the alternatives. Only
labellings that preserve all readings of the unlabelled signs can be chosen. In the example
below the same procedure handles both three and seven centres.

.. testcode::

    pairs = [('triol', 'C[C@H](O)[C@H](O)[C@H](O)C |&1:1,5,&2:3|', 'C[C@H](O)[C@H](O)[C@H](O)C |a:1,5,&1:3|'),
             ('nonane-2,3,4,5,6,7,8-heptol',
              'O[C@H](C)[C@H]([C@H]([C@H](O)[C@@H](O)[C@H]([C@H](C)O)O)O)O |&1:5,&2:3,&3:9,&4:1,&5:10,&6:4,7|',
              'C[C@H](O)[C@H]([C@H]([C@H]([C@H]([C@H](O)[C@H](C)O)O)O)O)O |a:4,6,&1:7,&2:1,&3:5,&4:9,&5:3|')]
    cells = []
    for name, left, right in pairs:
        one, other = smiles(left), smiles(right)
        for m in (one, other):
            assert not m.identity_approximate and not m.stereo_truncated
            m.canonicalize_stereo_groups()
            assert not m.identity_approximate and not m.stereo_truncated
            assert not m.canonicalize_stereo_groups()
        assert one.canonical_bytes == other.canonical_bytes and str(one) == str(other)
        cells += [(one, [name, 'Input A  ' + left.split()[-1]]), (other, [name, 'Input B  ' + right.split()[-1]])]
    style = DepictStyle.preset('screen').tuned(**{'label.annotation_rise': .12, 'label.stereo_scale': .65,
                                                  'label.pad': .18})
    svg = grid(cells, columns=2, style=style)

.. figure:: images/stereo-relabel-cap.svg
   :width: 640px

   The captions give the original CXSMILES labels. Each row shows the common result after
   the rewrite. The heptol's middle three sites carry the triol's two labellings. Each outer
   site has its own AND group. Six signs suffice for the heptol in either drawing.

The cost depends on the size of the molecule and the alternatives in each block. For ``k`` units,
including open sites that can become stereogenic, the pure table has ``2**k`` rows. The largest
table may use up to 262,144 atom visits (``len(m) * 2**k``). A separate budget of 2,097,152 steps
limits comparisons of candidate labellings and readings. The search applies to molecules of at
most 1,000 atoms. Blocks that need no search can still be canonicalized directly.

When the search runs out of work or a required symmetry check cannot finish, Chython uses
local relabelling. Equivalent inputs can then produce different keys. ``identity_approximate``
reports this risk. ``stereo_truncated`` reports an incomplete search for stereogenic units.
The flags can differ even on the same molecule.

.. testcode::

    large = smiles('C' + '[C@H](O)' * 16 + 'C |&63:1,3|')
    print(large.identity_approximate, large.stereo_truncated)
    large.canonicalize_stereo_groups()
    assert any(r.rule == 'stereo:identity-approximate' for r in large.log)

.. testoutput::

    True False

Each figure below draws every meaning with that many worlds from its first string; the bold line is
the drawn world.

.. testcode::

    def cells(worlds):
        """The figure cells of every meaning with that many worlds, each drawn from its first string."""
        return [(zigzag(min(written)), alternatives(m)) for m, written in table if worlds(len(m[1]))]

    svg = grid(cells(lambda n: n == 1))

.. figure:: images/stereo-triol-one-world.svg
   :width: 640px

   No OR group: fifteen meanings, each one world.

.. testcode::

    svg = grid(cells(lambda n: n == 2))

.. figure:: images/stereo-triol-two-worlds.svg
   :width: 640px

   Thirty meanings with two worlds.

.. testcode::

    svg = grid(cells(lambda n: n > 2))

.. figure:: images/stereo-triol-more-worlds.svg
   :width: 640px

   Twenty-three meanings with three or four worlds.


Format support
--------------

==============  =========  =========  ==========================================================
Format          Read       Write      Note
==============  =========  =========  ==========================================================
V3000           both       both       ``MDLV30/STE*`` with ``ATOMS=``, ``MDLV30/STEB*`` with
                                      ``BONDS=``; an axis is named by its chain midpoint, an atom
                                      for an allene and a bond otherwise, an atropisomer or a helix
                                      by its anchor, and an AND or OR collection clears the record's
                                      chiral flag
V2000           label      neither    the chiral flag is one bit for the whole record, with no way
                                      to state which collection an atom is in.  A ``STEREOLABEL``
                                      data S-group states the partition outside the spec and the
                                      reader promotes one; the writer states no collection of its
                                      own and logs ``v2000:enhanced-stereo-not-written``, while a
                                      label already on the molecule is written as the data record it
                                      is -- so a file that came in this way goes back out and reads
                                      the same (:doc:`io`)
pach v3/v4      both       both       an atom-group block and a bond-group block, split by owner
                                      count, one namespace
pach v0/v2      neither    neither    the format is frozen; ``pack(version=2)`` raises
                                      ``ValueError`` naming ``stereo_groups``
MRV             both       both       ``mrvStereoGroup`` is an ``atomArray`` column, so an axis is
                                      named by its anchor atom
CXSMILES        both       both       ``|&N:|`` and ``|oN:|`` take atom indices, so an axis is named
                                      by one owner: the owner of lowest canonical position that owns
                                      no second unit.  The axis's own configuration is a ``wU:`` or
                                      ``wD:`` wedge in the same tail
==============  =========  =========  ==========================================================

V2000 is a lossy writer for enhanced stereo, by design: it writes every sign and states no collection,
ABS included, so a labelled molecule reads back unlabelled.

.. testcode::

    cells = []
    for tail in ('', ' |a:1|', ' |&1:1|', ' |o1:1|'):
        m = wedged('C[C@H](O)CC' + tail)
        log = []
        back = mdl(mdl(m, version=2000, log=log))
        rules = ['logged: not written'] if any('enhanced' in r.rule for r in log) else []
        cells += [(m, ['drawn', *groups(m)]),
                  (back, ['V2000 read back', *groups(back), f'== drawn: {back == m}', *rules])]
    svg = grid(cells, columns=4)

.. figure:: images/stereo-v2000.svg
   :width: 640px

   Butan-2-ol under each kind, written to V2000 and read back.  Only the unlabelled record
   survives.

V3000 names a centre by ``ATOMS=`` and a double bond by ``BONDS=`` in two collections, so an AND or OR
group holding both is written as two groups of its kind, and the read-back is another meaning: the
two phases no longer move together.

.. testcode::

    m = wedged('C/C=C/[C@H](O)CC |&1:1,3|')
    log = []
    back = mdl(mdl(m, log=log))
    svg = grid([(m, ['drawn', *groups(m)]),
                (back, ['V3000 read back', *groups(back), f'== drawn: {back == m}',
                        *sorted({r.rule for r in log if 'split' in r.rule})])], columns=2, ids=True)

.. figure:: images/stereo-v3000-split.svg
   :width: 560px

   A C=C and a centre in one AND group, written to V3000 and read back as two.

**Direct conversion to RDKit** keeps a configured double bond and a tetrahedral centre in
one in-memory ``StereoGroup``. RDKit's CXSMILES and V3000 writers can omit the double bond's
membership. The converter reports this risk as ``info`` in the export log. It reports a
member it cannot export, such as an unconfigured centre, as ``lost``. For a mixed group,
Chython's own CXSMILES or pach preserves the correlation between the signs.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    from chython.interop import rdkit

    mixed = smiles('C/C=C/C[C@H](O)CC |&63:1,4|')
    messages = []
    external = rdkit(mixed, log=messages)
    group, = external.GetStereoGroups()
    print(len(group.GetAtoms()), len(group.GetBonds()), rdkit(external) == mixed)
    print([r.severity for r in messages], smiles(str(mixed)) == mixed)

.. testoutput::
    :skipif: __import__('importlib').util.find_spec('rdkit') is None

    1 1 True
    ['info'] True

A SMILES string has no token for an atropisomer axis.  CXSMILES states it as a ``wU:a.b`` or
``wD:a.b`` wedge in the tail -- ``a`` the narrow end, ``b`` the bond, both 0-based, a ring closure
counted at its closing digit -- on a ring bond at a pivot, read without coordinates:

=========================  ==================================================================
Reads as                   When
=========================  ==================================================================
WEDGE at a pivot           the ring bond to its lower-index neighbour is wedged, or the other
                           ring bond is hashed; the converse is DASH
counterclockwise           WEDGE at the pivot written first, or DASH at the other; the
                           converse is clockwise.  RDKit reads the two as ``STEREOATROPCCW``
                           and ``STEREOATROPCW``
=========================  ==================================================================

RDKit adopted this coordinate-free convention in release 2024.03.2.
See the `RDKit implementation <https://github.com/rdkit/rdkit/pull/7301>`_ and the
`RDKit Book example <https://www.rdkit.org/docs/RDKit_Book.html#interpreting-atropisomers-without-coordinates>`_.
Chython's ``p`` SMILES specifier also preserves the original drawing wedge and its direction when
they are stored in pach. See :doc:`pach`.

A tail that also carries coordinates has its wedges logged ``smiles:cx-wedge-not-applied``, as does a
wedge that names no axis.  Plain SMILES (``!x``) writes the atoms without the axis and logs LOST
``smiles:stereo-not-written``; MOL keeps the axis as a drawn wedge.

.. testcode::

    from chython.core._core import write_smiles

    biaryl = smiles('Cc1cccc(O)c1-c1c(C)cccc1O')
    biaryl.set_parity(8, 1)
    biaryl.clean2d()
    cx, plain = [], []
    text = write_smiles(biaryl, '', log=cx)
    flat = write_smiles(biaryl, '!x', log=plain)
    assert text.endswith('|wU:0.0|') and not cx, text
    assert [r.rule for r in plain] == ['smiles:stereo-not-written']
    svg = grid([(biaryl, ['drawn', 'axis 8-9 configured']),
                (mdl(mdl(biaryl)), ['MOL read back', f'== drawn: {mdl(mdl(biaryl)) == biaryl}']),
                (smiles(text), ['CXSMILES read back', f'== drawn: {smiles(text) == biaryl}']),
                (smiles(flat), ['SMILES read back', f'== drawn: {smiles(flat) == biaryl}',
                                f'{len(plain)} writer record'])], columns=4)

.. figure:: images/stereo-atropisomer.svg
   :width: 640px

   6,6'-Dimethylbiphenyl-2,2'-diol with its axis configured, read back from MOL, from CXSMILES and
   from plain SMILES.

A helicene of five or more angular rings is one helix, owned by its two fjord atoms -- the terminal
rings' inner-rim CH atoms.  Parity 1 is the M helix and 2 the P helix.  The helix is written by the
axis table with the fjord atoms as the pivots, on each fjord atom's bond to its inner-rim fusion atom
and drawn narrow at the fusion atom, as IUPAC draws a helicene; that wedge states the converse of the
one the table puts at the fjord atom.  A MOL wedge is read the same way.  CXSMILES has no helix
spelling of its own, so this is chython's use of the axis table:

=========================  ==================================================================
Case                       Rule
=========================  ==================================================================
a fjord atom is also an    axes are written first, and the helix goes to its other end, since
axis pivot                 a bond carries one wedge
the wedges at the two      logged ``wedge:helix-contradictory`` (MOL) or
ends disagree              ``smiles:cx-wedge-contradictory``; the helix stays unset
InChI                      no layer for a helix: omitted, logged LOST
                           ``inchi:stereo-kind-not-represented``
=========================  ==================================================================

.. testcode::

    from chython.core._core import write_smiles

    helicene = smiles('c1ccc2c(c1)ccc1ccc3ccc4ccc5ccccc5c4c3c12')
    helix = next(u for u in helicene.stereo_units() if u['stereogenic'])
    helicene.set_parity(helix['anchor'], 2)
    helicene.clean2d()
    text = write_smiles(helicene)
    mirror = smiles(text.replace('wU', 'wX').replace('wD', 'wU').replace('wX', 'wD'))
    assert smiles(text) == helicene != mirror
    svg = grid([(helicene, ['P helix', f"owners {', '.join(map(str, helix['owners']))}"]),
                (smiles(text), ['CXSMILES read back', f'== drawn: {smiles(text) == helicene}']),
                (mirror, ['wedge inverted', f'== drawn: {mirror == helicene}'])], columns=3, ids=True)

.. figure:: images/stereo-helix.svg
   :width: 640px

   [6]Helicene as the P helix, read back from CXSMILES and with its wedge inverted.

A planar unit is a substituted ring atom whose face a second layer screens, owned by that atom alone:
one unit per substituted atom.  Its parity is the signed volume of its four references, in order:

=========================  ==========================================  ============================
Shape                      References                                  Wedge
=========================  ==========================================  ============================
metallocene                substituent, metal, both ring neighbours    ring atom to the metal
[2.2]paracyclophane        substituent, bridge atom, bridgehead,       bridgehead to its bridge
                           other ring neighbour                        atom
trans-cycloalkene, 8- or   each terminal's ring neighbour and          the anchor to its ring
9-ring                     hydrogen, the anchor's first                neighbour; CXSMILES reads
                                                                       either terminal's
=========================  ==========================================  ============================

=========================  ==================================================================
Case                       Rule
=========================  ==================================================================
metallocene spelling       dative ``~`` bonds and ten single M-C bonds perceive one unit;
                           separate ions perceive none, and 3-D coordinates that put another
                           component on a ring face log ``wedge:hapto-not-bonded``
cycloalkene not trans      every C=C of an 8- or 9-ring is a candidate, dead unless its
                           cis/trans unit is trans; the anchor is the terminal in the later
                           slot, and a CXSMILES collection member is written on the terminal
                           written later
two layers, two            pseudo-para 4,16-dibromo[2.2]paracyclophane is its own mirror
substituents               image; pseudo-ortho 4,12 is not
InChI                      no layer for a planar unit: omitted, logged LOST
                           ``inchi:stereo-kind-not-represented``
CIP                        no Rp/Sp descriptor
=========================  ==================================================================

.. testcode::

    from chython.core._core import write_smiles

    cells = []
    for name, text in (('4-carboxy[2.2]paracyclophane', 'OC(=O)c1cc2ccc1CCc1ccc(cc1)CC2'),
                       ('(E)-cyclooctene', 'C1CCC/C=C/CC1')):
        m = smiles(text)
        unit = next(u for u in m.stereo_units() if u['kind'] == 5)
        m.set_parity(unit['anchor'], 1)
        m.clean2d()
        back = smiles(write_smiles(m))
        mirror = m.copy()
        mirror.set_parity(unit['anchor'], 2)
        assert back == m != mirror
        cells.append((m, [name, f"anchor {unit['anchor']}", f'== mirror: {m == mirror}']))
    svg = grid(cells, columns=2, ids=True)

.. figure:: images/stereo-planar.svg
   :width: 480px

   Two planar units at parity 1, each unequal to its mirror image.


An atom-only member list, and the one axis it cannot name
---------------------------------------------------------

CXSMILES ``|&N:|`` and ``|oN:|``, and MRV's ``mrvStereoGroup``, take atom indices and nothing else, so
an axis -- named by two owners -- has one atom to speak for it.  ``set_stereo_group(atom, kind,
group)`` resolves an index to the unit anchored there or, failing that, to a unit that owns the atom,
so either an owner or the anchor round trips and an allene, whose anchor is neither owner, needs no
second spelling.

Which of the two the CXSMILES writer names is decided by canonical position among the owners and never
by the anchor, because the anchor is the slot the arena happened to choose: muconic acid with both C=C
axes in ``AND 1`` writes ``|&1:2,5|`` from every spelling of it, and a tail read back is written the
same way again.

An atom that owns two units names neither of them.  Where both owners of an axis do, the lower one is
written anyway -- a token is never suppressed on a prediction -- and the axis is reported
``smiles:stereo-group-axis-ambiguous``: the index carries the collection, and which of that atom's two
elements the collection is on is what it cannot carry.  ``C12=CC=CC=CC=C1I.CC1=CC=CC=CC=C12`` with its
axis configured is the case, its pivots being atropisomer owners and ring cis/trans terminals at once.
Chython's ``p`` specifier records the original group membership and restores it when Chython reads
the string.

.. testcode::

    from chython.core._core import write_smiles

    muconic = smiles('OC(=O)/C=C/C=C/C(=O)O')
    with muconic.edit() as e:
        for pair in muconic.chiral_bonds():
            e.set_stereo_group(pair, 3, 1)
    bicycle = smiles('C12=CC=CC=CC=C1I.CC1=CC=CC=CC=C12')
    bicycle.set_parity(18, 1)
    with bicycle.edit() as e:
        e.set_stereo_group((1, 18), 2, 1)
    log = []
    write_smiles(bicycle, '', log=log)
    svg = grid([(muconic, ['muconic acid, both axes &1', f'str: {muconic}']),
                (bicycle, ['one o1 on an axis', 'written ' + format(bicycle, 'i').split()[-1],
                           *sorted({r.rule for r in log if 'axis' in r.rule})])], columns=2)

.. figure:: images/stereo-axis-index.svg
   :width: 640px

   Muconic acid names each axis by one owner.  The bicycle's axis is written on an
   atom that also owns a ring double bond, and is reported.


Limits
------

==========================  ==============================================================================
Limit                       Behaviour
==========================  ==============================================================================
``stereo_truncated``        True when the symmetry search ran out of budget; the stereogenic flags are then
                            an over-approximation.  Per molecule; explicit hydrogens on a large symmetric
                            ring reach it, ``test_a_connected_record_can_still_exhaust_the_budget`` in
                            ``chython/core/test/test_stereo_perception.py`` is the case.  A unit with two
                            equivalent branches that can move no other unit (a 4,4-difluorocyclohexyl's
                            C1) is refused even then
``identity_approximate``    True when a required symmetry check or search for a block's least
                            labelling could not finish. Equivalent meanings can then have
                            different keys (`Labelled drawings`_)
not perceived               an amine nitrogen outside the rule of `Stereo units`_, a P(III)-H or N-H
                            centre, oxonium, bismuthine, a ring C=C below 8 atoms, a bond of an
                            alternating cycle, a biaryl pivot carrying hydrogen
metals                      a four-coordinate metal is a tetrahedral centre; ``@SP``, ``@TB`` and ``@OH``
                            read unconfigured, LOST ``smiles:chiral-class-unsupported``; a metallocene
                            written as separate ions perceives no planar unit
``assign_cip()``            Assigns tetrahedral ``R/S`` and ``r/s`` for the stored configuration.
                            Bond, axial, planar and helical descriptors require input annotations.
                            An unresolved ranking produces ``cip:undecided``. See :doc:`molecule`
                            for the sequence rules and the work limit
InChI                       a configured atropisomer axis is not written and logs nothing; a helix and a
                            planar unit are omitted, LOST ``inchi:stereo-kind-not-represented``
MOL after ``clean2d()``     a trans-cycloalkene is drawn cis and reads back Z; an extended cis/trans chain
                            ``C/C=C=C=C/C`` reads back unset, ``wedge:no-partner-terminal``
plain SMILES                atropisomer, helix and planar units are not written,
                            LOST ``smiles:stereo-not-written``; CXSMILES carries them as ``wU``/``wD``
==========================  ==============================================================================

.. testcode::

    from chython.core._core import write_smiles

    for text in ('CN(CC)CCC', 'C[P@H](CC)C', 'C[Bi](CC)c1ccccc1', 'C1CCC=CCC1', 'CC1CN1C',
                 'C[P@](CC)CCC', 'C1CCCC=CCC1'):
        m = smiles(text)
        print(f'{text:20} {[u["kind"] for u in m.stereo_units() if u["stereogenic"]]}')
    log = []
    print(write_smiles(smiles('C[Pt@SP1](F)(Cl)Br', log=log)), sorted({r.rule for r in log}))

.. testoutput::

    CN(CC)CCC            []
    C[P@H](CC)C          []
    C[Bi](CC)c1ccccc1    []
    C1CCC=CCC1           []
    CC1CN1C              [0]
    C[P@](CC)CCC         [0]
    C1CCCC=CCC1          [1]
    C[Pt](F)(Cl)Br ['smiles:chiral-class-unsupported']


Checking tetrahedral assignments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``chython/test/test_cip_bluebook.py`` compares the descriptors at each atom to the
``CIP_LABELS`` in the 300-record validation set of
`Hanson et al. (2018) <https://doi.org/10.1021/acs.jcim.8b00392>`_. It also checks
reflection, aromatic normalization and changes of SMILES traversal. All 188 reference
``r/s`` descriptors and 789 of 792 ``R/S`` descriptors agree. Three sites remain unassigned.

* In ``VS069`` the reader leaves the two fixed bridgeheads of norbornene without stored
  parities. Check ``parity_of()`` when a site has no letter and no ranking diagnostic.
* In ``VS170`` the implicit hydrogen counts on the two atoms of ``S#I`` are unknown.
  Ranking the neighbouring centre gives ``cip:undecided``.


Auditing labels
---------------

``chython.chemistry.audit_stereo(molecule)`` reports what each sign and each stereo group of a drawing
states, as a ``StereoAudit`` of ``Finding`` records. The audit leaves the molecule and its log unchanged.
``StereoAudit.clean`` is True when no finding is above ``info``. See `Registration questions`_ for the
optional mode that groups findings into decisions for a chemist.

========  ==============================================================================================
Field     Content
========  ==============================================================================================
code      ``stereo-audit:<code>``, or the rule of a ``read`` row of `Index of stereo log rules`_
severity  ``error``, ``warning`` or ``info``
atoms     stable atom ids of the affected units, with each axis given as its owner pair
group     ``(kind, id)`` of the stored group concerned, a tuple of groups, or None
because   units that motivate the finding, such as the centre a sign waits for
message   the code's template sentence, formatted
fixes     proposals of the form ``Fix(action, atoms, args, preserves_meaning, result)``
========  ==============================================================================================

===========================================  ========  ===============================================================
Code                                         Severity  Condition
===========================================  ========  ===============================================================
``stereo-audit:unknown-unit``                info      a stereogenic unit is unsigned and signing it moves the meaning;
                                                       units that state a configuration only together (a spiro
                                                       atom and its ring centres, an exocyclic C=C and its ring
                                                       centre) are one finding naming every member
``stereo-audit:unlabelled-sign``             warning   a sign has no group beside AND or OR in its component, or
                                                       any live unlabelled sign in registration mode
``stereo-audit:sign-not-stereogenic``        warning   a stored sign fails validation without a group label
``stereo-audit:dead-unconfigured``           warning   a group member has no sign
``stereo-audit:dead-not-stereogenic``        warning   a signed group member has one configuration
``stereo-audit:dead-waits-for``              warning   a sign counts only once an unsigned unit of its rings is signed
``stereo-audit:dead-restating-group``        warning   inverting every member of the group gives the same molecule
``stereo-audit:and-single-member-racemate``  info      a single AND member states both enantiomers at the component's
                                                       sole stereogenic unit
``stereo-audit:and-split``                   warning   one component carries two or more AND groups
``stereo-audit:or-split``                    warning   one component carries two or more independent OR groups
``stereo-audit:and-absorbed``                info      another group fixes an AND group's phase so it reads as ABS
``stereo-audit:or-absorbed``                 info      another group fixes an OR group's phase so it reads as ABS
``stereo-audit:meso-absolute``               info      an AND or OR group on a meso configuration; it reads as ABS
``stereo-audit:bridgehead-unrealisable``     error     no out,out bicycle realises the signed bridgehead pair
``stereo-audit:fused-strained``              warning   a trans-fused 3/6 or 4/5 bicycle: made, but strained
``stereo-audit:bridgehead-implied``          info      an unsigned bridgehead takes its sign from its partner
``stereo-audit:bridgehead-redundant-label``  warning   a bridgehead's label is weaker than its set's: AND > OR > ABS
``stereo-audit:bridgehead-half-labelled``    warning   a bridgehead without the label its set carries elsewhere
``stereo-audit:bridgehead-merged-groups``    warning   a bridgehead's group is another of its set's kind; they merge
``stereo-audit:cip-disagreement``            warning   a stored descriptor disagrees with the signed tetrahedron
``stereo-audit:cip-unconfigured``            warning   a stored CIP descriptor has no configured site
``stereo-audit:cip-unverified``              warning   the descriptor is unsupported or ranking is unresolved
``stereo-audit:identity-approximate``        info      enhanced stereo labelling could not be proved exact
``stereo-audit:truncated``                   info      search budget hit; stereogenicity is over-approximated
===========================================  ========  ===============================================================

The audit evaluates a proposed fix on a copy. A fix with ``preserves_meaning=True`` leaves ``==``,
``hash`` and ``str()`` unchanged after ``canonicalize_stereo_groups()`` on both copies. This requires
exact searches before and after editing. It establishes equivalence under Chython's identity
rules. Only the chemist can confirm the intended registration. For an unlabelled sign the ordinary
audit offers ABS and the lowest free id in each of AND and OR. A kind with all 63 ids occupied
has no new group available.

The audit avoids reporting the same constraint twice.

=========================================  ===================================================================
Finding                                    Suppresses on the same units
=========================================  ===================================================================
``stereo-audit:dead-waits-for``            the ``dead-*`` label finding of the waiting sign, and the
                                           ``unknown-unit`` of the unit it waits for, whose set-sign fixes it
                                           carries
``stereo-audit:bridgehead-unrealisable``   every other ``stereo-audit:`` finding on either bridgehead
``stereo-audit:unknown-unit`` on the       the ``unknown-unit`` of each unsigned partner, named in ``because``;
lowest member of an unsigned coupled       signing one member decides the set
bridgehead set
=========================================  ===================================================================

A read-time record in ``molecule.log`` passes through, without fixes, when its rule is a ``read`` row of
`Index of stereo log rules`_. Other records, such as ``smiles:cx-label-bad-index``, are excluded.
``stereo:bridgehead-unrealisable`` is the audit's own ``bridgehead-unrealisable``.  Records passed through
are kept individually in the ordinary audit.

2,6-Dimethylspiro[3.3]heptane (CID 21304360) with signed terminals and an unsigned centre: each terminal
sign counts only once the centre is signed.  Signing it is the fix.

.. testcode::

    from chython.chemistry import audit_stereo

    spiro = smiles('C[C@H]1CC2(C1)C[C@H](C)C2')
    report = audit_stereo(spiro)
    for f in report.findings:
        print(f.code, f.atoms, f.because)
    fix = report.findings[0].fixes[0]
    print(fix.action, fix.atoms, fix.args, fix.preserves_meaning)
    if audit_stereo(smiles(fix.result)).clean:
        print('clean')

.. testoutput::

    stereo-audit:dead-waits-for (2,) (4,)
    stereo-audit:dead-waits-for (7,) (4,)
    set-sign (4,) (1,) False
    clean


Registration questions
~~~~~~~~~~~~~~~~~~~~~~

Use ``audit_stereo(molecule, registration=True)`` on the original drawing, before
``validate_stereo()``, ``assign_cip()`` or ``canonicalize_stereo_groups()`` can change it.
The audit leaves both the molecule and its log alone. Each ``RegistrationFinding``
has the seven fields above and two more.

* ``question`` gives the chemist a decision to make. It is ``None`` for observations
  that need no answer.
* ``evidence`` holds the original ``LogRecord`` objects that explain this decision.
  Their ``atoms`` follow a call to ``remap()`` on the molecule. Their text quotes
  the original input. A report is a snapshot taken at the time of the audit.

Show ``report.questions`` to the chemist with the affected sites highlighted.
This selects findings that have a question. A missing configuration can have
``info`` severity, so ``report.clean`` alone cannot establish that registration is
complete. Check the search limits in ``report.findings`` even when there are no
questions. ``identity-approximate`` concerns the canonical enhanced stereo labels.
``truncated`` concerns perception of stereogenic units. Either calls for review
before relying on a proposed equivalence.

A component with drawn, unlabelled configurations gets **one question**, even
if it has no other labels or has only ABS labels. An axis is one site. The
example contains two such components and a sodium ion.

.. testcode::

    from chython.chemistry import audit_stereo

    drawing = smiles('C[C@H](O)C/C=C/C.C[C@@H](F)CC.[Na+]')
    print(audit_stereo(drawing).findings)
    report = audit_stereo(drawing, registration=True)
    print([f.atoms for f in report.questions])
    print(report.questions[0].question)

.. testoutput::

    ()
    [(2, (5, 6)), (9,)]
    How should the configurations at 2, 5-6 be grouped as absolute (ABS), relative (OR), or a mixture (AND)?

Ask which sites belong together. ABS fixes a configuration. OR describes one
member of a set with a known relative configuration. AND describes a mixture.
Members of a group invert together. Separate groups can vary independently.
A split across two groups can be intentional. Merging them changes which
combinations are possible, including for members on other fragments.

A proposal to set a group applies to the listed sites together. It can use
an existing live group on this component or the lowest free id of the requested
kind. Even an inactive label reserves its id. If the chemist identifies different
subsets, label each subset as specified. Re-audit after an edit before choosing
another group id. Two independent proposals can name the same free id.
For an unsigned set of coupled bridgeheads the registration audit offers the
sign on a labelled member first. A sign on that member determines its partners.

Here the chemist confirms that site 5 belongs to the existing mixture at site 2.

.. testcode::

    from chython.core import STEREO_AND

    original = smiles('C[C@H](O)C[C@@H](N)C |&4:1|')
    prompt, = audit_stereo(original, registration=True).questions
    print([fix.args for fix in prompt.fixes])
    edited = original.copy()
    edited.set_stereo_group(5, STEREO_AND, 4)
    print(edited.stereo_groups())
    print(audit_stereo(edited, registration=True).questions)

.. testoutput::

    [('ABS',), ('AND', 1), ('OR', 1), ('AND', 4)]
    {(3, 4): [2, 5]}
    ()

A missing configuration and its causes are one decision. For the spiro compound
above both terminal signs depend on the same centre. On butan-2-ol the wavy
bond, an unsigned centre and its AND label all concern one site. A single
unsigned AND member can mean both configurations. Confirm the intent before
removing it. Both signs give the same mixture, so only one encoding is listed.

.. testcode::

    waiting, = audit_stereo(spiro, registration=True).questions
    print(waiting.atoms, waiting.because)
    alcohol = smiles('CC(O)CC |w:1.0,&1:1|')
    report = audit_stereo(alcohol, registration=True)
    prompt, = report.questions
    print(prompt.question)
    print([r.rule for r in prompt.evidence])
    print([fix.action for fix in prompt.fixes])
    print(alcohol.parity_of(2))

.. testoutput::

    (2, 7) (4,)
    Does &1 at 2 mean a mixture of both configurations, or should the drawing or group be corrected?
    ['smiles:cx-wavy-bond']
    ['set-sign', 'drop-label']
    0

The audit compares a stated tetrahedral CIP descriptor with a fresh assignment
on a copy. Case matters. The centre of pentane-2,3,4-triol below has descriptor
``s``. The input claims ``S``. The chemist must decide which statement to correct.
A claim without a sign cannot determine that sign for the assistant. Bond
descriptors and other unsupported assignments require manual verification.

.. testcode::

    from json import dumps

    triol = smiles('C[C@H](O)[C@H](O)[C@H](O)C {A1=S;A3=S;A5=R}')
    report = audit_stereo(triol, registration=True)
    prompt, = report.questions
    print(prompt.code, prompt.atoms)
    print(prompt.message)
    print(triol.atom_cips()[4])
    payload = dumps(report.as_dict(include_fixes=False))

.. testoutput::

    stereo-audit:cip-disagreement (4,)
    stated CIP descriptor S at 4 disagrees with the computed s
    S

Use ``report.as_dict(include_fixes=False)`` for a first pass in an assistant.
It preserves the field names, questions and evidence in JSON and omits the
``fixes`` field. Read ``prompt.fixes`` for the decision under discussion.
``report.as_dict()`` includes previews for every finding, which can require
additional canonicalization on highly symmetric structures.

Use ``code``, ``atoms``, ``group``, ``because`` and the structured evidence to route a
decision. The same site can have two independent problems, such as conflicting
group assignments and a CIP disagreement. Several malformed configuration
fields at one site require one check of the source. Each distinct record
appears once in the evidence for that question, with the strongest severity
on the finding. A discarded CXSMILES wedge identifies its narrow end, so
wedges on separate centres explain separate questions. Invalid references
with no identifiable site are collected by the decision they require. Check
their evidence against the original drawing before assigning a target.

Registration includes stereo losses and conflicts recorded during import,
editing, enrichment and validation. Writer diagnostics belong to the
particular export.

Group numbers are local to a file. During enrichment two AND or OR declarations
agree when they name the same kind and the same set of sites. A change from AND
to OR needs confirmation, even when both sources draw the same configuration.

.. testcode::

    target = smiles('C[C@H](O)CC |&1:1|')
    target.enrich_from(smiles('C[C@H](O)CC |&5:1|'))
    print(audit_stereo(target, registration=True).questions)
    target.enrich_from(smiles('C[C@H](O)CC |o4:1|'))
    prompt, = audit_stereo(target, registration=True).questions
    print(prompt.code, prompt.question)
    print(target.stereo_groups())

.. testoutput::

    ()
    enrich:group-not-taken Which enhanced stereo group should apply at 2?
    {(3, 1): [2]}

A ``set-sign`` argument is a parity in the molecule's reference frame. Never
choose the first proposal on behalf of the chemist. Show the alternatives and
allow an explicitly unknown configuration to remain unknown. The audit holds
no conversation state. Store a chemist's confirmation of an unknown configuration
with the registration record so the same drawing need not prompt again.
Use ``fix.atoms`` for the edit. They name the missing centre of a spiro compound
and every affected member of a group spanning multiple fragments.
``clear-stereo`` clears a rejected sign and its label together. ``fix.result``
is a canonical SMILES preview. Apply the confirmed change to a copy of the
original to retain its atom ids, coordinates, descriptors and log.


The names a caller sees in the log
-----------------------------------

Read a record's ``rule`` and ``atoms`` to identify a problem. The message
describes the input, including any repair. The ``stage`` field on the molecule
identifies the operation that produced the record. See the
`Index of stereo log rules`_ for the names and severities.

* A reader attaches its records to ``molecule.log`` and can also return them
  through ``log=``. During registration read the molecule's log once. An
  import from another toolkit uses the ``interop`` stage.
* Editing and validation record changes on the molecule. When an edit moves
  the anchor of an axis, the group follows its owners. If the new anchor
  already has a group, the original label stays at its former atom.
* A format writer, toolkit export or depiction reports to its own ``log=``.
  InChI and pach record losses on the molecule. These describe a specific
  output and do not request a change to the source drawing.

A ``STEREOLABEL`` data field may supply a collection on read. Explicit
collections take precedence. Repeated declarations of the same membership
need no confirmation. A conflict with a data label or a chiral flag still
merits review. The normalized data label folds letter case and cannot verify
a case-sensitive CIP descriptor. ``clean_stereo_groups()`` removes **all**
memberships, including those promoted from labels, and keeps the parities.

MRV names group members by atom. The axis below survives a round trip.

.. testcode::

    from chython import smiles, mrv

    mol = smiles('COC(=O)/C=C\\C(=O)OC')
    with mol.edit() as e:
        e.set_bond_stereo_group(5, 6, 2, 1)
    back, = mrv(mrv(mol))
    print(back.bond_stereo_groups())

.. testoutput::

    {(2, 1): [(5, 6)]}


Index of stereo log rules
-------------------------

The ordinary audit includes the ``read`` rows. Registration also consults
stereo losses, conflicts and repairs in the molecule's history. Successful
transfers, routine relabelling and output diagnostics need no registration
question. The ``write``, ``export`` and ``depict`` rows refer to the caller's
output log.

==============================================  ================  =============  =======================================
Rule                                            Severity          Stage          When
==============================================  ================  =============  =======================================
``smiles:stereo-field-malformed``               LOST              read           an invalid wedge, unknown geometry or
                                                                                 axial configuration field
``smiles:stored-stereo-invalid``                LOST              read           an invalid or repeated
                                                                                 ``chythonStereo`` property
``smiles:stereo-unknown``                       LOST              read           ``@?``: no state for a stated but
                                                                                 unresolved sign
``smiles:chiral-class-unsupported``             LOST              read           unsupported class, invalid index or
                                                                                 class incompatible with the unit
``smiles:stereo-no-unit``                       LOST              read           a sign on an atom that anchors no unit
``smiles:stereo-unit-incomplete``               LOST              read           a sign over fewer directions than the
                                                                                 unit orders
``smiles:stereo-too-many-dirs``                 LOST              read           a sign over more than four directions
``smiles:stereo-ambiguous-h``                   LOST              read           a sign on an atom with two hydrogens
``smiles:stereo-unsupported-unit``              LOST              read           a sign on a unit whose frame the reader
                                                                                 does not build
``smiles:stereo-allene-recentred``              REPAIRED          read           an interior sign moved to the midpoint
``smiles:stereo-allene-conflict``               LOST              read           conflicting signs on the same axis
``smiles:stereo-allene-bad-bonds``              LOST              read           an allene sign on a centre without two
                                                                                 double bonds
``smiles:stereo-allene-overfilled``             LOST              read           an allene terminal with more than two
                                                                                 substituents
``smiles:stereo-one-sided``                     LOST              read           a double bond with ``/`` or ``\`` on
                                                                                 one side only
``smiles:stereo-same-side``                     LOST              read           both substituents of one terminal
                                                                                 marked on one side
``smiles:stereo-unused-dirs``                   LOST              read           ``/`` or ``\`` marks that configure
                                                                                 nothing
``smiles:doubled-bond-direction``               REPAIRED          read           a direction token written twice, read
                                                                                 as one
``smiles:ring-bond-dir-conflict``               REPAIRED          read           a ring closure with opposite
                                                                                 directions; the opening wins
``smiles:cx-wavy-bond``                         LOST              read           ``w:`` leaves an atom or cumulene axis
                                                                                 explicitly unknown
``smiles:cx-wavy-bad-index``                    LOST              read           ``w:`` names no bond of the given atom
``smiles:cx-cis-trans-unknown``                 LOST              read           ``ctu:`` names a chain bond or ``w:``
                                                                                 names a terminal
``smiles:cx-ctu-bad-index``                     LOST              read           ``ctu:`` names a bond the string does
                                                                                 not have
``smiles:cx-ctu-not-applied``                   LOST              read           ``ctu:`` names a bond outside any
                                                                                 cis/trans unit
``smiles:cx-wedge-not-applied``                 LOST              read           a ``wU:``/``wD:`` naming no axial-like
                                                                                 unit, or beside coordinates
``smiles:cx-wedge-bad-index``                   LOST              read           ``wU:``/``wD:`` names a missing atom or
                                                                                 bond
``smiles:cx-wedge-contradictory``               LOST              read           the wedges on one axis or helix state
                                                                                 both senses
``smiles:cx-relative-flag-redundant``           INFO              read           an ``r`` flag beside a group that
                                                                                 already states it
``smiles:cx-relative-flag-unbacked``            LOST              read           an ``r`` flag without a relative group.
                                                                                 No group is inferred
``smiles:stereo-group-malformed``               LOST              read           the group field cannot be parsed
``smiles:stereo-group-empty``                   INFO              read           a group naming no atom
``smiles:stereo-group-bad-index``               LOST              read           a group naming an out-of-range atom
``smiles:stereo-group-duplicate``               LOST              read           two groups name the same atom or axis.
                                                                                 The first is kept
``smiles:stereo-group-renumbered``              REPAIRED          read           an id outside 1..63, renumbered
``smiles:stereo-group-refused``                 LOST              read           the setter refused a group
``smiles:cip-field-malformed``                  LOST              read           a ``{...}`` CIP field that cannot be
                                                                                 parsed
``smiles:cip-field-bad-descriptor``             LOST              read           a CIP field naming no descriptor
``smiles:cip-undetermined``                     INFO              read           a CIP field stating no determination
``smiles:cip-bad-index``                        LOST              read           a CIP field naming a missing atom
``smiles:cip-duplicate``                        LOST              read           two descriptors for one atom or bond.
                                                                                 The first is kept
``smiles:cip-refused``                          LOST              read           a descriptor the site cannot store
``smiles:brace-axis-duplicate``                 LOST              read           conflicting configurations on one axis.
                                                                                 The first is kept
``smiles:brace-axis-not-a-unit``                LOST              read           a ``{...}`` ``C<i>,<j>=`` axis configuration on
                                                                                 a bond that is no atropisomer axis
``smiles:brace-bond-not-a-bond``                LOST              read           a ``{...}`` ``B<i>,<j>=`` descriptor on atoms
                                                                                 that share no bond
``smiles:brace-bad-index``                      LOST              read           a ``{...}`` bond field naming a missing atom
``smarts:unresolved-stereo-dropped``            LOST              read           ``@?`` in a query, which no match can
                                                                                 test
``smiles:stereo-not-written``                   LOST              write          plain SMILES: an atropisomer, helix or
                                                                                 planar sign
``smiles:stereo-not-stereogenic``               INFO              write          a parity on a unit that is not
                                                                                 stereogenic
``smiles:stereo-group-dead``                    INFO              write          an ineffective membership omitted from
                                                                                 CXSMILES
``smiles:stereo-group-axis-ambiguous``          LOST              write          both owners also own another unit. The
                                                                                 lower one names the axis
``inchi:stereo-kind-not-represented``           LOST              inchi          a configured helix or planar unit
``inchi:enhanced-stereo-not-stated``            LOST              inchi          an AND or OR member, whose sign is not
                                                                                 stated
``stereo:bridgehead-unrealisable``              LOST              stereo         incompatible signs read as unknown or
                                                                                 cleared by validation
``stereo:bridgehead-racemate``                  REPAIRED          stereo         validation recovered an impossible set
                                                                                 as a racemate
``stereo:racemate-unsigned``                    REPAIRED          stereo         an unsigned AND singleton given a sign
``stereo:sign-cleared``                         REPAIRED          stereo         validation cleared an unsupported sign
``stereo:identity-approximate``                 INFO              stereo         a coupled block exceeded the exact
                                                                                 labelling budget
``stereo-groups:dead``                          INFO              stereo-groups  a member stating no configuration,
                                                                                 dropped
``stereo-groups:not-stereogenic``               INFO              stereo-groups  a parity on a non-stereogenic unit,
                                                                                 dropped
``stereo-groups:relabelled``                    INFO              stereo-groups  a member moved to its least label
``stereo-groups:phase``                         INFO              stereo-groups  a sign changed during canonicalization
``stereo-groups:wedge-dropped``                 INFO              stereo-groups  a wedge on an unconfigured unit
``stereo-groups:cip-dropped``                   INFO              stereo-groups  the new phase no longer supports the
                                                                                 descriptor
``edit:stereo-group-not-an-axis``               REPAIRED          edit           a pair owns no unit. Its group stays on
                                                                                 the lower atom
``edit:stereo-group-anchor-taken``              LOST              edit           an axis moved to an occupied anchor.
                                                                                 Its old label stays in place
``container:cip-dropped``                       LOST              edit:cip       an edit invalidated stored descriptors
``container:bond-group-bits-dropped``           LOST              read           obsolete bond flags ignored in a binary
                                                                                 record
``cip:assigned``                                INFO              cip            number of descriptors computed
``cip:undecided``                               REFUSED           cip            ranking cannot resolve the site
``cip:disagreed``                               REPAIRED          cip            a computed letter replaced a
                                                                                 conflicting claim
``cip:dropped``                                 LOST              cip            a claim lost its supporting
                                                                                 configuration
``isomers:amidine-ez``                          INFO              isomers        standardization dropped E/Z on a
                                                                                 mobile amidine C=N bond
``enrich:symmetry-unresolved``                  REFUSED           enrich         symmetry leaves more than one possible
                                                                                 target for a transfer
``enrich:no-unit-here``                         LOST              enrich         the source unit has no counterpart
``enrich:frame-mismatch``                       LOST              enrich         source directions cannot be mapped
``enrich:parity-conflict``                      INFO              enrich         the target kept its configuration
                                                                                 despite disagreement
``enrich:parity-overridden``                    REPAIRED          enrich         the source replaced a conflicting
                                                                                 configuration
``enrich:parity-cleared``                       LOST              enrich         a conflict cleared the configuration
``enrich:group-not-taken``                      INFO or LOST      enrich         a membership conflicts or no group id
                                                                                 is free
``enrich:parity-borrowed``                      REPAIRED          enrich         a missing configuration copied from the
                                                                                 source
``enrich:group-borrowed``                       REPAIRED          enrich         a group copied from the source
``enrich:layout-borrowed``                      REPAIRED          enrich         layout transferred, with the number of
                                                                                 old wedges removed
``pach:stereo-unit-gone``                       LOST              pach           a decoded sign has no matching unit
``pach:bond-group-unit-gone``                   LOST              pach           a decoded axis group kept on the lower
                                                                                 atom
``pach:cip-lost``                               LOST              pach           output omitted a descriptor
``pach:stereo-lost``                            LOST              pach           output omitted a configuration
``pach:stereo-groups-lost``                     LOST              pach           output omitted enhanced stereo
``pach:wedge-lost``                             LOST              pach           output omitted a wedge
``ctab:wedge-dropped``                          LOST              read           a wedge the setter refused
``ctab:configuration-out-of-range``             LOST              read           a stated configuration naming a missing
                                                                                 atom
``ctab:stereo-out-of-range``                    LOST              read           a collection naming a missing atom
``ctab:stereo-group-dropped``                   LOST              read           the setter refused an entry or a unit
                                                                                 already has a conflicting group
``ctab:chiral-flag-ignored``                    INFO              read           chiral flag 1 with no collection; not
                                                                                 read as ABS
``ctab:dimensionality-mismatch``                INFO              read           the ``2D``/``3D`` stamp disagrees with
                                                                                 z
``v2000:bad-bond-stereo``                       LOST              read           bond stereo not 0, 1, 3, 4 or 6
``v2000:cis-or-trans-on-non-double``            INFO              read           stereo 3 on a bond that is not double
``v2000:stereo-care``                           LOST              read           the stereo care box, a query field
``v2000:chiral-flag-contradicts-collection``    INFO              read           chiral flag 1 beside an AND or OR
                                                                                 collection
``v3000:chiral-flag-contradicts-collection``    INFO              read           chiral flag 1 beside an AND or OR
                                                                                 collection
``v3000:bond-bad-cfg``                          LOST              read           ``CFG=`` not a wedge code
``v3000:collection-unknown``                    LOST              read           a collection that is not
                                                                                 ``MDLV30/STE*``
``v3000:collection-no-group``                   REPAIRED          read           a numbered tag with no number, read as
                                                                                 1
``v3000:collection-wrong-object``               LOST              read           atoms in a bond collection or the
                                                                                 reverse
``v3000:collection-atom-ref``                   LOST              read           a missing atom index
``v3000:collection-bond-ref``                   LOST              read           a missing bond index
``v3000:collection-group-renumbered``           REPAIRED          read           an id above 63, renumbered
``v3000:collection-group-dropped``              LOST              read           an id above 63 with every id taken
``v3000:collection-namespaces-merged``          REPAIRED or LOST  read           an atom and a bond group share an id.
                                                                                 The latter moves to a free id or the
                                                                                 two groups coalesce
``v3000:collection-duplicate-member``           LOST              read           two collections name one unit. The
                                                                                 first is kept in file order
``v3000:collection-member-unconfigured``        INFO              read           a member the drawing leaves unset
``sgroup:stereo-label-promoted``                REPAIRED          read           a ``STEREOLABEL`` became a collection
``sgroup:stereo-label-conflict``                LOST              read           conflicting labels on the same site.
                                                                                 The first is kept
``sgroup:stereo-label-not-promoted``            INFO or LOST      read           an explicit group wins or the label
                                                                                 cannot supply a membership
``v2000:enhanced-stereo-not-written``           LOST              write          V2000 omits groups including ABS. The
                                                                                 chiral flag cannot encode them
``v2000:unlabelled-sign-flag``                  INFO              write          chiral flag 1 for signs in no
                                                                                 collection
``v3000:unlabelled-sign-flag``                  INFO              write          chiral flag 1 for signs in no
                                                                                 collection
``v3000:collection-split``                      LOST              write          mixed AND or OR collection. Bond
                                                                                 members use a free id if available
``v3000:collection-axis-unspelled``             REPAIRED          write          an axis named by its lower owner as an
                                                                                 atom
``sgroup:stereo-label-dead``                    INFO              write          a ``STEREOLABEL`` on no configured unit
``wedge:either-bond``                           LOST              read           an either bond overrides geometry or a
                                                                                 parity field
``wedge:drawing-field-disagree``                REFUSED           read           a drawn sign or either mark conflicts
                                                                                 with a stated field
``wedge:reanchored``                            REPAIRED          read           a wedge re-anchored at its wide end
``wedge:3d-wedge-overridden``                   LOST              read           in 3D a wedge contradicts the
                                                                                 coordinates
``wedge:no-coords-read``                        INFO              read           wedges and no coordinates; the parity
                                                                                 field is read
``wedge:hash-between-centres``                  INFO              read           a hash between two centres read at its
                                                                                 narrow end (IUPAC ST-0.5)
``wedge:non-stereogenic``                       LOST              read           a wedge on a non-stereogenic centre
``wedge:on-double-bond``                        LOST              read           an up or down wedge away from a centre
                                                                                 or atropisomer pivot
``wedge:undrawn-directions``                    LOST              read           a centre with too many undrawn
                                                                                 directions
``wedge:ambiguous-drawing``                     LOST              read           a 5 degree turn of one bond inverts the
                                                                                 sign
``wedge:ambiguous-parity-frame``                LOST              read           a parity field whose frame undrawn
                                                                                 bonds leave open
``wedge:degenerate-geometry``                   LOST              read           a degenerate layout of any kind
``wedge:collinear``                             LOST              read           a collinear double-bond layout
``wedge:same-side-substituents``                LOST              read           both substituents on one side of a
                                                                                 terminal (IUPAC ST-4.1)
``wedge:no-partner-terminal``                   LOST              read           the double bond partner terminal not
                                                                                 found
``wedge:bad-letter``                            LOST              read           a stated configuration letter that is
                                                                                 none
``wedge:ambiguous-bare-letter``                 LOST              read           a C or T with no references on a
                                                                                 2-substituted terminal
``wedge:wrong-ref-count``                       LOST              read           a C or T over other than four atoms
``wedge:wrong-bond``                            LOST              read           a C or T measured over another bond
``wedge:wrong-substituent``                     LOST              read           a C or T naming a non-substituent
``wedge:allene-chain-ends``                     LOST              read           an allene chain without two ends
``wedge:allene-terminals``                      LOST              read           allene terminals not identified
``wedge:allene-one-direction``                  LOST              read           an allene terminal with one direction
``wedge:allene-both-terminals``                 LOST              read           wedges on both allene terminals
``wedge:allene-same-direction``                 LOST              read           both bonds of one terminal wedged alike
``wedge:atropisomer-pivots``                    LOST              read           the partner pivot not found
``wedge:atropisomer-both-pivots``               LOST              read           wedges on both pivots
``wedge:atropisomer-same-direction``            LOST              read           both ring bonds of one pivot wedged
                                                                                 alike
``wedge:atropisomer-unsupported-mark``          LOST              read           a wedge outside the pivot's ring bonds
                                                                                 (IUPAC ST-1.7)
``wedge:helix-contradictory``                   LOST              read           the helix-end wedges state both senses
``wedge:hapto-not-bonded``                      LOST              read           in 3D an unbonded atom over a five-ring
                                                                                 face
``wedge:unsupported-kind``                      LOST              read           a kind the drawing reader does not read
``wedge:unsettled``                             LOST              read           the resolution did not settle
``wedge:no-coords-write``                       LOST              write          configured centres and no coordinates
``wedge:double-bond-no-coords``                 LOST              write          a cis/trans unit and no coordinates
``wedge:no-writable-bond``                      LOST              write          no bond carries a wedge that reproduces
                                                                                 the sign
``wedge:no-free-bond``                          LOST              write          every candidate bond already carries a
                                                                                 wedge
``wedge:ring-bond-wedge``                       INFO              write          centres wedged only on a ring bond
``wedge:crowded``                               INFO              write          centres sharing an atom with another
                                                                                 wedge
``cml:atom-parity-bad-value``                   LOST              read           nonnumeric or nonfinite ``atomParity``
``cml:atom-parity-wrong-ref-count``             LOST              read           ``atomRefs4`` not four atoms
``cml:atom-parity-unknown-atom``                LOST              read           ``atomParity`` naming a missing atom
``cml:atom-parity-phantom-twice``               LOST              read           the phantom direction named twice
``cml:atom-parity-wrong-frame``                 LOST              read           repeated or incorrect ligand references
``cml:atom-parity-conflict``                    LOST              read           opposite signs in the same frame
``cml:bond-stereo-empty``                       LOST              read           an empty ``bondStereo``
``cml:bond-stereo-unknown-letter``              LOST              read           a ``bondStereo`` letter not modelled
``cml:bond-stereo-unknown-convention``          LOST              read           a ``bondStereo`` dictionary not read
``cml:bond-stereo-convention-value-bad``        LOST              read           a convention value not 0, 1, 3, 4 or 6
``cml:bond-stereo-cis-or-trans-unknown``        LOST              read           MDL code 3 on a non-double bond
``cml:bond-stereo-wrong-ref-count``             LOST              read           a cis/trans ``bondStereo`` not over
                                                                                 four atoms
``cml:bond-stereo-unknown-atom``                LOST              read           a cis/trans ``bondStereo`` naming a
                                                                                 missing atom
``cml:atom-parity-unwritable``                  LOST              write          a centre whose bonds name fewer than
                                                                                 four atoms
``mrv:stereo-group-malformed``                  LOST              read           an invalid ``mrvStereoGroup`` token
``mrv:bond-stereo-empty``                       LOST              read           an empty ``bondStereo``
``mrv:bond-stereo-bad-letter``                  LOST              read           a letter not W, H, C or T
``mrv:bond-stereo-bad-value``                   LOST              read           a convention value not a number
``mrv:bond-stereo-bad-code``                    LOST              read           a convention value not 0, 1, 3, 4 or 6
``mrv:bond-stereo-foreign-dict``                LOST              read           a ``bondStereo`` dictionary not read
``mrv:bond-stereo-cis-trans-unknown``           LOST              read           MDL code 3 on a non-double bond
``cdx:stereo-groups-exhausted``                 LOST              read           an extra group joined group 63
``cdx:bond-stereo-group-unwritten``             LOST              write          no atom can name an axis membership
``polymers:enhanced-stereo-not-written``        LOST              write          HELM omits enhanced stereo
``mmcif:chem-comp-stereo``                      LOST              read           ``_chem_comp_bond`` stereo rows, not
                                                                                 modelled
``rdkit:chiral-tag-unsupported``                LOST              interop        a non-tetrahedral chiral tag
``rdkit:stereo-refs-missing``                   LOST              interop        missing reference atoms for a bond
``rdkit:cis-trans-unknown``                     LOST              interop        an explicitly unknown bond geometry
``rdkit:bond-stereo-unsupported``               LOST              interop        an unsupported bond stereo tag
``rdkit:stereo-not-placeable``                  LOST              interop        a configuration cannot be mapped to a
                                                                                 unit
``rdkit:stereo-group-unsupported``              LOST              interop        an unsupported group kind
``rdkit:stereo-group-renumbered``               INFO              interop        a group id was reassigned
``rdkit:stereo-group-overflow``                 LOST              interop        no id free for a group
``rdkit:stereo-group-duplicate``                LOST              interop        a second group on the same unit
``rdkit:stereo-group-unresolved``               LOST              interop        a bond group names no axis
``cdk:stereo-element-no-equivalent``            LOST              interop        an unsupported stereo element
``cdk:stereo-element-read-error``               LOST              interop        a stereo element could not be read
``cdk:tetrahedral-not-placeable``               LOST              interop        a tetrahedral frame cannot be mapped
``cdk:cis-trans-not-placeable``                 LOST              interop        a bond frame cannot be mapped
``cdk:allene-not-placeable``                    LOST              interop        an allene frame cannot be mapped
``indigo:tetrahedral-unit-not-found``           LOST              interop        no matching tetrahedral unit
``indigo:tetrahedral-pyramid-invalid``          LOST              interop        the pyramid disagrees with the unit's
                                                                                 references
``indigo:stereo-group-converted-as-abs``        LOST              interop        the sign survives without its AND or OR
                                                                                 group
``indigo:cis-trans-not-importable``             LOST              interop        bond geometry cannot be imported
``openbabel:tetrahedral-not-placeable``         LOST              interop        a tetrahedral frame cannot be mapped
``openbabel:cis-trans-not-placeable``           LOST              interop        a bond frame cannot be mapped
``cdk:stereo-kind-not-representable``           LOST              export         a unit has no CDK representation
``cdk:cis-trans-frame-not-found``               LOST              export         a bond frame cannot be built
``cdk:cis-trans-framing-bond-absent``           LOST              export         a framing bond is missing
``cdk:cis-trans-config-not-readable``           LOST              export         parity cannot be read in CDK's frame
``cdpkit:stereo-kind-not-representable``        LOST              export         a unit has no CDPKit representation
``cdpkit:cis-trans-frame-not-found``            LOST              export         a bond frame cannot be built
``cdpkit:cis-trans-bond-not-found``             LOST              export         the double bond is missing
``cdpkit:cis-trans-config-not-readable``        LOST              export         parity cannot be read in CDPKit's frame
``indigo:stereo-kind-not-representable``        LOST              export         a unit has no Indigo representation
``indigo:cis-trans-requires-coordinates``       LOST              export         geometry requires a 2D layout
``openbabel:stereo-kind-not-representable``     LOST              export         a unit has no Open Babel representation
``openbabel:cis-trans-frame-not-found``         LOST              export         a bond frame cannot be built
``openbabel:allene-not-representable``          LOST              export         an allene configuration omitted
``clean2d:cis-trans-inverted``                  LOST              clean2d        the new layout depicts the opposite
                                                                                 bond configuration
``depict:rewedged``                             INFO              depict         a stored wedge reads the other sign in
                                                                                 this layout
``depict:unwedged``                             INFO              depict         no wedge could be drawn for a centre
``depict:crossed``                              INFO              depict         a collinear or degenerate C=C, drawn
                                                                                 crossed
``depict:crossed-contradiction``                INFO              depict         the layout draws the other C=C sign,
                                                                                 drawn crossed
==============================================  ================  =============  =======================================

Five families of records have further details on the pages for the corresponding operations.

==================================  ===============  ================
Rules                               Stage            Page
==================================  ===============  ================
``cip:*``                           ``cip``          :doc:`molecule`
``enrich:parity-*``                 ``enrich``       :doc:`molecule`
``pach:*-lost``                     ``pach``         :doc:`pach`
``heal:*``                          ``heal``         :doc:`reactions`
``reconstruct:stereo-mismatch``     ``reconstruct``  :doc:`reactions`
==================================  ===============  ================
