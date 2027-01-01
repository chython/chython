Input / Output
==============

Read and write molecules and reactions, inspect reader diagnostics, and build molecules from
coordinate records. The format table shows the entry points available from ``chython``.


One Name, Both Directions
-------------------------

For bidirectional calls, pass a container to write it or text or bytes to read a record. The
named readers and writers make the direction explicit. The SDF, RDF, and MOL2 streamed readers
process one record at a time.

=================  ==============  =====================================  ==================================
Format             Both ways       Import only                            Export only
=================  ==============  =====================================  ==================================
SMILES             ``smiles``      ``read_smiles``,                       ``write_smiles``,
                                   ``read_reaction_smiles``               ``write_reaction_smiles``,
                                                                          ``detached_smiles``
InChI              ``inchi``       ``inchi_to_molecule``                  ``molecule_to_inchi``,
                                                                          ``inchikey``
IUPAC name         ``iupac``       --                                     --
MDL molfile        ``mol``         --                                     --
MDL RXN            ``rxn``         --                                     --
ChemDraw CDX       ``cdx``         --                                     --
ChemDraw CDXML     ``cdxml``       --                                     --
ChemAxon CXON      ``cxon``        ``read_cxon``                          ``write_cxon``
Ketcher KET        ``ket``         ``read_ket``                           ``write_ket``
HELM               ``helm``        --                                     --
BILN               ``biln``        --                                     --
MRV                ``mrv``         ``read_mrv``                           ``write_mrv``
CML                ``cml``         ``read_cml``                           ``write_cml``
XML detection      --              ``read_xml``                           --
pach               ``pach``        ``unpach``/``unpack``, ``pach_load``,  ``pach_dump``,
                                   ``reaction_pach_load``                 ``reaction_pach_dump``
SMARTS / SMIRKS    --              ``smarts``, ``read_smirks``            -- (a query has no string form)
MOL2               --              ``mol2``, ``read_mol2``, ``mol2_mol``  --
XYZ                --              ``xyz``                                --
PDB / mmCIF        --              ``pdb``, ``mmcif``, ``read_pdb``,      --
                                   ``read_mmcif``
SDF / RDF files    --              ``SDFRead``, ``RDFRead``               ``SDFWrite``, ``ESDFWrite``,
                                                                          ``RDFWrite``, ``ERDFWrite``
arena              --              ``MoleculeContainer.from_bytes``       ``mol.to_bytes()``
=================  ==============  =====================================  ==================================

See :doc:`polymers` for HELM and BILN and :doc:`pach` for the binary pack API and wire format.

``inchikey()`` generates a one-way identifier. XYZ, PDB and mmCIF readers return coordinate
records. Use the format's ``build_molecule()`` to make a molecule. For XYZ, use
``perceive_bonds()`` to derive connectivity from the geometry. For a ligand whose connectivity
is available and whose orders must be inferred, use ``saturate()``. See :doc:`standardize`.


.. _io-diagnostics:

Reading diagnostics
-------------------

Most readers attach findings to the returned container as ``mol.log`` or ``rxn.log`` in stage
``'read'``. Coordinate readers attach them to the ``XYZFrame`` or ``PDBRecord``. Where the API
takes a ``log=`` list, it also reports findings there. For CIF, PDB, XYZ, or XML documents with several
records, that list can contain findings for the entire document. Use each record's own log for its
findings. Writers that accept ``log=`` report export decisions there. ``SDFWrite.write()`` and
``RDFWrite.write()`` return their logs directly.

A ``LogRecord`` has a ``rule`` identifier, affected stable atom IDs in ``atoms``, a ``message``, and
``severity``, ``stage``, and ``subject`` fields. On a container log, ``by_stage()``,
``by_severity()``, and ``by_subject()`` return matching records. ``repaired()``, ``lost()``, and
``refused()`` filter by severity. ``atoms_touched(stage=None)`` returns the set of affected IDs.

Use the rule identifier to select findings programmatically and the message when displaying
them. SDF and RDF collect unreadable records in ``failed``. MOL2 retains a failure in the output
at the original position.


String Parsers
--------------

SMILES
~~~~~~

``smiles(data, log=None, *, spec='')`` reads SMILES or CXSMILES text as a molecule or reaction. Given
a container, it writes a SMILES string. ``spec=`` selects the output format.

.. testcode::

    from chython import smiles

    mol = smiles('CCO')          # ethanol
    mol = smiles('c1ccccc1')     # benzene (aromatic)
    mol = smiles('[Cu+2]')       # copper ion
    mol = smiles('C/C=C/C')     # trans-2-butene (with stereo)

    # Reaction SMILES
    rxn = smiles('[CH3:1][OH:2]>>[CH3:1][NH2:3]')

    # and back, for a molecule and for a reaction alike.  `m` writes the map numbers, which the
    # default spec does not: an atom-to-atom mapping is a claim about one record, not part of the
    # structure's identity.
    print(smiles(mol), smiles(rxn), smiles(rxn, spec='m'), sep='\n')

.. testoutput::

    C(/C)=C\C
    CO>>CN
    [CH3:1][OH:2]>>[CH3:1][NH2:3]

``read_smiles(text, log=None)`` makes the read direction explicit.
``read_reaction_smiles(text, log=None)`` requires a reaction arrow. Both raise ``IncorrectSmiles``
(a ``ValueError`` subclass) for unreadable syntax. Recoverable findings go on the returned
container's log and into the supplied ``log`` list. ``smiles(mol, spec='a')`` uses the same format
as ``format(mol, 'a')``.

.. testcode::

    from chython import read_smiles

    log = []
    for line in ('CCO', 'C-1CCCCC=1'):
        record = read_smiles(line, log)
    print(len(log), 'line(s) about the whole run')

.. testoutput::

    1 line(s) about the whole run

Two export methods write a string meant to be **concatenated** rather than read on its own, which is why
neither is canonical, neither is cached and neither is a ``format()`` spec: the result is a function of
the atoms the caller named, not of the molecule alone.

``sticky_smiles()`` writes a traversal that starts at one named atom and ends at another. ``remove_*``
drops that end's atom token and ``keep_bond_*`` keeps its bond token, so a piece can be left open at
either end:

.. testcode::

    ethanolamine = smiles('OCCN')
    print(ethanolamine.sticky_smiles(left=1, right=4))
    print(ethanolamine.sticky_smiles(left=1, remove_left=True, keep_bond_left=True))

.. testoutput::

    OCCN
    -CCN

``detached_smiles()`` cuts bonds instead, leaving each cut as an **open ring bond**: the halves are
separate ``.`` components of the text and the shared closure id is what makes them one molecule again.
``cuts`` is ``{attachment id: (keep, drop)}``, the pair ordered because ``C-C`` does not say which half
the caller wants, and an attachment id is 10..99 -- a two-digit ``%nn`` closure no ordinary written ring
uses:

.. testcode::

    from chython import DetachedSmiles

    amine = smiles('OCCN').detached_smiles({10: (2, 1)})       # keep the chain, drop the oxygen
    aryl = smiles('c1ccccc1Br').detached_smiles({10: (6, 7)})  # keep the ring, drop the bromine
    print(amine.text, aryl.text)
    print(smiles(DetachedSmiles.join(amine, aryl).text))

.. testoutput::

    C%10CN c1c%10cccc1
    c1c(cccc1)CCN

``join`` is a static call over the pieces: it concatenates the bodies as components and reports what is
left open, so an enumeration builds strings and parses once at the end. ``reserve`` withholds another
fragment's attachment ids, which is how several pieces are written for one join without colliding.
:doc:`reactions` documents the corpus-driven form of the same operation, where a row of ``roles.tsv``
decides where the cut goes.


InChI
~~~~~

``inchi(data, *, standard=True, options=None)`` reads an ``InChI=`` string or writes a molecule.
The wheel ships libinchi. Check availability with ``inchi_library_loaded()``. A source build can
load a compatible shared library explicitly with ``ich_load_library(path)``, which returns a bool.
The conversion functions raise ``ImportError`` if the library is unavailable and ``ValueError``
if parsing or generation fails. ``inchikey(mol)`` generates a key from Standard InChI.

.. testcode::

    from chython import inchi, inchikey

    mol = inchi('InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3')   # ethanol from InChI
    text = inchi(mol)                                  # and back
    key = inchikey(mol)                                # one-way: nothing reads a key back

    print(mol.inchi)                                   # the same two, as properties
    print(mol.inchikey)

.. testoutput::

    InChI=1S/C2H6O/c1-2-3/h3H,2H2,1H3
    LFQSCWFLJHTTHZ-UHFFFAOYSA-N

``inchi_to_molecule(text)``, ``molecule_to_inchi(mol, *, standard=True, options=None)`` and
``molecule_to_inchikey(mol)`` make the direction explicit. Use ``standard=False`` to request
non-standard InChI and pass libinchi flags as a string to ``options``. Chython adjusts the flag
prefix for the platform. The properties use the defaults.

.. testcode::

    from chython import molecule_to_inchi

    butene = smiles('C/C=C/C')
    print(butene.inchi)
    print(molecule_to_inchi(butene, options='-SNon'))   # no stereo

.. testoutput::

    InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3/b4-3+
    InChI=1S/C4H8/c1-3-4-2/h3-4H,1-2H3

Both properties raise ``ImportError`` when libinchi is not loaded, and neither is cached: a string
cached on a mutable container outlives the edit that makes it wrong.

Standard InChI has no layer for an AND or OR stereo group. Such a member's sign is not written, the
rest are written from the least labelling of the same meaning (:doc:`stereo`), and one LOST
``inchi:enhanced-stereo-not-stated`` record goes to ``mol.log``; so two labellings of one meaning write
one InChI, while ``==`` tells them apart until ``canonicalize_stereo_groups()`` runs. ABS labels and
unlabelled signs are written as drawn:

.. testcode::

    racemate = smiles('C[C@H](O)[C@H](O)[C@H](O)C |&1:1,5,&2:3|')
    same = smiles('C[C@H](O)[C@H](O)[C@H](O)C |a:1,5,&1:3|')
    assert racemate != same and racemate.inchi == same.inchi
    print(racemate.inchi)
    print([r.rule for r in racemate.log])
    print(smiles('C[C@H](O)CC |a:1|').inchi)

.. testoutput::

    InChI=1S/C5H12O3/c1-3(6)5(8)4(2)7/h3-8H,1-2H3
    ['inchi:enhanced-stereo-not-stated']
    InChI=1S/C4H10O/c1-3-4(2)5/h4-5H,3H2,1-2H3/t4-/m0/s1


.. _iupac-names:

IUPAC Names
~~~~~~~~~~~

Use ``iupac(name, /, *, log=None)`` to parse a name into a ``MoleculeContainer``. Use
``iupac(mol, /, *, engine=None, log=None)`` to generate a name from a molecule.

Reading names with OPSIN
^^^^^^^^^^^^^^^^^^^^^^^^

Install ``jpype1`` and a Java runtime, then point ``OPSIN_PATH`` at the OPSIN JAR with dependencies.
You can also assign a list of JAR paths to ``chython.class_paths``. Set the paths before the first
call that starts the JVM, including CDK calls in the same process.

.. testcode::
    :skipif: __import__('importlib.util').util.find_spec('jpype') is None or not any(__import__('os').path.isfile(str(p)) for p in __import__('chython').class_paths if 'opsin' in str(p).lower())

    from chython import iupac, smiles

    records = []
    acid = iupac('acetic acid', log=records)
    assert acid == smiles('CC(=O)O')
    assert records[0].rule == 'iupac:parsed-by-opsin'

Chython parses the SMILES that OPSIN produces and records it in ``acid.log.by_stage('interop')``.
Pass ``log=`` to get a copy of the records in a list. A name OPSIN rejects raises
``chython.exceptions.ToolkitError`` with the parser's message.

Writing names with Openclatura, NISPO, or Orthonym
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``iupac(mol, engine='nispo')`` selects an engine for that call. ``iupac(mol)`` and ``mol.iupac``
use ``chython.iupac_engine``, which defaults to ``'openclatura'`` on every Python version. Choose
``'nispo'`` or ``'orthonym'`` on Python 3.10. Every call or property access converts the current
molecule to RDKit and runs the selected writer.

.. list-table::
   :header-rows: 1

   * - ``engine=``
     - Python
     - Install
   * - ``'openclatura'``
     - 3.11+
     - ``pip install 'chython[rdkit,iupac]'``
   * - ``'nispo'``
     - 3.10+
     - ``pip install 'chython[rdkit,iupac-nispo]'``
   * - ``'orthonym'``
     - 3.10+
     - ``pip install 'chython[rdkit,iupac-orthonym]'`` and a Java runtime

``iupac-openclatura`` is an alias for the ``iupac`` extra.

.. testcode::
    :skipif: __import__('importlib').util.find_spec('openclatura') is None or __import__('importlib').util.find_spec('rdkit') is None

    from chython import iupac, smiles

    alcohol = smiles('CCO')
    assert iupac(alcohol, engine='openclatura') == 'ethanol'
    assert alcohol.iupac == 'ethanol'  # with the default engine

.. testcode::
    :skipif: __import__('importlib').util.find_spec('nispo') is None or __import__('importlib').util.find_spec('rdkit') is None

    import chython
    from chython import iupac, smiles

    aspirin = smiles('CC(=O)Oc1ccccc1C(=O)O')
    name = iupac(aspirin, engine='nispo')
    assert name == '2-(acetyloxy)benzoic acid'

    previous = chython.iupac_engine
    chython.iupac_engine = 'nispo'
    try:
        assert aspirin.iupac == name
    finally:
        chython.iupac_engine = previous

The writer returns a string or ``None`` if the engine declines the structure. An unknown engine
name raises ``ValueError``. A missing writer dependency raises ``ImportError``. Atom map numbers
are omitted when converting to RDKit for naming. Pass ``log=`` to collect conversion diagnostics.

``iupac(aspirin, engine='orthonym')`` uses Orthonym, which reads each generated name back with OPSIN.
On first use it downloads the OPSIN and centres JARs to ``~/.cache/orthonym``. If Chython's OPSIN
reader or CDK started the JVM first, Orthonym launches a ``java`` subprocess per name. If Orthonym
starts the JVM first, it uses its own classpath and CDK is unavailable in that process.


MDL MOL and RXN Blocks
~~~~~~~~~~~~~~~~~~~~~~

``mol(data, *, version=None, meta=None, ignore_stereo=False, log=None)`` reads a molfile block or
writes a molecule to text. ``rxn(data, *, version=None, ignore_stereo=False, log=None)`` does the
same for a reaction block. Use ``SDFRead`` and ``RDFRead`` below for files with multiple records.

* On read, ``ignore_stereo=True`` skips stereo interpretation. The input version is detected from
  the block. ``mol()`` also accepts the ``$$$$`` terminator of an SD record.
* On write, ``version=None`` selects V2000 if it fits and V3000 when required, for example by
  AND/OR stereo groups. Set ``version=2000`` or ``version=3000`` to choose explicitly. Check the
  export log when forcing V2000, which can omit unsupported features or raise on overflows.
* ``mol(..., meta=None)`` writes the molecule's data fields after ``M  END``. Pass a mapping or
  pairs to supply replacement fields, or ``meta={}`` for an empty set of fields.

``chython.formats.ctfile.needs_v3000(molecule)`` returns the reason auto mode would use V3000 or
``None`` when V2000 suffices. Unreadable or unsupported blocks raise subclasses of
``chython.formats.ctfile.CtfileError``.

.. testcode::

    from chython import mol, rxn as rxn_block

    mol_block = """
      Mrv2211 03232310102D

      3  2  0  0  0  0            999 V2000
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        1.5400    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        3.0800    0.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
      1  2  1  0  0  0  0
      2  3  1  0  0  0  0
    M  END
    """
    ethanol = mol(mol_block)
    block = mol(ethanol)                 # and back, V2000 unless the molecule needs V3000

    oxidation = smiles('CCO>>CC=O')
    assert rxn_block(rxn_block(oxidation, version=3000)) == oxidation

Stereo is read from the wedges, or from the coordinates in 3D.  A drawing that states no configuration
-- an either bond, a sign one 5 degree bond turn inverts, both substituents of a double-bond end on one
side -- leaves the element unset and logs why.  The chiral flag is not an ABS label: a configuration
outside every collection is stored as drawn.  The rules are tabled in :doc:`stereo`.


XYZ Coordinates
~~~~~~~~~~~~~~~

``xyz(text, *, log=None)`` reads XYZ text into a list of ``XYZFrame`` objects. A frame exposes
``title``, ``stated_count``, ``atoms``, and ``log``. Each ``XYZAtom`` carries ``element``, ``isotope``,
and ``x``, ``y``, ``z`` in ångströms. ``len(frame)`` counts the atoms that could be read. The optional
list receives messages from all frames.

.. testcode::

    from chython import xyz

    xyz_text = """3
    water
    O  0.000  0.000  0.000
    H  0.757  0.586  0.000
    H -0.757  0.586  0.000
    """
    frames = xyz(xyz_text)
    frame = frames[0]    # XYZFrame; atoms and coordinates, no bonds

Every frame in the string comes back, so a trajectory reads whole rather than first-frame-only.

For XYZ data, import ``build_molecule`` from ``chython.formats.xyz``. The top-level
``chython.build_molecule`` handles PDB and mmCIF records.

``build_molecule(frames, *, log=None)`` accepts a frame or a sequence of frames.
The first frame supplies the atoms. Each compatible frame becomes a conformer. The new molecule
starts with disconnected atoms, and its log includes the reader and builder findings.

.. testcode::

    from chython.formats.xyz import build_molecule

    frame_mol = build_molecule(frames)   # the water frames read above
    print(len(frame_mol), len(list(frame_mol.bonds())), frame_mol.has_3d)

.. testoutput::

    3 0 True

Every atom states **zero** implicit hydrogens, which is the format's own statement: an XYZ record lists
every atom, so a hydrogen not written is a hydrogen not there. Two explicit passes finish the job —
``perceive_bonds()`` reads the connectivity out of one stored model, and ``saturate()`` raises the orders
the hydrogen counts force. Both are documented in :doc:`standardize`.

.. testcode::

    from chython import perceive_bonds

    print(perceive_bonds(frame_mol), frame_mol)

.. testoutput::

    True [H]O[H]

``xyz_conformers(molecule, frames, *, log=None)`` takes a molecule the caller already has. It
stores the frames as its conformers and returns how many landed. Atoms match **positionally** — frame
atom *i* is ``molecule.atom_numbers[i]`` — and a frame whose length or element sequence disagrees with
the molecule is logged and skipped, the rest still landing. Frames append to whatever models the
molecule already carries, and each frame's ordinal in the sequence becomes its ``ext_index``.

.. testcode::

    from chython import smiles, xyz_conformers

    water = smiles('O([H])[H]')          # O, H, H -- the frame's order
    stored = xyz_conformers(water, frames)
    print(stored, len(water.conformers), water.conformer(0).ext_index)
    print(water.conformer(0).xyz_of(water.atom_numbers[1]))

.. testoutput::

    1 1 0
    (0.757, 0.586, 0.0)


SMARTS
~~~~~~

``smarts(text, log=None)`` and ``read_smarts(text, log=None)`` parse a pattern into a ``QueryContainer``
for substructure matching. Invalid patterns raise ``IncorrectSmarts``. ``read_smirks(text, log=None,
*, rule_id=None)`` reads a reaction template. See :doc:`substructure` and :doc:`reactions`.

.. testcode::

    from chython import smarts

    q = smarts('[C;r5,r6;a]-;!@[C;h0,h1]')
    print(len(q), 'atoms')

.. testoutput::

    2 atoms

A ``QueryContainer`` is a sealed query, not a string: it has no SMARTS round trip, so print what you
want to know about it rather than the container itself.


File Readers
------------

.. testsetup::

    # Write the sample files that the file-reading examples below open.
    from chython import smiles as _s, SDFWrite as _SW, RDFWrite as _RW, ReactionContainer as _RC
    import gzip as _gz, zipfile as _zf, tarfile as _tf, io as _io

    _benzene = _s('c1ccccc1')
    _benzene.set_title(b'benzene')
    _aspirin = _s('CC(=O)Oc1ccccc1C(=O)O')
    _aspirin.set_title(b'aspirin')

    with _SW('molecules.sdf') as _f:
        _f.write(_benzene)
        _f.write(_aspirin)

    _rxn_eg = _RC(reactants=(_s('CCO'),), products=(_s('CC=O'),))

    with _RW('reactions.rdf') as _f:
        _f.write(_rxn_eg)
        _f.write(_rxn_eg)

    _rdf_buf = _io.StringIO()
    with _RW(_rdf_buf) as _f:
        _f.write(_rxn_eg)
    _rdf_text = _rdf_buf.getvalue()

    with _gz.open('data.rdf.gz', 'wt') as _f:
        _f.write(_rdf_text)

    with _zf.ZipFile('data.zip', 'w') as _f:
        _f.writestr('data.rdf', _rdf_text)

    _rdf_bytes = _rdf_text.encode()
    with _tf.open('data.tar.gz', 'w:gz') as _f:
        _info = _tf.TarInfo(name='data.rdf')
        _info.size = len(_rdf_bytes)
        _f.addfile(_info, _io.BytesIO(_rdf_bytes))

    with open('molecules.smi', 'w') as _f:
        _f.write('c1ccccc1 benzene\n')
        _f.write('CC(=O)Oc1ccccc1C(=O)O aspirin\n')


SDF / RDF
~~~~~~~~~

``SDFRead(file, *, ignore_stereo=False)`` reads molecules one SD record at a time. An embedded
``$RXN`` block can also yield a reaction. ``RDFRead(file, *, ignore_stereo=False)`` reads both
molecules (``$MFMT``) and reactions (``$RFMT``) from an RDfile. Both detect V2000 and V3000 per
record. Set ``ignore_stereo=True`` to skip stereo interpretation.

A reader accepts a path or a text stream. Its context manager closes files it opened. For a
stream you supplied, use the stream's context manager or call ``reader.close(force=True)``.

.. testcode::

    from chython import SDFRead, RDFRead

    # The name line and the data fields are ON THE MOLECULE
    with SDFRead('molecules.sdf') as reader:
        for mol in reader:
            print(mol.title, dict(mol.meta))

.. testoutput::

    benzene {}
    aspirin {}

``reader.record`` is the current container. ``reader.title``, ``reader.meta`` and ``reader.log``
expose its title, metadata and diagnostics. Read ``reader.version``, ``reader.program`` and
``reader.comment`` in the loop for the current record's framing. SDF readers also expose
``sgroups`` and ``unknown_hydrogens``. RDF readers expose the file's ``date`` and ``file_log`` as
the file is consumed.

``next(reader)``, ``read_record()`` and ``read_structure()`` advance to the next readable record
or raise ``StopIteration``. ``read(amount=None)`` returns a list of the remaining records. Pass an
integer to cap the number returned. ``tell()`` gives the zero-based input record index, including
records that failed, and starts at ``-1``.

.. testcode::

    # Iterate reactions from RDF
    with RDFRead('reactions.rdf') as reader:
        for rxn in reader:
            print(rxn)

.. testoutput::

    C(C)O>>C(C)=O
    C(C)O>>C(C)=O

.. testcode::

    # Read all at once
    with SDFRead('molecules.sdf') as reader:
        mols = reader.read()

    # Read a limited batch
    with SDFRead('molecules.sdf') as reader:
        first_100 = reader.read(amount=100)

    # Generator: get first record, then read rest
    with RDFRead('reactions.rdf') as f:
        first = next(f)
        rest = f.read()

Pathlib supported:

.. testcode::

    from pathlib import Path

    with RDFRead(Path('reactions.rdf')) as r:
        rxn = next(r)

Opened file objects supported (text mode):

.. testcode::

    with open('reactions.rdf') as f, RDFRead(f) as r:
        rxn = next(r)

Both readers collect unreadable records in ``reader.failed`` and continue. A ``FailedRecord``
provides ``position``, the original ``lines`` or joined ``text``, and the ``error`` exception.
Check ``failed`` after consuming the reader.

.. testcode::

    from io import StringIO
    from chython import SDFRead, mol as mol_block, smiles

    valid = smiles('CCO')
    sd_text = 'incomplete record\n$$$$\n' + mol_block(valid) + '\n$$$$\n'
    with SDFRead(StringIO(sd_text)) as reader:
        assert reader.read(1) == [valid]
        assert reader.tell() == 1
        failure, = reader.failed
        assert failure.position == 0
        assert 'incomplete record' in failure.text


CML and MRV
~~~~~~~~~~~

``cml(data, *, log=None, title=None, indent='  ')`` and ``mrv(...)`` read CML and Marvin MRV XML.
Both return a list of molecules when reading, even for a one-molecule document. They write XML
when given a molecule or a nonempty list or tuple of molecules.

``read_cml(source, *, log=None, ignore_stereo=False, **kwargs)`` and ``read_mrv(...)`` accept XML
text, bytes, a filesystem path, or an open text or binary stream. A string without ``<`` is taken
as a path. ``read_xml(...)`` detects the dialect from the document. The named readers expose
``ignore_stereo=True`` and forward XML options such as ``engine=`` and ``max_depth=``. The default
engine is ``defusedxml`` when installed, otherwise ``stdlib``. The default depth limit is 200.
The default DTD policy (``allow_dtd=False``) strips external declarations and rejects internal
subsets. Document failures raise ``MalformedXml``, ``UnsupportedXml`` or ``ForbiddenXml``, all
subclasses of ``XmlError``.

.. testcode::

    from chython import smiles, mrv, read_mrv

    mol = smiles('c1ccccc1')

    mrv_string = mrv(mol)          # a molecule, or a list of them, out to MRV XML
    mols = mrv(mrv_string)         # XML text back to a list of MoleculeContainer

    # Read an MRV file through the named reader
    with open('structures.mrv', 'w') as fh:
        fh.write(mrv_string)
    assert read_mrv('structures.mrv') == [mol]


ChemAxon CXON and Ketcher KET
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``cxon(data)`` and ``ket(data)`` write JSON text from a molecule or reaction. Both also read JSON
text, bytes, a decoded ``dict``, a ``pathlib.Path``, or an open text or binary stream. Use
``read_cxon``, ``read_ket``, ``write_cxon`` or ``write_ket`` to state the direction explicitly.
Writers accept ``indent=`` for pretty printing, and readers accept ``ignore_stereo=True`` to skip
stereo perception.

CXON returns a single container for a one-record document and a list for an empty or multi-record
document. Pass a list or tuple of molecules and reactions to write a multi-record CXON document.
A KET sketch without an arrow reads as one molecule with possibly disconnected components.
A single-arrow KET sketch reads as a reaction whose participants are assigned by their positions
relative to the arrow.

Both formats carry atom maps, isotopes, charges, radicals, implicit hydrogen counts, coordinates
and stereo drawn with wedges or double-bond geometry. Call ``clean2d()`` before export when the
structure needs a drawing to express its stereo. KET export arranges the reaction participants
around an arrow and leaves the source coordinates intact.

CXON accepts explicit structures. Unsupported features and multi-arrow KET reactions raise
``UnsupportedStructureJson``. Invalid documents raise ``MalformedStructureJson``. When converting
to or from molecule and reaction containers, omissions such as S-groups are reported through
``log=``. Both exception types inherit from ``StructureJsonError``.

.. testcode::

    from chython import cxon, ket, smiles

    molecule = smiles('C[C@H](O)F')
    molecule.clean2d()
    cxon_text = cxon(molecule, indent=2)
    assert cxon(cxon_text) == molecule

    reaction = smiles('[CH3:1]Br>O>[CH3:1]O')
    reaction.clean2d()
    assert ket(ket(reaction)) == reaction

Ketcher queries and R-groups
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

``read_ket`` returns a ``KetDocument`` when a sketch contains query atoms, query bonds, hydrogen
bonds, or R-group definitions or attachments. ``write_ket(document)`` exports the original JSON
fields, including custom SMARTS, fragment alternatives, attachment points and R-group logic. ``document.data``
returns a copy of the decoded JSON and ``document.r_groups`` returns the R-group definitions
in canvas order. Use ``read_ket(source, as_document=True)`` to retain the complete sketch for any
supported input. Fields that KET also uses for explicit structures, such as ``implicitHCount`` and
``explicitValence``, do not on their own select document mode.

Use ``document.as_query()`` to compile a supported drawing into a ``QueryContainer``. It handles
included and excluded atom lists, the A/Q/M/X labels and their hydrogen-inclusive forms, bond
alternatives, ring and chain bonds, substitution counts including “as drawn,” and KET
``hCount`` constraints. It also accepts simple custom atom and bond SMARTS, including
``[N;!H0]`` and ``-,=;!@``. A custom expression replaces the atom label or bond type.
Additional constraints such as substitution count and bond topology still apply.
The query preserves the drawn bond orders, and an atom constraint
that allows hydrogen can match a hydrogen atom present in the target graph. For a single-arrow
reaction, ``as_query()`` returns a ``KetReactionQuery`` with ``reactants``, ``agents``, and
``products`` tuples of queries. Atom maps and fragments drawn without plus signs are retained.

Advanced constraints such as exact implicit hydrogen counts, connectivity, positive ring bond
counts, and Markush alternatives remain in the document. Attempting to compile any constraint
the native matcher cannot express raises ``UnsupportedStructureJson``. Indigo's
``loadQueryMolecule()`` accepts the exported KET for constraints such as exact ``implicitHCount``.

Bare and singly numbered Ketcher R labels read as R markers. For a document with R-group
definitions, ``document.scaffold(log=records)`` builds the canvas as an explicit structure and
logs the definitions and attachment information omitted from that structure. A site referencing
multiple groups becomes an unnumbered R marker in the scaffold. A canvas containing query atoms
or bonds raises ``UnsupportedStructureJson`` when converted to a scaffold.

.. testcode::

    from json import loads
    from chython import read_ket, smiles, write_ket

    drawing = {
        'root': {'nodes': [{'$ref': 'mol0'}]},
        'mol0': {
            'type': 'molecule',
            'atoms': [{'type': 'atom-list', 'elements': ['N', 'O']}, {'label': 'C'}],
            'bonds': [{'type': 5, 'atoms': [0, 1]}],
        },
    }
    document = read_ket(drawing)
    query = document.as_query()
    assert query <= smiles('C=O')
    assert query <= smiles('CN')
    assert not query <= smiles('CS')
    assert loads(write_ket(document)) == drawing


CDX and CDXML
~~~~~~~~~~~~~

ChemDraw's binary CDX and its XML spelling CDXML are one object tree. ``cdx()`` takes and returns
``bytes``, ``cdxml()`` text, and **the document decides what a read returns**: one holding a reaction
step is a ``ReactionContainer``, any other is **one molecule**, every structure on every page as
components, the way a molfile holds disconnected pieces. Both write a molecule or a reaction:

.. testcode::

    from chython import cdx, cdxml

    text = cdxml(smiles('CCO'))    # no layout: written at the origin, and logged
    data = cdx(cdxml(text))        # CDXML in, CDX bytes out
    assert cdx(data) == smiles('CCO')

    reaction = smiles('[CH3:1][C:2](=O)O.C[OH:3]>>[CH3:1][C:2](=O)[O:3]C')
    back = cdxml(cdxml(reaction))
    assert str(back) == str(reaction)
    assert back.products[0].atom(4).map_number == 3

``cdx(data, *, step=None, ignore_stereo=False, log=None)`` and ``cdxml(...)`` take the same
options. ``ignore_stereo=True`` applies on read. Pass a list as ``log=`` to collect diagnostics
on either direction. Structural and unsupported-format failures use ``MalformedCdx`` and
``UnsupportedCdx``, both subclasses of ``CdxError``.

A reaction reads from one step: its reactants and products, the structures above and below the arrow
as agents, text there as ``meta['above arrow']`` and ``meta['below arrow']``, and the step's atom map as
map numbers -- pair *k* is map number *k* on both atoms. The steps not read and a structure no side names
are logged. On write the molecules are laid out left to right around one arrow, a several-component
participant is a ``group`` so it reads back as one molecule, and the map numbers a reactant and a product
share become the step's atom map.

``step=`` picks which one, counting the document's steps in order across schemes; a negative index
counts from the end. The default reads the first step, or a molecule when there is none, and an index
the document does not hold raises ``IndexError``:

.. testcode::

    scheme = cdxml(reaction)
    assert str(cdxml(scheme, step=0)) == str(cdxml(scheme)) == str(cdxml(scheme, step=-1))

Coordinates are points over 30 with the y axis flipped -- CDX's points down -- which is the scale of the
CDX conversions of V3000 files, so such a pair reads to the same coordinates. A wedge, an abbreviation
with its fragment (expanded, with a SUP S-group keeping the label) and an atom-level enhanced stereo
group read and write; CDX has no bond-level enhanced stereo, so a group on a double bond is logged LOST
on write. The query vocabulary is refused where V3000 refuses it:

============================================================  ============================================
CDX                                                           Read as
============================================================  ============================================
``GenericNickname`` R, R<n>, ``*``                            the marker, R index from R<n>
``GenericNickname`` A, Q, M, X (and their H forms), lists     refused: ``UnsupportedCdx``
``Order`` with two values, ``any``                            refused: ``UnsupportedCdx``
``Order`` dative, ionic                                       order 8
``Order`` hydrogen, quadruple and above, half orders but 1.5  logged LOST
``ExternalConnectionType="PolymerBead"``                      the marker aliased ``Pol``
============================================================  ============================================


Reading from Archives
~~~~~~~~~~~~~~~~~~~~~

Pass a text stream to ``SDFRead`` or ``RDFRead`` to read a compressed member or archive entry.
Wrap a binary stream with ``TextIOWrapper`` when the archive API returns bytes.

.. testcode::

    # gzip
    from gzip import open as gzip_open
    with gzip_open('data.rdf.gz', 'rt') as f, RDFRead(f) as r:
        rxn = next(r)

    # zip
    from zipfile import ZipFile
    from io import TextIOWrapper
    with ZipFile('data.zip') as z, z.open('data.rdf') as c:
        with TextIOWrapper(c) as f, RDFRead(f) as r:
            rxn = next(r)

    # tar.gz
    from tarfile import open as tar_open
    with tar_open('data.tar.gz') as t:
        c = t.extractfile('data.rdf')
        with TextIOWrapper(c) as f, RDFRead(f) as r:
            rxn = next(r)


Tripos MOL2
~~~~~~~~~~~

``mol2(text, *, log=None)`` returns a list with one molecule or ``FailedRecord`` per record.
``mol2_mol(data, *, log=None)`` reads one molecule from text or lines, uses the first when given
several, and raises ``Mol2ParseError`` for an unreadable record.

``read_mol2(source, *, log_factory=None)`` yields ``(molecule_or_failure, records)`` pairs, one per
record. It accepts a path, a text stream, or text containing a Tripos section marker. Use a
``Path`` to identify a filename explicitly. ``log_factory`` is called for each record and defaults
to ``list``. A caller-owned stream stays open.

.. testcode::

    from io import StringIO
    from chython import mol2, mol2_mol, read_mol2

    mol2_text = '''@<TRIPOS>MOLECULE
    Water
    1 0 0 0 0
    SMALL
    NO_CHARGES
    @<TRIPOS>ATOM
    1 O 0.0 0.0 0.0 O.3 1 HOH
    '''
    single = mol2_mol(mol2_text)
    assert mol2(mol2_text) == [single]
    for structure, records in read_mol2(StringIO(mol2_text)):
        assert structure == single


PDB and mmCIF
~~~~~~~~~~~~~

``pdb(text, *, log=None)`` and ``mmcif(text, *, log=None)`` return lists of ``PDBRecord`` objects.
``read_pdb(source, *, log=None)`` and ``read_mmcif(source, *, log=None)`` yield the same record type
from a ``Path``, text, or iterable of lines. Use ``Path('entry.cif')`` for a filename because a
plain string is treated as the file content. PDB yields one record per model. mmCIF yields one per
model in each data block.

A record exposes ``atoms``, ``bonds``, ``entry_id``, ``title``, ``model``, and ``log``. A
``PDBAtom`` carries coordinates, residue and atom identifiers, occupancy, and alternate location.
``PDBBond`` records stated connectivity. ``record.unbonded_count()`` counts atoms with no stated
bond. On a bond, ``a`` and ``b`` index ``record.atoms``. Use ``stated_order`` to distinguish a
file-supplied order from a placeholder single bond. Legacy PDB connectivity records do not state
orders. mmCIF can state them in ``_chem_comp_bond`` and ``_struct_conn``.

``chython.formats.pdb.build_molecule()`` takes one ``PDBRecord`` or a sequence of them, and a sequence
collapses to **one** molecule carrying a conformer per record — the shape of an NMR ensemble, where
each ``MODEL`` is the same molecule again. Atoms match by chain, residue sequence, insertion code,
residue name, atom name and alternate id, never by ``serial``, which no spec pins across models. A
model whose atom set differs from the first is logged and skipped whole; the first record's geometry is
model 0, and each ``MODEL`` serial is stored as that model's ``ext_index``. If the first record's
usable z coordinates are all zero or absent, the builder stores a 2D layout.

``build_molecule(record, *, alt_loc=None, log=None)`` uses residue templates where available and
keeps the stated connectivity for other residues. By default it selects the alternate location
with highest summed occupancy per residue and includes atoms shared by all locations. Pass
``alt_loc='A'`` to select that location. The input parse diagnostics and builder findings land on
``mol.log``. The optional list receives the builder findings. For ligand bond order perception,
see :doc:`standardize`.

.. testcode::

    from io import StringIO
    from chython import build_molecule as build_pdb_molecule, pdb, read_pdb

    pdb_text = ('HETATM    1  O   HOH A   1       0.000   0.000   1.000'
                '  1.00  0.00           O  \nEND\n')
    record, = pdb(pdb_text)
    assert record.unbonded_count() == 1
    assert len(next(read_pdb(StringIO(pdb_text)))) == 1
    assert build_pdb_molecule(record).has_3d

.. testcode::

    from io import StringIO
    from chython import mmcif, read_mmcif

    cif_text = '''data_ligand
    loop_
    _chem_comp_bond.comp_id
    _chem_comp_bond.atom_id_1
    _chem_comp_bond.atom_id_2
    _chem_comp_bond.value_order
    LIG C1 C2 DOUB
    loop_
    _atom_site.group_PDB
    _atom_site.id
    _atom_site.type_symbol
    _atom_site.label_atom_id
    _atom_site.label_comp_id
    _atom_site.label_asym_id
    _atom_site.Cartn_x
    _atom_site.Cartn_y
    _atom_site.Cartn_z
    HETATM 1 C C1 LIG A 0.000 0.000 0.000
    HETATM 2 C C2 LIG A 1.300 0.000 0.000
    '''
    cif_record, = mmcif(cif_text)
    bond, = cif_record.bonds
    assert bond.order == 2 and bond.stated_order
    assert len(next(read_mmcif(StringIO(cif_text)))) == 2


Line-oriented text files
~~~~~~~~~~~~~~~~~~~~~~~~

Iterate the file and call the text parser on each record. In this example the first column is a
SMILES and the second is a title. If the line holds CXSMILES, keep the extension block with the
SMILES text when passing it to the parser.

.. testcode::

    from chython import smiles

    with open('molecules.smi') as f:
        for line in f:
            mol = smiles(line.split()[0])
            print(mol)

.. testoutput::

    c1ccccc1
    O=C(Oc1c(C(O)=O)cccc1)C


File Writers
------------

SDF / RDF
~~~~~~~~~

``SDFWrite(file, *, append=False)`` and ``RDFWrite(...)`` write V2000 records. ``ESDFWrite(...)``
and ``ERDFWrite(...)`` write V3000 records. An SDF writer accepts a molecule. An RDF writer
accepts a molecule or reaction and writes the corresponding record tag.

``write(structure, *, meta=None, title=None)`` returns a list of export diagnostics. It uses the
container's fields and title by default. Pass ``meta={}`` to omit data fields, a mapping or pairs
to replace them, or ``title=`` to replace the title. SDF writers also accept ``sgroups=`` with an
``SGroupStore``. An empty store omits the stored S-groups.

For paths, ``append=True`` adds records to the existing file. With a stream, position it where
you want to write. For RDF, ``append=True`` on a stream assumes the RDF header is already present.

.. testcode::

    from chython import SDFWrite, RDFWrite, ESDFWrite, ERDFWrite

    # Write molecules to SDF (V2000)
    with SDFWrite('output.sdf') as writer:
        export_log = writer.write(mol, title='Aspirin', meta={'source': 'example'})

    # V3000 extended format
    with ESDFWrite('output_v3000.sdf') as writer:
        writer.write(mol)

    # Write reactions to RDF (V2000)
    with RDFWrite('output.rdf') as writer:
        writer.write(rxn)

    # V3000 reactions
    with ERDFWrite('output_v3000.rdf') as writer:
        writer.write(rxn)

    # Append mode
    with SDFWrite('output.sdf', append=True) as writer:
        writer.write(mol)

    # Ongoing writing without context manager
    f = RDFWrite('output.rdf')
    for r in [rxn]:
        f.write(r)
    f.close()


MRV and CML
~~~~~~~~~~~

``write_mrv(molecules, *, log=None, title=None, indent='  ')`` and ``write_cml(...)`` return XML
for a molecule or a collection of molecules. ``title=`` sets the document title, and ``indent=''``
writes compact XML. Pass a list as ``log=`` to collect export diagnostics. Write the returned
text to a path or stream yourself. ``mrv()`` and ``cml()`` expose the same options on export.

.. testcode::

    from chython import write_mrv

    mrv_string = write_mrv(mol, title='Example', indent='')
    with open('output.mrv', 'w') as fh:
        fh.write(mrv_string)


.. testcode::

    from chython import cml, read_xml

    cml_string = cml(mol)          # a container out to CML XML
    mols = cml(cml_string)         # XML text back to a list of MoleculeContainer

    # Dialect-sniffing entry point (CML or MRV, chosen from the document's root element)
    mols = read_xml(cml_string)

Use ``cdx()`` or ``cdxml()`` with a molecule or reaction to get ChemDraw bytes or text, respectively.


SMILES Strings
~~~~~~~~~~~~~~

``write_smiles(molecule, spec='', return_order=False, log=None)`` and
``write_reaction_smiles(rxn, spec='', log=None)`` write text and optionally collect export
diagnostics. Use ``return_order=True`` on the molecule writer to get ``(text, atom_ids)``. The
IDs are in the traversal order used for that exact string.

.. testcode::

    from chython import smiles

    mol = smiles('CCO')
    print(str(mol))            # canonical SMILES; same as format(mol)

.. testoutput::

    C(C)O

``format(mol, spec)`` and the writer functions use the same options. Combine them in one string,
for example ``'mh'`` or ``'h!b'``. ``!`` negates the option that follows it.

=========  ===============================================================
specifier  effect
=========  ===============================================================
``m``      include atom map numbers
``p``      preserve stored stereo for Chython read-back (see :doc:`pach`)
``h``      write implicit hydrogen counts explicitly
``a``      asymmetric ring closures
``A``      aromaticity on the bonds (``:``) instead of lowercase atoms
``i``      traverse atoms in stored order
``r``      a fresh random atom order instead of the canonical one
``!c``     preserve molecule order within each reaction side (reaction writer only)
``!s``     without stereo
``!e``     without enhanced stereo: the ``a:``/``&n:``/``on:`` collections, nothing else
``!x``     without CXSMILES extensions, atropisomer axes included (:doc:`stereo`)
``!z``     without charges
``!b``     without bond tokens
=========  ===============================================================

``p`` works on complete molecules and reactions. It requires CXSMILES, stereo, bond orders and
charges. Combine it with ``m`` to keep atom maps and with ``!c`` on reactions to keep participant
order. ``!e`` omits enhanced stereo groups even when ``p`` is used.

``normalize_smiles_spec(spec='')`` resolves equivalent molecule specs to the same string, omitting
default options. Invalid keys and conflicting options raise ``ValueError``. Use it to normalize
the spec part of a cache key for deterministic writes. Randomized and fragment writes also
depend on the traversal or attachment inputs.

Only the specifiers a given molecule can actually exercise change its string, so ethanol above is
unchanged by all of them but ``h``:

.. testcode::

    print(format(mol, 'h'))
    print(format(smiles('[CH3:1][OH:2]'), 'm'))
    print(format(smiles('c1ccccc1'), 'A'))

.. testoutput::

    [CH2]([CH3])[OH]
    [CH3:1][OH:2]
    [CH]:1:[CH]:[CH]:[CH]:[CH]:[CH]:1

``A`` brackets every aromatic atom and states its hydrogen count, as above. That is not verbosity:
``C:C`` is outside OpenSMILES — an aromatic bond between aliphatic atoms — so no rule says what
hydrogen count it implies and readers differ. Stating the count makes every reader agree.

Chython stores dative and ionic contacts as bond order 8. Its SMILES writer uses ``~`` for these
contacts, and its molfile writers use CTfile type 8. Readers that interpret these spellings as query
bonds can reject the structure or change its hydrogen count. The MRV interchange tests with
Marvin recover ammonia borane's dative bond and molecular formula.

``r`` writes the same molecule a different way each call, which is what a training-set augmenter wants:

.. testcode::

    from random import seed

    seed(0)
    ethanol = smiles('CCO')
    print(len({format(ethanol, 'r') for _ in range(20)}) > 1)
    print(all(smiles(format(ethanol, 'r')) == ethanol for _ in range(20)))

.. testoutput::

    True
    True

Two consequences. The draws come from the ``random`` module, so ``random.seed()`` makes a run
repeatable even though its strings are not predictable. And an ``r`` string is **not** canonical, so it
must never reach a hash or an equality test — ``==`` compares ``canonical_bytes`` and never a string.
``r`` and the stored-order key ``i`` both name where the atom order comes from and raise together.

``!s`` and ``!e`` are two widths of one cut, and they exist for comparing records of one compound that
different sources spelled with different amounts of stereo. Take three of them — ``racemic`` carries
enhanced-stereo collections, ``single`` carries the same parities and no collection, ``flat`` carries no
configuration at all:

.. testcode::

    racemic = smiles('C[C@H](O)C[C@@H](N)C |&1:1,o1:4|')
    single = smiles('C[C@H](O)C[C@@H](N)C')
    flat = smiles('CC(O)CC(N)C')

    print(racemic)
    print(format(racemic, '!e'))
    print(format(racemic, '!e') == str(single))
    print(format(racemic, '!s') == format(single, '!s') == str(flat))

.. testoutput::

    [C@@H](O)(C[C@H](C)N)C |&1:0,o1:3|
    [C@@H](O)(C[C@H](C)N)C
    True
    True

Both equalities are character for character. A collection is not an input to the canonical order — the
order is seeded with the parities — so dropping one moves no atom, and the wider cut lands on the same
string from either record. That makes ``format(mol, '!e')`` a key that links a record stating a racemate
to a record drawing one enantiomer, and ``format(mol, '!s')`` a key that links either to a record with
no stereo drawn at all.

What ``!e`` asserts, it asserts on purpose: an ``&1`` centre comes out as a bare ``@``, so the string
claims one enantiomer where the record stated a racemate. That is the request — the string the stripped
record writes — and it is why the key is not the default.

``!e`` is also narrower than ``!x``, which drops the whole extension block:

.. testcode::

    labelled = smiles('C[C@H](O)C[C@@H](N)[CH2] |&1:1,o1:4,^1:6,$;;;;;;lbl$|')
    print(format(labelled, '!e'))
    print(format(labelled, '!x'))

.. testoutput::

    N[C@@H]([CH2])C[C@H](C)O |$;;lbl;;;;$,^1:2|
    N[C@@H]([CH2])C[C@H](C)O

The radical and the atom label are in the tail too, and ``!x`` takes them with it — as it takes ``f:``
from a reaction, where a two-component reactant then reads back as two reactants.

Any spelling that reaches ``__format__`` works — f-strings, ``%``, ``str.format``:

.. testcode::

    print(f'{mol:h}')
    print('smiles: %s' % mol)

.. testoutput::

    [CH2]([CH3])[OH]
    smiles: C(C)O


Data Labels (S-groups)
----------------------

A CTfile ``DAT`` S-group is text attached to atoms or bonds -- a stereo descriptor beside a centre, a
note beside a fragment. ``mol.add_data_sgroup(name, data, *, atoms=(), bonds=(), disp=None,
log=None)`` appends a label and returns an ``SGroup`` snapshot. ``data`` takes text, bytes, or a
sequence of values. Use stable atom IDs in ``atoms`` and endpoint pairs in ``bonds``. With
``disp=None``, coordinates of the labelled atoms supply the anchor. Pass ``(x, y)`` to set it
explicitly or ``disp=False`` to omit it. Both CTAB versions support the label.

.. testcode::

    from chython import mol as mol_facade

    block = """
      chython

      6  5  0  0  0  0            999 V2000
        0.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        1.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        1.0000   -1.0000    0.0000 O   0  0  0  0  0  0  0  0  0  0  0  0
        2.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        3.0000    1.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
        4.0000    0.0000    0.0000 C   0  0  0  0  0  0  0  0  0  0  0  0
      2  1  1  0  0  0  0
      2  3  1  1  0  0  0
      2  4  1  0  0  0  0
      4  5  2  0  0  0  0
      5  6  1  0  0  0  0
    M  END
    """
    pentenol = mol_facade(block)        # (2S,3Z)-pent-3-en-2-ol; 2D coordinates give an anchor
    n = pentenol.atom_numbers[1]
    c, d = pentenol.atom_numbers[3], pentenol.atom_numbers[4]

    record = pentenol.add_data_sgroup('StereoLabel', '(S)', atoms=[n])
    print(record.field_data, record.disp[:2])

    # both versions carry it; `data_sgroups` reads them back by FIELDNAME
    back, = mol_facade(mol_facade(pentenol, version=3000)).data_sgroups('StereoLabel')
    print(back.field_data)

.. testoutput::

    (S) (1.0, 0.0)
    (S)

A ``STEREOLABEL`` record is written only where one of its atoms or bonds is a configured stereogenic
unit; any other is dropped on write and logged as ``sgroup:stereo-label-dead``.  The stored record stays.

The anchor is the ``FIELDDISP`` display position.  By default it is the mean of the referenced atoms'
coordinates, which puts a bond label between its endpoints when the bond's atoms are listed too:

.. testcode::

    label = pentenol.add_data_sgroup('StereoLabel', '(Z)', atoms=[c, d], bonds=[(c, d)])
    print(label.disp[:2])

.. testoutput::

    (2.5, 1.0)

``disp=(x, y)`` states the position instead, and ``disp=False`` writes no anchor at all.  A molecule
with no coordinates has none to give, so the record is written without one and the reason is logged
rather than raised.  ``mol.data_sgroups()`` with no name answers every ``DAT`` record, and each call
appends -- unlike ``set_sgroups``, which replaces the whole set:

.. testcode::

    pentenol.add_data_sgroup('NOTE', ['first', 'second'], atoms=[n])    # a multi-value datum
    print(sorted(r.name for r in pentenol.data_sgroups()))

.. testoutput::

    ['NOTE', 'StereoLabel', 'StereoLabel']

``add_data_sgroup(molecule, ...)`` and ``data_sgroups(molecule)`` are the same two as functions, for a
caller holding the molecule at arm's length. ``mol.sgroups`` beside them is the arena's own dicts for
every S-group kind there is; these two are the parsed ``DAT`` records.


``STEREOLABEL``: a configuration in the field reserved for data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The field name above is not arbitrary. V2000 has no syntax for an enhanced-stereo collection -- its chiral
flag is one bit for the whole record -- and a large body of records states the partition as a ``DAT`` group
named ``STEREOLABEL`` instead, holding a configuration word: ``R``, ``S``, ``RS``, ``*R``, ``(S)``. That is
outside the spec and it is what the records carry, so the reader reads it.

``mol.stereo_labels()`` answers ``[(atoms, bonds, label, relative), ...]`` for every such record, with the
payload **normalised** -- parentheses stripped, letters upper-cased, a ``*`` on either side lifted out into
``relative``, so ``*R`` and CAS's ``R*`` are one word. ``atoms`` is a tuple because one label covers one
centre or a pair. The name matches without regard to case, both spellings occurring:

.. testcode::

    from chython import smiles

    alanine = smiles('C[C@H](N)C(=O)O')
    alanine.clean2d()
    centre = [a.n for a in alanine.atoms() if a.parity][0]
    alanine.add_data_sgroup('StereoLabel', '*RS', atoms=[centre])

    back = mol_facade(mol_facade(alanine, version=2000))
    print(back.stereo_labels())
    print(back.stereo_groups())                  # kind 3 is AND -- the label was promoted
    print([x.rule for x in back.log])

.. testoutput::

    [((2,), (), 'RS', True)]
    {(3, 1): [2]}
    ['sgroup:stereo-label-promoted']

Reading the label is not the same as believing it. The reader **promotes** one to a collection under two
rules: a collection the record itself states wins, the spec-defined statement being the one to believe; and
a promotion never invents a parity, so a label on an atom no configuration reaches is logged
``sgroup:stereo-label-not-promoted`` and left as the data record it is. ``E`` and ``Z`` name an axis and no
record states one beside a collection to settle the reading against, so they are read and not promoted.
Promotion consumes nothing -- the ``DAT`` record is still there afterwards, which is what lets V2000 carry
the collection back out at all. ``promote_stereo_labels(molecule)`` is the pass by itself, for a caller who
read the record with ``ignore_stereo`` or built the labels by hand, and ``clean_stereo_groups()``
(:doc:`molecule`) is how a caller who would rather not have the partition drops it.


Atom Labels and Markers
-----------------------

A file may name an atom with something that is not an element: a drawn abbreviation (``OMe``), a
polymer bead (``Pol``), a resin support, a registry identifier. Every one of them reads as **the
marker** — element 0, matching nothing — carrying that text as its **alias**, so the record is read
and its own words are kept. What a label abbreviates is not in the structure until an explicit pass
puts it there.

.. testcode::

    from chython import smiles

    labelled = smiles('[Pol]CC')
    marker = next(a for a in labelled.atoms() if a.is_r)
    print(marker.element, labelled.aliases[marker.n])

.. testoutput::

    0 b'Pol'

``*`` is that same marker and ``[R7]`` is one carrying an index. The CXSMILES ``$...$`` field is read
and written in the same index space as ``^1:``, which is how a label survives a round trip through the
string; ``_R<n>`` there is ChemAxon's spelling of the index and ``_AP<n>`` an attachment point, whose
ordinal nothing in the arena holds.

.. testcode::

    labelled = smiles('CC* |$;;_R1$|')        # the marker is in the body, its index in the tail
    print(next(a for a in labelled.atoms() if a.is_r).r_index)

    labelled = smiles('CCC |$;;OMe$|')        # the body writes a carbon, so a carbon is what is stored
    tagged = next(a for a in labelled.atoms() if a.n in labelled.aliases)
    print(tagged.element, tagged.is_r, labelled.aliases[tagged.n])
    print(smiles(labelled))

.. testoutput::

    1
    6 False b'OMe'
    C(C)C |$;OMe;$|

**The body decides the element and the tail only adds a word to it.** ``[OMe]`` names no element, so
that atom is the marker; ``CCC |$;;OMe$|`` names a carbon, so the atom is a carbon carrying the label,
and ``CCO |$;;OMe$|`` an oxygen carrying it. A ``_R<n>`` on an atom the body spells as an element is
dropped with a log line for the same reason — an R index belongs to a marker. What the label
abbreviates is put in by ``chython.chemistry.expand_abbreviations``, which reads the alias in every one
of those cases and gives ``C(C)OC``.

A character the field cannot hold — ``;`` ends an entry, ``$`` the field, ``|`` the block, ``&`` a
reference — travels as a numeric character reference, in both directions:

.. testcode::

    print(smiles(smiles('CC |$a&#59;b;$|')))

.. testoutput::

    CC |$;a&#59;b$|


Serialization
-------------

Pickle
~~~~~~

Use pickle for temporary Python storage of molecules and reactions from trusted sources.
Use :doc:`pach` for a versioned record format.

.. testcode::

    from pickle import loads, dumps

    data = dumps(mol)
    mol = loads(data)

    # Works for reactions too
    data = dumps(rxn)
    rxn = loads(data)


Chython Binary Pack
~~~~~~~~~~~~~~~~~~~

Compact binary format, and the one to store when something other than this release will read the
bytes back.  :doc:`pach` is its wire specification, every version byte of it; this is the API.

``pach()`` is the short door and goes both ways; ``unpach()`` is its import half under its own name,
with ``unpack`` as chython 2's spelling of the same function.  Nothing has to be declared about a
buffer: byte 0 says which era wrote it -- molecule pach, reaction pach, or the arena -- and whether
anybody compressed it.

``pach(data, *, log=None, compressed=None, drop=None, version=None, strict=False)`` compresses by
default on write. Set ``compressed=False`` to write raw records. On read, ``compressed=None``
detects the encoding. ``True`` or ``False`` asserts the expected encoding. The writer's
``version``, ``drop`` and ``strict`` options are detailed in :doc:`pach`.

.. testcode::

    from chython import pach, unpach

    data = pach(mol)                      # zlib compressed, current layout
    restored = unpach(data)               # molecule or reaction, raw or compressed
    restored = unpach(pach(rxn))          # the reaction shape through the same door

    raw = pach(mol, compressed=False)     # the record itself
    old = pach(mol, version=2, drop='*')  # the legacy layout, losing what it cannot carry

``unpach`` chooses between two error policies, and ``log=`` is the choice. Without it, it is an answer
boundary and raises ``ValueError`` for a damaged record — including damage it recovered from, since a
caller who cannot have a structure is owed the whole story. With a list, it is the loop-safe door:

.. testcode::

    log = []
    store = [pach(mol), b'not a record at all', pach(rxn)]
    good = [x for x in (unpach(record, log=log) for record in store) if x is not None]
    print(len(good), 'of', len(store), 'read;', len(log), 'complaint(s)')

.. testoutput::

    2 of 3 read; 1 complaint(s)

``pach_load`` and ``reaction_pach_load`` are the same reporting behaviour under direction-stating
names, returning ``(structure, problems)`` per shape; ``pack``/``unpack`` on the containers are the
methods, and ``pach``/``unpach`` on them chython 2's names for those.

.. testcode::

    from chython import MoleculeContainer, ReactionContainer, pach_load, pach_record_length

    data = mol.pack()
    restored, problems = pach_load(data)
    restored = MoleculeContainer.unpack(data)
    rxn_restored = ReactionContainer.unpack(rxn.pack())

    # Byte length of the first record in a buffer, for walking a stream of them
    n = pach_record_length(data)

chython 2's ``check=``, ``order=`` and ``skip_labels_calculation=`` are a ``TypeError`` rather than
accepted and ignored. ``drop=`` is what waives a refusal here, and it names the field it waives, so a
silently swallowed ``check=False`` would promise a waiver and then let the encoder raise anyway.


Metadata
--------

``MoleculeContainer`` and ``ReactionContainer`` both carry ``meta``, a plain ``dict`` of the
record's data fields, and ``title``, a ``str``.  A reader fills them, so a writer needs no keyword
to put them back:

.. testcode::

    rxn = next(RDFRead('reactions.rdf'))
    rxn.meta           # dict of DTYPE/DATUM fields
    rxn.title          # reaction title from RDF (str)

    mol = rxn.reactants[0]
    mol.meta           # dict of the SDF data fields the record carried
    mol.title          # molecule title from MOL block (str)

    # Set the title on a molecule or reaction
    mol.set_title('Ethanol')

    # Metadata is a dict on the container; write to it directly
    rxn.meta['boiling_point'] = '78.37'
    mol.meta['boiling_point'] = '78.37'

    # The writer reads it off the molecule; `meta=` overrides, and `meta={}` writes none
    with SDFWrite('output.sdf') as writer:
        writer.write(mol)

The XML formats carry the same dict as a ``<propertyList>`` of ``<property>``/``<scalar>`` inside
``<molecule>`` -- where ``molconvert`` puts an SD field converting an SDF -- so a field survives a
round trip through either dialect, newlines and markup characters included:

.. testcode::

    from chython import cml, mrv

    mol.meta['note'] = 'R at C2'
    back, = mrv(mrv(mol))      # a read answers a list, however many molecules the document holds
    assert back.meta['note'] == 'R at C2'
    back, = cml(cml(mol))
    assert back.meta['note'] == 'R at C2'
