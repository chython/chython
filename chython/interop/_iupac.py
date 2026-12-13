# -*- coding: utf-8 -*-
#
#  Copyright 2026 Ramil Nugmanov <nougmanoff@protonmail.com>
#  This file is part of chython.
#
#  chython is free software; you can redistribute it and/or modify
#  it under the terms of the GNU Lesser General Public License as published by
#  the Free Software Foundation; either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#  GNU Lesser General Public License for more details.
#
#  You should have received a copy of the GNU Lesser General Public License
#  along with this program; if not, see <https://www.gnu.org/licenses/>.
#
"""
IUPAC names, both directions.  OPSIN (Java, via `_java.py:get_opsin`) parses a name; one of three
writers, chosen by `config.iupac_engine` or `engine=`, writes one:

| engine          | needs                                                                     | Python  |
| --------------- | ------------------------------------------------------------------------- | ------- |
| `'openclatura'` | rdkit                                                                     | >= 3.11 |
| `'nispo'`       | rdkit                                                                     | >= 3.10 |
| `'orthonym'`    | rdkit, jpype1, a JVM; fetches the OPSIN 2.9.0 and centres 1.2.1 jars once | >= 3.10 |

`from_iupac` parses OPSIN's SMILES with core's `read_smiles`; `to_iupac` exports through
`interop.rdkit` and forwards `log` to it.

Orthonym runs its JVM in process only when it started that JVM itself.  In a process where chython's
`_java.py` started it first (`from_iupac`, CDK), Orthonym runs one `java` subprocess per name; where
Orthonym started it first, chython's `class_paths` is never applied, so CDK is not on it.
"""
from ..core import LogRecord
from ..exceptions import ToolkitError, UnconvertibleType
from ._records import deliver


_INSTALL = {
    'openclatura': '`pip install openclatura` (requires Python >= 3.11)',
    'nispo': '`pip install nispo`',
    'orthonym': '`pip install orthonym` (needs Java; fetches the OPSIN and centres jars on first use)',
}


def _namer(engine):
    """The engine's `rdkit.Chem.Mol -> str` callable; its absence raises `ImportError`."""
    try:
        if engine == 'openclatura':
            from openclatura import name_rdkit_mol
            return name_rdkit_mol
        if engine == 'nispo':
            from nispo import mol_to_iupac
            return mol_to_iupac
        from orthonym import name_compound
        return name_compound
    except ImportError:
        raise ImportError(f'{engine} is not installed. {_INSTALL[engine]}')


def to_iupac(mol, /, *, engine=None, log=None):
    """
    Name a chython container, returning `None` when the engine cannot name it.

    Runs through `interop.rdkit`, since every engine names an RDKit molecule, so a loss in that export
    is a loss here and `log` is forwarded to it.  The engines are optional; an absent one raises
    `ImportError`, not `DirectionNotImplemented` -- the direction exists.

    :param engine: `'openclatura'`, `'nispo'` or `'orthonym'`; `None` reads `config.iupac_engine`.
    :param log: optional list receiving one record per reportable loss.
    """
    from . import config

    if engine is None:
        engine = config.iupac_engine
    elif engine not in config._IUPAC_ENGINES:
        raise ValueError(f'engine must be one of {config._IUPAC_ENGINES}, got {engine!r}')
    # the engine is checked before the rdkit conversion: it is what makes this direction possible, so
    # its absence is the actionable answer even when the rdkit half is also missing.
    namer = _namer(engine)
    # `keep_mapping=False`: a name has no atom-atom mapping, so a mapped molecule is named as the
    # molecule it is rather than handed over with labels the engine has no use for.
    from . import rdkit as _rdkit
    rd = _rdkit(mol, log=log, keep_mapping=False)
    try:
        return namer(rd) or None
    except ValueError as e:
        # Orthonym raises on a SMILES of the molecule it cannot read back; that is a molecule it
        # cannot name, not a caller error.
        if engine != 'orthonym':
            raise
        if log is not None:
            log.append(LogRecord('iupac:engine-refused', (), f'orthonym refused the molecule: {e}'))
        return None


def from_iupac(name, /, *, log=None):
    """
    Parse an IUPAC name into a chython 3 molecule, using OPSIN.

    Returns a `chython.core.MoleculeContainer`: it calls core's `read_smiles` directly, so the result
    is a V3 molecule regardless of which SMILES facade `import chython` exposes.  Failures raise
    `ToolkitError` with OPSIN's own message preserved, as does an unreadable SMILES from OPSIN.
    A non-string argument raises `UnconvertibleType`.

    EVERY RECORD LANDS ON THE RETURNED MOLECULE'S `.log`, in stage `'interop'`, with nothing passed in.
    THE SMILES OPSIN PRODUCED IS ONE OF THEM: the molecule is OPSIN's reading of the name, the string
    chython actually parsed is not recoverable from the result, and every other record of this import
    is about that string rather than about the name.  `log`, when given, receives a copy of the same
    records.

    :param log: optional list receiving a copy of the records put on the molecule.
    """
    if not isinstance(name, str):
        raise UnconvertibleType(
            'iupac reads string IUPAC names only; '
            f'got {type(name).__name__!r} -- to export a molecule to a name, pass a container'
        )
    from ._java import get_opsin
    from ..core._core import IncorrectSmiles, read_smiles

    result = get_opsin().parseChemicalName(name)
    if str(result.getStatus()) == 'FAILURE':
        raise ToolkitError(f'OPSIN failed to parse {name!r}: {result.getMessage()}')
    smiles_str = str(result.getSmiles())
    records = [LogRecord('iupac:parsed-by-opsin', (),
                         f'name {name!r} was read as OPSIN\'s SMILES {smiles_str!r}')]
    try:
        # the reader's own lines are about OPSIN's SMILES, so they belong to this conversion.
        mol = read_smiles(smiles_str, records)
    except IncorrectSmiles as e:
        raise ToolkitError(
            f'OPSIN returned unreadable SMILES {smiles_str!r} for name {name!r}: {e}'
        ) from e
    deliver(mol, records, log)
    return mol
