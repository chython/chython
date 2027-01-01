# -*- coding: utf-8 -*-
#
#  Copyright 2027 Ramil Nugmanov <nougmanoff@protonmail.com>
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
"""Chemical structure JSON for ChemAxon Marvin and Ketcher."""

from ._common import MalformedStructureJson, StructureJsonError, UnsupportedStructureJson
from ._cxon import read_cxon, write_cxon
from ._ket import KetDocument, KetReactionQuery, read_ket, write_ket
from ...core import MoleculeContainer, ReactionContainer


__all__ = ['cxon', 'ket', 'read_cxon', 'read_ket', 'write_cxon', 'write_ket',
           'KetDocument', 'KetReactionQuery',
           'StructureJsonError', 'MalformedStructureJson', 'UnsupportedStructureJson']


def cxon(data, *, log=None, ignore_stereo=False, indent=None):
    """Read CXON JSON or encode a molecule, reaction, or sequence of structures."""
    if isinstance(data, (MoleculeContainer, ReactionContainer, list, tuple)):
        return write_cxon(data, log=log, indent=indent)
    return read_cxon(data, log=log, ignore_stereo=ignore_stereo)


def ket(data, *, log=None, ignore_stereo=False, as_document=False, indent=None):
    """Read or encode a molecule, single-arrow reaction, or KET document."""
    if isinstance(data, (MoleculeContainer, ReactionContainer, KetDocument)):
        return write_ket(data, log=log, indent=indent)
    return read_ket(data, log=log, ignore_stereo=ignore_stereo, as_document=as_document)
