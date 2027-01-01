# -*- coding: utf-8 -*-
#
#  Copyright 2026, 2027 Ramil Nugmanov <nougmanoff@protonmail.com>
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
"""Descriptor tables load on first use.

Check import in a fresh process because other tests may already have used the descriptors.
"""
from pathlib import Path
from subprocess import run
from sys import executable


#: The repo root, so the subprocess imports this checkout and not an installed copy.
ROOT = Path(__file__).resolve().parents[3]

_SCRIPT = """
import sys
sys.path.insert(0, sys.argv[1])
import chython.chemistry
from chython.chemistry import _tables as t

for loader in (t.crippen_rules, t.crippen_rules_by_role, t.hbond_rules, t.hbond_rules_by_role,
               t.maccs_rules, t.maccs_rules_by_key, t.pharmacophore_rules, t.pharmacophore_rules_by_role,
               t.qed_alerts, t.rotatable_rules, t.rotatable_rules_by_role, t.tpsa_rules):
    print(f'{loader.__name__}\\t{bool(loader.cache_info().currsize)}')
print(f'NUMPY\\t{"numpy" in sys.modules}')
"""


def _probe():
    result = run([executable, '-c', _SCRIPT, str(ROOT)], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return dict(line.split('\t') for line in result.stdout.splitlines())


def test_no_descriptor_table_loads_on_import():
    state = _probe()
    loaded = [name for name, value in state.items() if name != 'NUMPY' and value == 'True']
    assert not loaded, loaded


def test_importing_chemistry_does_not_import_numpy():
    """numpy is the `ml` extra and `chython.chemistry` is in the base install.

    `_maccs.py` imports numpy inside `maccs_keys`, not at module level, precisely so that this holds --
    and a module-level import there is invisible until something measures it, since a dev environment
    has numpy either way.
    """
    state = _probe()
    assert state['NUMPY'] == 'False', 'importing chython.chemistry pulled numpy in'


def test_the_tables_load_on_first_use_and_stay_loaded():
    from chython.chemistry._tables import maccs_rules, qed_alerts

    assert len(maccs_rules()) == 166
    assert maccs_rules() is maccs_rules()
    assert qed_alerts() is qed_alerts()
