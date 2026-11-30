# -*- coding: utf-8 -*-
#
# Copyright (C) 2026 Thorsten Liebig (Thorsten.Liebig@gmx.de)
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published
# by the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#
"""
The child process of ``openems-run`` and ``Run(control=...)``: reads the
setup from an XML file and runs it with ``--stdio-control``, see
:mod:`openEMS.run`. Not meant to be started by hand::

    python -m openEMS._run_child --sim-path DIR [--setup-only] file.xml -- [openEMS options]
"""

import argparse
import json
import os
import sys
import traceback


def Record(rec, **fields):
    """ Write a status record of our own, as openEMS does. """
    fields['rec'] = rec
    sys.stdout.flush()
    sys.stdout.write('@openEMS ' + json.dumps(fields) + '\n')
    sys.stdout.flush()


def Main(argv=None):
    p = argparse.ArgumentParser(prog='python -m openEMS._run_child')
    p.add_argument('--sim-path', required=True)
    p.add_argument('--setup-only', action='store_true')
    p.add_argument('xml')
    p.add_argument('options', nargs=argparse.REMAINDER)
    a = p.parse_args(argv)
    options = a.options[1:] if a.options[:1] == ['--'] else a.options
    try:
        from openEMS import run
        from openEMS.openEMS import openEMS
        kw = run.ArgsToOptions(options)
        kw['stdio-control'] = True
        FDTD = openEMS()
        # the options before reading: the hello record and the read phase come from openEMS
        FDTD._SetLibraryArguments(dict(kw))
        if not FDTD.ReadFromXML(os.path.abspath(a.xml)):
            Record('error', kind='setup', code=1,
                   message='reading {} failed, see the output above'.format(a.xml))
            return 1
    except Exception as err:
        msg = '{}: {}'.format(type(err).__name__, err)
        if 'option' in str(err):
            msg += ' (openEMS --help lists the options)'
        if isinstance(err, (RuntimeError, ValueError, OSError)):
            sys.stderr.write(msg + '\n')   # a plain error, no traceback needed
        else:
            traceback.print_exc()
        Record('error', kind='exception', message=msg)
        return 1
    sim_path = os.path.abspath(a.sim_path)
    if not os.path.isdir(sim_path):
        os.makedirs(sim_path)
    os.chdir(sim_path)
    try:
        # the setup files next to the XML stay as the parent wrote them
        EC = FDTD._RunHere(sim_path, a.setup_only, kw, write_setup=False)
    except Exception:
        # openEMS wrote the error record of its exception
        traceback.print_exc()
        return 1
    if EC:
        return EC
    if a.setup_only:
        Record('end', reason='setup_only')
    return 0


if __name__ == '__main__':
    sys.exit(Main())
