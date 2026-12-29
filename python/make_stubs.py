#!/usr/bin/env python3
"""
Write the type stubs of the compiled modules, python/openEMS/*.pyi, from the
built openEMS package. The other modules are typed in their source. The type
names the signatures use are in the hand-written openEMS/_types.pyi.

Build and install openEMS (with Cython 3), then run this and commit the
result:

    python3 python/make_stubs.py           # write the stubs
    python3 python/make_stubs.py --check   # fail if they are out of date

The generator is CSXCAD's, taken from a source tree next to openEMS or the
one CSXCAD_PYSRC_PATH points to. Needs Python 3.10 or newer.
"""

import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CSXCAD_SOURCE = os.environ.get('CSXCAD_PYSRC_PATH') or os.path.join(HERE, os.pardir, os.pardir, 'CSXCAD', 'python')

MODULES = ['openEMS.openEMS', 'openEMS.sar_calculation']     # the compiled ones

generator = os.path.join(CSXCAD_SOURCE, 'make_stubs.py')
if not os.path.exists(generator):
    sys.exit('make_stubs.py: no {}, set CSXCAD_PYSRC_PATH to CSXCAD/python'.format(os.path.abspath(generator)))
spec = importlib.util.spec_from_file_location('csxcad_make_stubs', generator)
make_stubs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(make_stubs)

make_stubs.main(package='openEMS', source=HERE, modules=MODULES,
                known_modules=make_stubs.MODULES + ['openEMS.ports', 'openEMS.nf2ff'])
