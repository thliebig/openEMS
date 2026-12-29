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
The examples in the docstrings run as they are written.
"""

import doctest
import importlib
import inspect
import io
import os
import shutil
import tempfile
import unittest

MODULES = ['openEMS', 'openEMS.openEMS', 'openEMS.ports', 'openEMS.nf2ff', 'openEMS.automesh',
           'openEMS.utilities', 'openEMS.sar_calculation', 'openEMS.sar_utils', 'openEMS.compare']


def docstrings():
    for name in MODULES:
        mod = importlib.import_module(name)
        yield name, mod.__doc__
        for key, obj in vars(mod).items():
            if getattr(obj, '__module__', None) != name:
                continue
            if inspect.isclass(obj):
                yield name + '.' + key, obj.__doc__
                for attr, member in vars(obj).items():
                    if callable(member) or isinstance(member, (property, staticmethod)):
                        yield name + '.' + key + '.' + attr, getattr(member, '__doc__', None)
            elif inspect.isroutine(obj):
                yield name + '.' + key, obj.__doc__


class Test_Examples(unittest.TestCase):
    def setUp(self):
        # the examples write files, and Run() changes the working directory
        self.cwd = os.getcwd()
        self.tmp = tempfile.mkdtemp()
        os.chdir(self.tmp)

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.tmp)

    def test_docstring_examples(self):
        parser = doctest.DocTestParser()
        runner = doctest.DocTestRunner(optionflags=doctest.NORMALIZE_WHITESPACE)
        report = io.StringIO()
        seen = set()
        for name, doc in docstrings():
            if doc and '>>>' in doc and doc not in seen:
                seen.add(doc)
                runner.run(parser.get_doctest(doc, {}, name, None, 0), out=report.write)
        self.assertGreater(len(seen), 10)
        self.assertEqual(runner.failures, 0, report.getvalue())


if __name__ == '__main__':
    unittest.main()
