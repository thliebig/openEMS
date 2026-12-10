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
openems-view on a simulation folder as Run() leaves it: the setup Run()
writes, the figures Results stores there, and the field dumps. Synthetic
probe and dump files, no time stepping.
"""

import contextlib
import io
import json
import os
import shutil
import tempfile
import unittest

import numpy as np
import matplotlib
matplotlib.use('Agg')

from openEMS.openEMS import openEMS
from openEMS.results import Results

from test_setup_file import _make_fdtd, PORTS
from test_results import _probe_files
from test_viewer import WriteDump, LINES, _Field, _Pattern

try:
    import vtk  # noqa: F401
    HAS_VTK = True
except ImportError:
    HAS_VTK = False


def _WriteNF2FF(fn):
    """ An NF2FF result file of a short dipole, as CalcNF2FF writes it. """
    import h5py
    p = _Pattern()
    with h5py.File(fn, 'w') as h:
        h['Mesh/theta'] = p.theta
        h['Mesh/phi'] = p.phi
        h['Mesh/r'] = np.array([p.r])
        grp = h.create_group('nf2ff')
        for key, val in (('Frequency', p.freq), ('Dmax', p.Dmax), ('Prad', p.Prad)):
            grp.attrs[key] = val
        h['nf2ff/E_theta/FD/f0'] = p.E_theta[0].astype(complex)
        h['nf2ff/E_phi/FD/f0'] = p.E_phi[0].astype(complex)
        h['nf2ff/P_rad/FD/f0'] = p.P_rad[0]


class Test_ViewCLI(unittest.TestCase):
    def setUp(self):
        self.cwd = os.getcwd()   # Run() changes into the simulation path
        self.dir = tempfile.mkdtemp()
        self.fdtd, csx = _make_fdtd()
        self.port = PORTS['MSL'](self.fdtd, csx)   # port 7
        csx.AddDump('Et', file_type=1).AddBox([0, 0, 50], [100, 100, 50])
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(self.fdtd.Run(self.dir, setup_only=True), 0)
        _probe_files(self.dir, self.port)
        WriteDump(os.path.join(self.dir, 'Et.h5'), LINES, [_Field()], freqs=[1e9])

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.dir)

    def _results(self):
        res = Results(self.fdtd, self.dir)
        fig = res.AddFigure('Feed point', grid=(2, 1), sharex=True)
        fig.AddCurve(res.S(7, 7), label='$S_{77}$')
        fig.AddCurve(res.Zin(7), fmt='real', axes=1)
        return res

    def test_run_writes_setup(self):
        # the structure, ports and boxes, for post-processing without the script
        for name in ('openEMS_setup.xml', 'openEMS_setup.json'):
            self.assertTrue(os.path.isfile(os.path.join(self.dir, name)), name)
        fdtd = openEMS()
        fdtd.ReadFromXML(os.path.join(self.dir, 'openEMS_setup.xml'))
        fdtd.ReadSetup(os.path.join(self.dir, 'openEMS_setup.json'))
        self.assertEqual(fdtd.GetPort(7).U_filenames, self.port.U_filenames)

    @unittest.skipUnless(HAS_VTK, 'vtk not available')
    def test_results_stored(self):
        # shown figures are stored next to that setup, the setup kept; shown in a
        # viewer of the structure, here its output mode: images
        out = tempfile.mkdtemp()
        os.environ['CSXCAD_VIEWER_OUTPUT'] = out
        try:
            res = self._results()
            state = res.Show()
            self.assertIn('figures/Feed point', state['visible'])
            self.assertTrue(any(fn.endswith('_Feed_point.png') for fn in os.listdir(out)), os.listdir(out))
            with open(res.SetupFile()) as f:
                data = json.load(f)
            self.assertEqual([f['name'] for f in data['results']['figures']], ['Feed point'])
            self.assertEqual(len(data['ports']), 1)
            # without a setup of Run() nothing is written
            other = tempfile.mkdtemp()
            try:
                Results(self.fdtd, other, f=res.f).Show()
                self.assertEqual(os.listdir(other), [])
            finally:
                shutil.rmtree(other)
        finally:
            os.environ.pop('CSXCAD_VIEWER_OUTPUT', None)
            shutil.rmtree(out)

    @unittest.skipUnless(HAS_VTK, 'vtk not available')
    def test_openems_view(self):
        from openEMS.Viewer import CLI
        self._results().Write()

        def run(*args):
            out, err = io.StringIO(), io.StringIO()
            with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
                code = CLI.Main([self.dir] + list(args))
            return code, out.getvalue(), err.getvalue()
        code, out, err = run('--describe', 'json')
        self.assertEqual(code, 0, err)
        d = json.loads(out)
        self.assertEqual(list(d['figures']), ['figures/Feed point'])
        self.assertEqual(d['figures']['figures/Feed point']['curves'], {'S₇₇': True, 'Re Zin7': True})
        et = d['items']['results/fields/Et']
        self.assertFalse(et['visible'])                       # the dumps start hidden
        self.assertEqual(et['settings']['quantity']['choices'], ['x', 'y', 'z', 'magnitude'])
        self.assertTrue(et['settings']['quantity']['help'])

        # the view's settings and visibility reach the items and figures added later
        code, out, err = run('--print-view', '--set', 'visible={"results/fields/Et": true, '
                             '"figures/Feed point/Re Zin7": false}',
                             '--set', 'items={"results/fields/Et": {"quantity": "z", "scale": "log"}}')
        self.assertEqual(code, 0, err)
        st = json.loads(out)
        self.assertTrue(st['visible']['results/fields/Et'])
        self.assertFalse(st['visible']['figures/Feed point/Re Zin7'])
        self.assertEqual((st['items']['results/fields/Et']['quantity'], st['items']['results/fields/Et']['scale']),
                         ('z', 'log'))

        figs = os.path.join(self.dir, 'figs')
        self.assertEqual(run('--figures', figs)[0], 0)
        self.assertEqual(sorted(os.listdir(figs)), ['Feed_point.json', 'Feed_point.png'])
        # the values of the curves next to the image, as plotted
        with open(os.path.join(figs, 'Feed_point.json')) as f:
            data = json.load(f)
        self.assertEqual(data['name'], 'Feed point')
        lines = [c for c in data['curves'] if c['kind'] == 'line']
        self.assertTrue(lines)
        self.assertTrue(all(len(c['x']) == len(c['y']) > 1 for c in lines))
        self.assertEqual(len(data['axes']), 2)
        self.assertTrue(data['axes'][1]['xlabel'])   # shared: at the bottom only
        self.assertEqual(sorted(set(c['axes'] for c in lines)), [0, 1])

        # mistakes stop it, naming what is valid
        code, _, err = run('--print-view', '--set', 'items={"results/fields/Et": {"quantity": "q"}}')
        self.assertEqual(code, 1)
        self.assertIn('invalid quantity "q", use one of', err)
        code, _, err = run('--print-view', '--set', 'visible={"results/fields/E": true}')
        self.assertEqual(code, 1)
        self.assertIn('no tree path results/fields/E; the paths:', err)
        self.assertIn('results/fields/Et', err)
        code, _, err = run('--print-view', '--set', 'items={"results/E": {"scale": "log"}}')
        self.assertIn('no item or figure results/E; the items and figures: results/fields/Et', err)
        # a window without a display: a message, no traceback
        from unittest import mock
        from CSXCAD.Viewer import Core
        with mock.patch.object(Core, 'DisplayAvailable', return_value=False):
            code, _, err = run()
        self.assertEqual(code, 1)
        self.assertIn('openems-view: no usable display to open a window', err)
        # a folder without the setup of Run() says how to get one
        empty = tempfile.mkdtemp()
        try:
            err = io.StringIO()
            with contextlib.redirect_stderr(err):
                self.assertEqual(CLI.Main([empty, '--describe']), 1)
            self.assertIn('no openEMS_setup.xml in it (Run() writes it)', err.getvalue())
        finally:
            shutil.rmtree(empty)


    @unittest.skipUnless(HAS_VTK, 'vtk not available')
    def test_broken_setup_file(self):
        # a fault in the setup file costs its ports or figures, not the view
        self._results().Write()
        fn = os.path.join(self.dir, 'openEMS_setup.json')
        with open(fn) as f:
            good = json.load(f)
        npz = os.path.join(self.dir, 'openEMS_setup.npz')
        bad_figure = json.loads(json.dumps(good))
        bad_figure['results']['figures'][0]['entries'][0]['q']['q'] = 'Unknown'
        bad_port = json.loads(json.dumps(good))
        bad_port['ports'][0]['args']['start'][2] += 2
        for case, data, lost in (('figure', bad_figure, 'no stored figures'), ('port', bad_port, 'no ports'),
                                 ('truncated', None, 'no ports')):
            with self.subTest(case=case):
                with open(fn, 'w') as f:
                    f.write(json.dumps(data) if data else json.dumps(good)[:100])
                code, out, err = self._cli('--describe', 'json')
                self.assertEqual(code, 0, err)
                self.assertIn(lost, err)
                d = json.loads(out)
                self.assertIn('results/fields/Et', d['items'])
                self.assertEqual(d['figures'], {})
        with open(fn, 'w') as f:
            json.dump(good, f)
        os.remove(npz) if os.path.exists(npz) else None
        code, out, err = self._cli('--describe', 'json')
        self.assertEqual(code, 0, err)

    def _cli(self, *args):
        from openEMS.Viewer import CLI
        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = CLI.Main([self.dir] + list(args))
        return code, out.getvalue(), err.getvalue()

    @unittest.skipUnless(HAS_VTK, 'vtk not available')
    def test_items_stored(self):
        # the 3D items a script showed with its figures come back in
        # openems-view with their settings, in the script's view, and the
        # dump they show is not added a second time
        from CSXCAD.Viewer import Viewer
        from openEMS.Viewer import FieldSlices, FarField
        nf2ff = os.path.join(self.dir, 'nf2ff_3D.h5')
        _WriteNF2FF(nf2ff)
        v = Viewer(self.fdtd.GetCSX(), offscreen=True, transparency=0.5, grid=False)
        v.AddItem(FieldSlices(os.path.join(self.dir, 'Et.h5'), quantity='z', contours=True, norm=2.0))
        v.AddItem(FarField(nf2ff, dynamic_range=20), visible=False)
        # a time-domain dump shown at a frequency: its freq is set before its domain
        WriteDump(os.path.join(self.dir, 'Ht.h5'), LINES, [_Field().real * k for k in (0.5, 1.0, -0.5)],
                  times=[0.0, 1e-10, 2e-10])
        v.AddItem(FieldSlices(os.path.join(self.dir, 'Ht.h5'), domain='frequency', freq=1e9))
        v.Fit()
        v.Azimuth(30)
        camera = v.GetState()['camera']
        res = self._results()
        res.AddToViewer(v)
        with open(res.SetupFile()) as f:
            data = json.load(f)['results']
        self.assertEqual([(d['type'], d['file'], d['name'], d['group']) for d in data['items']],
                         [('FieldSlices', 'Et.h5', 'Et', 'results/fields'),
                          ('FarField', 'nf2ff_3D.h5', 'nf2ff_3D', 'results/farfield'),
                          ('FieldSlices', 'Ht.h5', 'Ht', 'results/fields')])
        self.assertEqual(data['items'][0]['settings']['norm'], 2.0)
        self.assertNotIn('visible', data['items'][0])
        self.assertFalse(data['items'][1]['visible'])
        self.assertEqual((data['view']['transparency'], data['view']['grid']), (0.5, False))
        self.assertNotIn('items', data['view'])

        code, out, err = self._cli('--print-view', '--set', 'items={"results/farfield/nf2ff_3D": {"cuts": true}}')
        self.assertEqual(code, 0, err)
        st = json.loads(out)
        self.assertEqual(sorted(st['items']), ['figures/Feed point', 'results/farfield/nf2ff_3D', 'results/fields/Et',
                                               'results/fields/Ht'])
        self.assertEqual((st['items']['results/fields/Ht']['domain'], st['items']['results/fields/Ht']['freq']),
                         ('frequency', 1e9))
        self.assertNotIn('not applied', err)
        et, ff = st['items']['results/fields/Et'], st['items']['results/farfield/nf2ff_3D']
        self.assertEqual((et['quantity'], et['contours'], et['norm']), ('z', True, 2.0))
        self.assertEqual((ff['dynamic_range'], ff['cuts']), (20.0, True))   # the option on top
        self.assertTrue(st['visible']['results/fields/Et'])
        self.assertFalse(st['visible']['results/farfield/nf2ff_3D'])
        self.assertEqual((st['transparency'], st['grid']['visible']), (0.5, False))
        np.testing.assert_allclose(st['camera']['position'], camera['position'], rtol=1e-6)
        # the options win over the stored view
        code, out, err = self._cli('--print-view', '--set', 'transparency=0.2', '--set', 'view=+z')
        self.assertEqual(code, 0, err)
        st = json.loads(out)
        self.assertEqual(st['transparency'], 0.2)
        self.assertNotEqual(st['camera']['position'], camera['position'])
        # a file gone (e.g. after a cleanup): the item is left out
        os.remove(nf2ff)
        code, out, err = self._cli('--print-view')
        self.assertEqual(code, 0, err)
        self.assertNotIn('results/farfield/nf2ff_3D', json.loads(out)['items'])

        # a Results restored from the file shows them too, in a viewer of its own
        out = tempfile.mkdtemp()
        os.environ['CSXCAD_VIEWER_OUTPUT'] = out
        try:
            _WriteNF2FF(nf2ff)
            loaded = Results.Load(self.fdtd, self.dir, res.SetupFile())
            self.assertEqual(loaded.view['transparency'], 0.5)
            st = loaded.Show()
            self.assertIn('results/farfield/nf2ff_3D', st['items'])
            self.assertEqual(st['transparency'], 0.5)
        finally:
            os.environ.pop('CSXCAD_VIEWER_OUTPUT', None)
            shutil.rmtree(out)

    @unittest.skipUnless(HAS_VTK, 'vtk not available')
    def test_debug_pec(self):
        # the metal edges of debug_PEC: on the mesh lines of the strip, with
        # their unit and direction, shown hidden by openems-view
        from CSXCAD.Viewer import Viewer
        from CSXCAD.Viewer.Files import ReadFile, FileUnit
        from openEMS.Viewer import CLI
        sim = os.path.join(self.dir, 'pec')
        fdtd, csx = _make_fdtd()
        PORTS['MSL'](fdtd, csx)
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(fdtd.Run(sim, setup_only=True, debug_PEC=True), 0)
        self.assertEqual(CLI.DebugFiles(sim), [os.path.join(sim, 'PEC_dump.vtp')])
        data = ReadFile(CLI.DebugFiles(sim)[0])
        self.assertEqual(FileUnit(data), 1.0)                 # metres
        from vtkmodules.util.numpy_support import vtk_to_numpy
        direction = vtk_to_numpy(data.GetCellData().GetArray('direction'))
        self.assertEqual(len(direction), data.GetNumberOfLines())
        self.assertEqual(set(direction), {0, 1})              # a sheet in z: x and y edges
        np.testing.assert_allclose(data.GetBounds(), (0, 0.030, 0.040, 0.044, 0.010, 0.010), atol=1e-7)

        v = Viewer(fdtd.GetCSX(), offscreen=True)
        item = v.AddFile(CLI.DebugFiles(sim)[0])
        np.testing.assert_allclose(item.GetBounds(), v._scene.Entry('msl').GetBounds(), atol=1e-5)
        # added again: shown, or as the one it replaces (visible=None), hidden if new
        path = 'results/debug/PEC_dump.vtp'
        CLI.ShowDebugFiles(v, sim)
        self.assertTrue(v.GetVisible(path))
        CLI.ShowDebugFiles(v, sim, visible=None)
        self.assertTrue(v.GetVisible(path))
        v.RemoveItem(path)
        CLI.ShowDebugFiles(v, sim, visible=None)
        self.assertFalse(v.GetVisible(path))
        self.assertEqual(CLI.FieldDumps(fdtd.GetCSX(), sim, fd_only=True), [])

        out, err = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
            code = CLI.Main([sim, '--describe', 'json', '--set', 'isolate=type:Metal'])
        self.assertEqual(code, 0, err.getvalue())
        d = json.loads(out.getvalue())
        pec = d['items']['results/debug/PEC_dump.vtp']
        self.assertFalse(pec['visible'])
        self.assertEqual(pec['settings']['color_by']['choices'], ['solid', 'direction'])
        self.assertEqual([p['name'] for p in d['properties'] if p['shown']], ['msl'])

if __name__ == '__main__':
    unittest.main()
