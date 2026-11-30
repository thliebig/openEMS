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
Run control: the --stdio-control protocol of openEMS, read by openEMS.run
(RunState, RunControl) and used by Run(control=...). The process tests run a
model of 9261 cells in a child process, about a second each.
"""

import contextlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import unittest

import numpy as np

from CSXCAD import ContinuousStructure
from openEMS.openEMS import openEMS
from openEMS import run, setup_file

# long enough to be still running when a test sends its commands
RUNNING = 10**7


def _Model(nts=3000, end_criteria=1e-5, custom=False):
    """ A lumped port in a small box with Mur boundaries. """
    fdtd = openEMS(NrTS=nts, EndCriteria=end_criteria)
    if custom:
        fdtd.SetCustomExcite('sin(2*pi*1e9*t)*exp(-((t-3e-9)/1e-9)^2)', 1e9, 3e9)
    else:
        fdtd.SetGaussExcite(1e9, 1e9)
    fdtd.SetBoundaryCond(['MUR'] * 6)
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    mesh = csx.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    for d in 'xyz':
        mesh.SetLines(d, np.linspace(-50, 50, 21))
    fdtd.AddLumpedPort(1, 50, [-5, -5, -5], [5, 5, 5], 'z', excite=1)
    return fdtd


def _Binary():
    """ The openEMS binary of this installation, if it can be found. """
    for root in (os.environ.get('OPENEMS_INSTALL_PATH'),):
        if root and os.path.isfile(os.path.join(root, 'bin', 'openEMS')):
            return os.path.join(root, 'bin', 'openEMS')
    return shutil.which('openEMS')


def _Lines(*records, text=()):
    return list(text) + [run.MARKER + json.dumps(r) for r in records]


class Test_RunState(unittest.TestCase):
    def test_records_and_text(self):
        st = run.RunState()
        kinds = [st.Feed(line)[0] for line in _Lines(
            dict(rec='hello', protocol=1, version='v', pid=1),
            dict(rec='phase', phase='setup'),
            dict(rec='setup', cells=10, max_timesteps=1000, end_criteria_dB=-50.0),
            dict(rec='phase', phase='run'),
            dict(rec='progress', t=0.5, ts=100, ts_per_s=200.0, max_timesteps=1000,
                 end_criteria_dB=-50.0, energy=1.0, decay_dB=-3.0),
            text=['Running FDTD engine...'])]
        self.assertEqual(kinds, ['text'] + ['record'] * 5)
        # a broken record stays text, so nothing gets lost
        self.assertEqual(st.Feed(run.MARKER + '{"rec": "progr')[0], 'text')
        self.assertEqual(st.Feed(run.MARKER + '{"x": 1}')[0], 'text')
        # records only on stdout
        self.assertEqual(st.Feed(run.MARKER + '{"rec": "end"}', 'stderr')[0], 'text')
        status = st.Status()
        self.assertEqual((status['phase'], status['ts'], status['decay_dB'], status['outcome']),
                         ('run', 100, -3.0, 'running'))
        self.assertAlmostEqual(status['remaining_s'], 900 / 200.0)
        # an ack changes what the run works towards
        st.Feed(_Lines(dict(rec='ack', cmd='max-timesteps', value=2000))[0])
        st.Feed(_Lines(dict(rec='ack', cmd='end-criteria', value=None))[0])
        self.assertEqual((st.max_timesteps, st.end_criteria_dB), (2000, None))
        for line in _Lines(dict(rec='end', reason='stopped', ts=150, t=0.7, decay_dB=-5.0,
                                max_timesteps=2000, end_criteria_dB=None),
                           dict(rec='phase', phase='done')):
            st.Feed(line)
        st.exit_code = 0
        self.assertEqual(st.Outcome(), 'ok')
        self.assertEqual(st.EndText(), 'stopped after 150 timesteps (-5.0 dB) in 0.7s')

    def test_outcomes(self):
        st = run.RunState()
        st.killed = True
        self.assertEqual(st.Outcome(), 'killed')
        # a setup error: its code, and the last lines on stderr
        st = run.RunState()
        st.Feed('openEMS::SetupFDTD: Error: the mesh is too large', 'stderr')
        st.Feed(_Lines(dict(rec='error', kind='setup', code=2, message='the setup failed'))[0])
        st.exit_code = 2
        self.assertEqual(st.Outcome(), 'error')
        self.assertIn('error code 2', st.ErrorMessage())
        self.assertIn('the mesh is too large', st.ErrorMessage())
        # a crash: no end record, the exit status
        st = run.RunState()
        st.Feed(_Lines(dict(rec='phase', phase='run'))[0])
        st.exit_code = -11
        self.assertEqual(st.Outcome(), 'error')
        self.assertIn('exit status -11', st.ErrorMessage())
        # an error of a command does not fail the run
        st = run.RunState()
        for line in _Lines(dict(rec='error', kind='command', cmd='x', message='unknown'),
                           dict(rec='end', reason='end_criteria', ts=10)):
            st.Feed(line)
        st.exit_code = 0
        self.assertEqual(st.Outcome(), 'ok')

    def test_decay_estimate(self):
        st = run.RunState()
        st.Feed(_Lines(dict(rec='setup', max_timesteps=10000, end_criteria_dB=-50.0))[0])
        # rising to the maximum, then falling by 0.01 dB per timestep
        for ts in range(0, 2001, 100):
            dB = -10 + ts / 100.0 if ts < 1000 else -0.01 * (ts - 1000)
            st.Feed(_Lines(dict(rec='progress', ts=ts, ts_per_s=1000.0, decay_dB=min(dB, 0.0)))[0])
        est = st.DecayEstimate()
        self.assertEqual(est['ts'], 6000)
        self.assertAlmostEqual(est['seconds'], 4.0)
        self.assertFalse(est['runs_out'])
        st.max_timesteps = 5000
        self.assertTrue(st.DecayEstimate()['runs_out'])
        # a decay that has come to a halt (a resonance, a closed box) never gets there
        st.max_timesteps = 10000
        for ts in range(2100, 4001, 100):
            st.Feed(_Lines(dict(rec='progress', ts=ts, ts_per_s=1000.0, decay_dB=-10.0 - 1e-9 * ts))[0])
        self.assertEqual(st.DecayEstimate(), dict(ts=None, seconds=None, runs_out=True, stalled=True))
        # no end criteria, nothing to estimate
        st.end_criteria_dB = None
        self.assertIsNone(st.DecayEstimate())


class Test_Options(unittest.TestCase):
    def test_round_trip(self):
        args = run.OptionsToArgs(dict(engine='gpu', debug_PEC=True, disable_dumps=False,
                                      numThreads=4, verbose=0))
        self.assertEqual(args, ['--engine=gpu', '--debug-PEC', '--numThreads=4', '--verbose=0'])
        self.assertEqual(run.ArgsToOptions(args + ['-vv']),
                         {'engine': 'gpu', 'debug-PEC': True, 'numThreads': '4', 'verbose': 2})
        with self.assertRaisesRegex(ValueError, 'start with --'):
            run.ArgsToOptions(['engine=gpu'])

    def test_control_mode(self):
        env = os.environ.pop(run.CONTROL_ENV, None)
        try:
            self.assertIsNone(run.ControlMode(None))
            self.assertEqual(run.ControlMode('Window'), 'window')
            os.environ[run.CONTROL_ENV] = 'process'
            self.assertEqual(run.ControlMode(None), 'process')
            self.assertIsNone(run.ControlMode('none'))
            self.assertIsNone(run.ControlMode(False))
            os.environ[run.CONTROL_ENV] = 'gui'
            with self.assertRaisesRegex(ValueError, "OPENEMS_RUN_CONTROL: unknown run control 'gui'; "
                                                    "valid: 'window', 'process', 'none'"):
                run.ControlMode(None)
        finally:
            os.environ.pop(run.CONTROL_ENV, None)
            if env is not None:
                os.environ[run.CONTROL_ENV] = env


class Test_RunControl(unittest.TestCase):
    """ Real child processes, with the Python bindings and the binary. """
    def setUp(self):
        self.dir = tempfile.mkdtemp()
        self.rcs = []

    def tearDown(self):
        for rc in self.rcs:
            rc.Kill()
        shutil.rmtree(self.dir, ignore_errors=True)

    def _Xml(self, name='model', **kw):
        path = os.path.join(self.dir, name)
        os.makedirs(path)
        xml = os.path.join(path, 'model.xml')
        self.assertTrue(_Model(**kw).Write2XML(xml))
        return xml

    def _Run(self, xml, on_running=None, **kw):
        """ Run `xml`; `on_running(rc)` once, at the first progress record. """
        rc = run.RunControl(xml, **kw)
        self.rcs.append(rc)
        records = []

        def on_record(rec):
            records.append(rec)
            if on_running and rec['rec'] == 'progress' and \
                    sum(r['rec'] == 'progress' for r in records) == 1:
                on_running(rc)
        rc.on_record = on_record
        rc.Start()
        rc.Wait(interruptible=False, timeout=120)
        return rc, records

    def test_run_to_end(self):
        xml = self._Xml()
        rc, records = self._Run(xml)
        st = rc.state
        self.assertEqual(st.Outcome(), 'ok', st.ErrorMessage())
        self.assertEqual([r['phase'] for r in records if r['rec'] == 'phase'],
                         ['read', 'setup', 'run', 'postprocess', 'done'])
        self.assertEqual((st.hello['protocol'], st.setup['cells'], st.setup['max_timesteps']),
                         (run.PROTOCOL, 21**3, 3000))
        self.assertIn(st.end['reason'], ('end_criteria', 'max_timesteps'))
        self.assertTrue(st.decay)
        self.assertTrue(os.path.isfile(os.path.join(os.path.dirname(xml), 'port_ut_1')))

    def test_commands(self):
        xml = self._Xml(nts=RUNNING, end_criteria=0)

        def on_running(rc):
            rc.Send('bogus')
            rc.SetMaxTimesteps(1)
            rc.SetEndCriteria(-3)
        rc, records = self._Run(xml, on_running)
        st = rc.state
        self.assertEqual(st.Outcome(), 'ok', st.ErrorMessage())
        errors = [r for r in records if r['rec'] == 'error']
        self.assertEqual([e['cmd'] for e in errors], ['bogus', 'max-timesteps 1'])
        self.assertIn('valid commands: stop, dump-fd', errors[0]['message'])
        self.assertIn('above the current timestep', errors[1]['message'])
        self.assertEqual([(a['cmd'], a['value']) for a in st.acks], [('end-criteria', -3.0)])
        self.assertEqual(st.end['reason'], 'end_criteria')
        self.assertLessEqual(st.end['decay_dB'], -3.0)

    def test_max_timesteps(self):
        # a custom excitation is sampled up to the max. timesteps of the setup:
        # raising them is refused, lowering is fine
        xml = self._Xml(nts=RUNNING // 10, end_criteria=0, custom=True)

        def on_running(rc):
            rc.SetMaxTimesteps(RUNNING)
            rc.SetMaxTimesteps(rc.state.progress['ts'] + 200)
        rc, records = self._Run(xml, on_running)
        st = rc.state
        self.assertEqual(st.Outcome(), 'ok', st.ErrorMessage())
        errors = [r for r in records if r['rec'] == 'error']
        self.assertEqual(len(errors), 1)
        self.assertIn('the custom excitation is sampled for the 1000000 timesteps', errors[0]['message'])
        self.assertEqual(st.end['reason'], 'max_timesteps')
        self.assertEqual(st.end['ts'], st.acks[0]['value'])

    def test_stop_kill_and_end_of_stdin(self):
        # stopped: the results are written
        xml = self._Xml('stop', nts=RUNNING, end_criteria=0)
        rc, _ = self._Run(xml, lambda rc: rc.Stop())
        self.assertEqual((rc.state.Outcome(), rc.state.end['reason']), ('ok', 'stopped'))
        self.assertEqual(rc.state.phase, 'done')
        self.assertTrue(os.path.isfile(os.path.join(os.path.dirname(xml), 'port_ut_1')))
        # the end of stdin stops as well: a runner that is gone leaves no orphan
        rc, _ = self._Run(xml, lambda rc: rc.Close())
        self.assertEqual((rc.state.Outcome(), rc.state.end['reason']), ('ok', 'stopped'))
        # killed: no end
        rc, _ = self._Run(xml, lambda rc: rc.Kill())
        self.assertEqual(rc.state.Outcome(), 'killed')
        self.assertIsNone(rc.state.end)

    def test_setup_only_and_errors(self):
        xml = self._Xml()
        rc, records = self._Run(xml, setup_only=True)
        self.assertEqual(rc.state.Outcome(), 'ok', rc.state.ErrorMessage())
        self.assertNotIn('run', [r.get('phase') for r in records])
        # an XML that cannot be read
        bad = os.path.join(self.dir, 'bad.xml')
        with open(bad, 'w') as f:
            f.write('<openEMS>')
        rc, _ = self._Run(bad)
        self.assertEqual(rc.state.Outcome(), 'error')
        self.assertIn('reading', rc.state.ErrorMessage())
        # an unknown openEMS option says where the options are listed
        rc, _ = self._Run(xml, args=['--bogus'])
        self.assertEqual(rc.state.Outcome(), 'error')
        self.assertIn('openEMS --help lists the options', rc.state.ErrorMessage())

    def test_openems_run_stdin(self):
        # openems-run passes the lines of its stdin on as commands ...
        def openems_run(xml, stdin):
            p = subprocess.Popen([sys.executable, '-m', 'openEMS.run', '--json', xml], stdin=subprocess.PIPE,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
            out, err = p.communicate(stdin, timeout=120)
            ends = [json.loads(line) for line in out.splitlines() if '"rec": "end"' in line]
            return p.returncode, ends[-1]['reason'] if ends else err
        xml = self._Xml('cmd', nts=RUNNING, end_criteria=0)
        self.assertEqual(openems_run(xml, 'end-criteria -3\n'), (run.EXIT_OK, 'end_criteria'))
        # ... and its end does not stop the run
        xml = self._Xml('eof', nts=500)
        self.assertEqual(openems_run(xml, ''), (run.EXIT_OK, 'max_timesteps'))

    @unittest.skipIf(_Binary() is None, 'no openEMS binary (set OPENEMS_INSTALL_PATH)')
    def test_binary(self):
        xml = self._Xml(nts=RUNNING, end_criteria=0)
        rc, _ = self._Run(xml, lambda rc: rc.SetEndCriteria(-3), openems=_Binary())
        self.assertEqual(rc.state.Outcome(), 'ok', rc.state.ErrorMessage())
        self.assertEqual(rc.state.end['reason'], 'end_criteria')
        # setup only: the binary's --no-simulation ends with code 1, not a failure
        rc, _ = self._Run(xml, openems=_Binary(), setup_only=True)
        self.assertEqual(rc.state.Outcome(), 'ok', rc.state.ErrorMessage())


def _HaveQt():
    try:
        import PySide6  # noqa: F401
        import matplotlib  # noqa: F401
        return True
    except ImportError:
        return False


class _FakeRun(run.RunControl):
    """ A RunControl without a process: the test feeds the lines. """
    def __init__(self):
        super().__init__('/tmp/sim/model.xml')
        self.sent = []
        self.lines = []

    def Start(self):
        self._proc = True
        self.state.started = time.time()

    def Send(self, command):
        self.sent.append(command)
        return True

    def Kill(self):
        self.sent.append('KILL')
        self.state.killed = True

    def Running(self):
        return not self.state.Finished()

    def Poll(self, timeout=0.0):
        for line in self.lines:
            self._Handle('stdout', line)
        self.lines = []
        return not self.state.Finished()


@unittest.skipUnless(_HaveQt(), 'needs PySide6 and matplotlib')
class Test_RunPanel(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        from CSXCAD.Viewer.GUI import GetApp
        cls.app = GetApp()

    def test_panel(self):
        from openEMS.Viewer.RunPanel import RunPanel
        rc = _FakeRun()
        panel = RunPanel(rc)
        outcomes = []
        panel.finished.connect(outcomes.append)
        panel.Start()
        # Stop during the setup kills: nothing to write yet
        rc.lines = _Lines(dict(rec='hello', protocol=1), dict(rec='phase', phase='setup'))
        panel._Tick()
        self.assertFalse(panel.dump_btn.isEnabled())
        panel.Stop()
        self.assertEqual(rc.sent, ['KILL'])
        rc.state.killed = False
        del rc.sent[:]
        # in the time loop: the fields follow openEMS, edits become commands
        rc.lines = _Lines(dict(rec='setup', cells=100, max_timesteps=1000, end_criteria_dB=-50.0,
                               excitation=0, engine='e', threads=2),
                          dict(rec='phase', phase='run'),
                          dict(rec='progress', t=1.0, ts=100, ts_per_s=100.0, max_timesteps=1000,
                               end_criteria_dB=-50.0, decay_dB=0.0),
                          text=['Running FDTD engine'])
        panel._Tick()
        self.assertEqual((panel.crit_spin.value(), panel.max_spin.value()), (-50.0, 1000))
        self.assertTrue(panel.dump_btn.isEnabled())
        self.assertIn('100 / 1,000 timesteps', panel.progress.format())
        panel.crit_spin.setValue(-40.0)
        panel.max_spin.setValue(5000)
        panel.crit_none.setChecked(True)
        panel.dump_btn.click()
        panel.stop_btn.click()
        self.assertEqual(rc.sent, ['end-criteria -40.0', 'max-timesteps 5000', 'end-criteria none',
                                   'dump-fd', 'stop'])
        del rc.sent[:]
        # a decay that runs out before the end criteria: offered to raise the max.
        rc.lines = _Lines(*[dict(rec='progress', t=1.0, ts=ts, ts_per_s=100.0, max_timesteps=1000,
                                 end_criteria_dB=-50.0, decay_dB=-0.01 * (ts - 100))
                            for ts in range(200, 901, 100)])
        panel._Tick()
        self.assertFalse(panel.raise_max.isHidden())
        panel.raise_max.click()
        self.assertEqual(rc.sent, ['max-timesteps 5610'])
        # an error of a command shows, the run goes on
        rc.lines = _Lines(dict(rec='error', kind='command', cmd='max-timesteps 1', message='above the current'))
        panel._Tick()
        self.assertIn('above the current', panel.message.text())
        # the end
        rc.lines = _Lines(dict(rec='end', reason='stopped', ts=950, t=9.5, decay_dB=-8.5),
                          dict(rec='phase', phase='done'))
        rc.state.exit_code = 0
        panel._Tick()
        self.assertEqual(outcomes, ['ok'])
        self.assertFalse(panel.stop_btn.isEnabled())
        self.assertIn('stopped after 950 timesteps', panel.header.text())
        panel.deleteLater()


def _HaveViewer():
    try:
        import vtkmodules  # noqa: F401
    except ImportError:
        return False
    return _HaveQt()


@unittest.skipUnless(_HaveViewer(), 'needs VTK, PySide6 and matplotlib')
class Test_ViewRun(unittest.TestCase):
    """ openems-view --run: the run in a dock, the results after it. """
    def setUp(self):
        os.environ.setdefault('QT_QPA_PLATFORM', 'offscreen')
        self.cwd = os.getcwd()
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.dir, ignore_errors=True)

    def test_view_run(self):
        from PySide6.QtCore import QTimer, QEventLoop, QSettings
        from PySide6.QtWidgets import QWidget
        from CSXCAD.Viewer import Viewer
        from CSXCAD.Viewer.GUI import GetApp
        from openEMS.Viewer import CLI
        GetApp()
        # the window layout into the scratch folder, not the user's settings
        for fmt in (QSettings.Format.NativeFormat, QSettings.Format.IniFormat):
            QSettings.setPath(fmt, QSettings.Scope.UserScope, self.dir)
        fdtd = _Model(nts=RUNNING, end_criteria=0)
        fdtd.GetCSX().AddDump('Ef', dump_type=10, file_type=1, dump_mode=2,
                              frequency=[1e9]).AddBox([-50, -50, 0], [50, 50, 0])
        sim = os.path.join(self.dir, 'sim')
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(fdtd.Run(sim, setup_only=True), 0)   # writes the setup to run
        args = CLI._Parser().parse_args([sim, '--run'])
        FDTD, results, sim_dir = CLI.Load(sim)
        # as openems-view does it, with a viewer that needs no display
        v = Viewer(FDTD.GetCSX(), offscreen=True)
        rc, window_class, done = CLI.RunViewer(v, FDTD, results, sim_dir, args)
        win = window_class(v, render_widget=QWidget())
        events = []

        def drive():
            st = rc.state
            items = v.GetItems()
            if st.progress and 'dump' not in events:
                events.append('dump')
                win.run_panel._DumpFD()
            elif st.fd_dumps and 'snapshot' not in events and 'results/fields/Ef' in items:
                # a copy is shown during the run, not the file openEMS writes again at the end
                events.append('snapshot')
                self.assertNotEqual(os.path.dirname(items['results/fields/Ef'].source.path), sim)
                v.SetVisible('results/fields/Ef', True)
                win.run_panel.Stop()
            elif st.Finished() and 'end' not in events:
                events.append('end')
                self.assertEqual(os.path.dirname(items['results/fields/Ef'].source.path), sim)
                self.assertTrue(v.GetVisible('results/fields/Ef'))   # kept from the snapshot
                win.close()
        loop = QEventLoop()
        win.closed.connect(loop.quit)
        timer = QTimer()
        timer.timeout.connect(drive)
        guard = QTimer()
        guard.setSingleShot(True)
        guard.timeout.connect(lambda: (rc.Kill(), loop.quit()))
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            win.show()
            win.Start()
            timer.start(50)
            guard.start(60000)
            loop.exec()
            timer.stop()
            guard.stop()
            code = done()
        self.assertEqual(events, ['dump', 'snapshot', 'end'])
        self.assertEqual(code, run.EXIT_OK)

    def test_run_arguments(self):
        from openEMS.Viewer import CLI
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            self.assertEqual(CLI.Main([self.dir, '--png', 'x.png', '--run']), 2)
            self.assertEqual(CLI.Main([self.dir, '--cleanup']), 2)
        self.assertIn('--run shows the run in the window', err.getvalue())
        self.assertIn('--cleanup only goes with --run', err.getvalue())


class Test_Run(unittest.TestCase):
    """ Run(control='process'): the setup goes through the XML, the script continues. """
    def setUp(self):
        self.cwd = os.getcwd()   # Run() changes into the simulation path
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.dir, ignore_errors=True)

    def _Quiet(self, func, *args, **kw):
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            return func(*args, **kw)

    def test_run_process(self):
        fdtd = _Model()
        sim = os.path.join(self.dir, 'sim')
        self.assertIsNone(self._Quiet(fdtd.Run, sim, control='process'))
        self.assertTrue(os.path.isfile(os.path.join(sim, 'port_ut_1')))
        # the ports the script set up stay next to the XML: the child does not rewrite them
        with open(os.path.join(sim, setup_file.SetupFileName(setup_file.RUN_SETUP))) as f:
            self.assertEqual(len(json.load(f)['ports']), 1)
        self.assertEqual(os.getcwd(), os.path.realpath(sim))
        # the same with setup only
        self.assertEqual(self._Quiet(fdtd.Run, sim, setup_only=True, control='process'), 0)

    def test_set_abort(self):
        # SetAbort from another thread reaches the child process
        fdtd = _Model(nts=RUNNING, end_criteria=0)
        sim = os.path.join(self.dir, 'sim')
        timer = threading.Timer(3.0, fdtd.SetAbort, (True,))
        timer.start()
        t0 = time.time()
        try:
            self.assertIsNone(self._Quiet(fdtd.Run, sim, control='process'))
        finally:
            timer.cancel()
        self.assertLess(time.time() - t0, 60)
        self.assertTrue(os.path.isfile(os.path.join(sim, 'port_ut_1')))

    def test_unknown_control(self):
        fdtd = _Model()
        sim = os.path.join(self.dir, 'never')
        with self.assertRaisesRegex(ValueError, "control: unknown run control 'gui'; valid: 'window'"):
            fdtd.Run(sim, control='gui')
        self.assertFalse(os.path.exists(sim))


if __name__ == '__main__':
    unittest.main()
