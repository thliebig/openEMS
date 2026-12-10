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
import socket
import subprocess
import sys
import tempfile
import threading
import time
import types
import unittest
import warnings

import numpy as np

from CSXCAD import ContinuousStructure
from openEMS.openEMS import openEMS
from openEMS import run, setup_file, utilities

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


def _StatusFile(sim, *records, **runner):
    """ The status file of a run in `sim`: its runner (this process, unless
    `runner` says otherwise), then `records`. Returns the runner record. """
    os.makedirs(sim, exist_ok=True)
    rec = dict(rec='runner', protocol=1, pid=os.getpid(), host=socket.gethostname(), started=time.time(),
               xml=os.path.join(sim, 'model.xml'), sim_path=sim, args=[], command=['openems-run'])
    rec.update(runner)
    with open(os.path.join(sim, run.STATUS_FILE), 'w') as f:
        for r in (rec,) + records:
            f.write(json.dumps(r) + '\n')
    return rec


def _DeadPid():
    p = subprocess.Popen([sys.executable, '-c', 'pass'])
    p.wait()
    return p.pid


def _Append(sim, name, *lines):
    with open(os.path.join(sim, name), 'a') as f:
        for line in lines:
            f.write((line if isinstance(line, str) else json.dumps(line)) + '\n')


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
        # every estimate of a record, in order; an older openEMS sends the last one only
        st.Feed(_Lines(dict(rec='progress', ts=130, decay_dB=-4.0, decay=[[110, -3.5], [120, -3.8], [130, -4.0]]))[0])
        self.assertEqual(st.decay[-3:], [(110, -3.5), (120, -3.8), (130, -4.0)])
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

    def test_start_lock(self):
        # checking for a live run and claiming the path is one step
        d = tempfile.mkdtemp()
        try:
            lock = os.path.join(d, run.START_LOCK)
            with run._StartLock(d):
                self.assertTrue(os.path.exists(lock))
                with self.assertRaisesRegex(RuntimeError, 'another run is starting in'):
                    with run._StartLock(d):
                        pass
            self.assertFalse(os.path.exists(lock))
            open(lock, 'w').close()
            os.utime(lock, (time.time() - 60, time.time() - 60))   # left by a runner that died
            with run._StartLock(d):
                pass
            self.assertFalse(os.path.exists(lock))
        finally:
            shutil.rmtree(d)

    def test_record_after_partial_line(self):
        # openEMS prints "... " fragments without a line end; a record after one
        # is still a record, the fragment text
        rc = _FakeRun()
        texts, recs = [], []
        rc.on_text = lambda line, stream: texts.append(line)
        rc.on_record = recs.append
        rc.lines = ['Create FDTD operator ... ' + run.MARKER + '{"rec": "phase", "phase": "run"}']
        rc.Poll()
        self.assertEqual(texts, ['Create FDTD operator ... '])
        self.assertEqual([r['rec'] for r in recs], ['phase'])
        self.assertEqual(rc.state.phase, 'run')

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


    def test_probe_file(self):
        """ A probe file read while it is written: line by line, a line half
        written waits, a file written anew starts over. """
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        st = run.RunState()
        st.Feed(_Lines(dict(rec='probe', name='Ep', file='Ep', quantity='E-field',
                            columns=['Ex/(V/m)', 'Ey/(V/m)', 'Ez/(V/m)'], interval=5))[0])
        self.assertEqual(st.Status()['probes'], ['Ep'])
        pf = run.ProbeFile(st.probes[0], d)
        self.assertEqual((pf.name, pf.quantity, pf.path), ('Ep', 'E-field', os.path.join(d, 'Ep')))
        self.assertFalse(pf.Read())   # not there yet
        with open(pf.path, 'w') as f:
            f.write('% time-domain electric field probe by openEMS\n% t/s\tEx/(V/m)\tEy/(V/m)\tEz/(V/m)\n')
            f.write('1e-12\t1\t2\t3\n2e-12\t4\t5')
        self.assertTrue(pf.Read())
        self.assertEqual(pf.t.tolist(), [1e-12])
        with open(pf.path, 'a') as f:
            f.write('\t6\n3e-12\t7\t8\t9\n')
        self.assertTrue(pf.Read())
        self.assertFalse(pf.Read())
        self.assertEqual(pf.t.tolist(), [1e-12, 2e-12, 3e-12])
        self.assertEqual(pf.values[:, 2].tolist(), [3.0, 6.0, 9.0])
        with open(pf.path, 'w') as f:
            f.write('% t/s\tEx\tEy\tEz\n5e-12\t0\t0\t1\n')
        self.assertTrue(pf.Read())
        self.assertEqual(pf.t.tolist(), [5e-12])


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
            self.assertEqual(run.ControlMode('viewer'), 'viewer')
            os.environ[run.CONTROL_ENV] = 'process'
            self.assertEqual(run.ControlMode(None), 'process')
            self.assertIsNone(run.ControlMode('none'))
            self.assertIsNone(run.ControlMode(False))
            os.environ[run.CONTROL_ENV] = 'gui'
            with self.assertRaisesRegex(ValueError, "OPENEMS_RUN_CONTROL: unknown run control 'gui'; "
                                                    "valid: 'viewer', 'window', 'process', 'none'"):
                run.ControlMode(None)
        finally:
            os.environ.pop(run.CONTROL_ENV, None)
            if env is not None:
                os.environ[run.CONTROL_ENV] = env

    def test_shown_mode(self):
        out = os.environ.pop('CSXCAD_VIEWER_OUTPUT', None)
        try:
            self.assertEqual(run.ShownMode('process'), 'process')
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')   # no display here
                self.assertIn(run.ShownMode('viewer'), ('window', 'process'))   # no viewer: a window
            # a viewer without a display: one warning, the console
            from unittest import mock
            with mock.patch.object(run, 'DisplayProblem', return_value='no display'), \
                    mock.patch.object(run, 'ViewerGUIProblem', return_value='no usable display'):
                with warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter('always')
                    self.assertEqual(run.ShownMode('viewer', viewer=object()), 'process')
                self.assertEqual([str(w.message) for w in caught],
                                 ["Run: no window (no display), running with control='process'"])
            # what is missing is named (PySide6 there, whether installed or not)
            real_import = __import__
            def no_mpl(name, *a, **kw):
                if name == 'matplotlib':
                    raise ImportError(name)
                if name == 'PySide6':
                    return types.ModuleType(name)
                return real_import(name, *a, **kw)
            with mock.patch.dict(os.environ, {'QT_QPA_PLATFORM': 'offscreen'}), \
                    mock.patch('builtins.__import__', side_effect=no_mpl):
                self.assertEqual(run.DisplayProblem(), 'no matplotlib (pip install matplotlib)')
            # images instead of windows, as the viewer does, without a warning
            os.environ['CSXCAD_VIEWER_OUTPUT'] = tempfile.gettempdir()
            with warnings.catch_warnings():
                warnings.simplefilter('error')
                self.assertEqual(run.ShownMode('window'), 'process')
                self.assertEqual(run.ShownMode('viewer'), 'process')
        finally:
            os.environ.pop('CSXCAD_VIEWER_OUTPUT', None)
            if out is not None:
                os.environ['CSXCAD_VIEWER_OUTPUT'] = out

    def test_setup_files(self):
        self.assertEqual(setup_file.SetupFiles('/sim/model.xml'),
                         ['/sim/model.xml', '/sim/model.json', '/sim/model.npz'])
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(FileNotFoundError, 'no openEMS_setup.xml in it'):
                run.SetupXML(tmp)
            for fn in ['et', 'port_ut_1'] + setup_file.SetupFiles(os.path.join(tmp, 'model.xml')):
                open(os.path.join(tmp, fn), 'w').close()
            run.CleanupForRun(tmp, os.path.join(tmp, 'model.xml'))
            self.assertEqual(sorted(os.listdir(tmp)), ['model.json', 'model.npz', 'model.xml'])


class Test_RunFiles(unittest.TestCase):
    """ The files of a run in its simulation path, without processes. """
    def setUp(self):
        self.dir = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.dir, ignore_errors=True)

    def test_files(self):
        files = run.RunFiles(self.dir)
        files.Record(dict(rec='progress', ts=1))
        files.Record(dict(rec='progress', ts=2))                      # too soon after the last: left out
        files.Record(dict(rec='progress', ts=3, decay=[[3, -1.0]]))   # an energy estimate: kept
        files.ForceProgress()
        files.Record(dict(rec='progress', ts=4))                      # asked for with status
        files.Record(dict(rec='ack', cmd='end-criteria', value=-3.0))
        files.Text('some output')
        _Append(self.dir, run.COMMAND_FILE, 'stop', '', 'end-criteria -3')
        with open(os.path.join(self.dir, run.COMMAND_FILE), 'a') as f:
            f.write('max-')   # a line still being written waits
        self.assertEqual(files.Commands(), ['stop', 'end-criteria -3'])
        _Append(self.dir, run.COMMAND_FILE, 'timesteps 5')
        self.assertEqual(files.Commands(), ['max-timesteps 5'])
        self.assertEqual(files.Commands(), [])
        files.Close()
        with open(os.path.join(self.dir, run.STATUS_FILE)) as f:
            recs = [json.loads(line) for line in f]
        self.assertEqual([r.get('ts') for r in recs if r['rec'] == 'progress'], [1, 3, 4])
        self.assertEqual(recs[-1]['rec'], 'ack')
        with open(os.path.join(self.dir, run.LOG_FILE)) as f:
            self.assertEqual(f.read(), 'some output\n')
        # a new run starts them anew
        run.RunFiles(self.dir).Close()
        self.assertEqual(os.path.getsize(os.path.join(self.dir, run.STATUS_FILE)), 0)

    def test_live_run(self):
        sim = self.dir
        self.assertIsNone(run.LiveRun(sim))
        runner = _StatusFile(sim)
        self.assertEqual(run.LiveRun(sim), runner)
        with self.assertRaisesRegex(RuntimeError, 'a run is going on in .*openems-run --attach'):
            run.CheckNoLiveRun(sim)
        # a cleanup keeps its hands off its results
        _Append(sim, 'port_ut_1', '0 0')
        with self.assertRaisesRegex(RuntimeError, 'a run is going on'):
            utilities.CleanupSimPath(sim)
        self.assertTrue(os.path.isfile(os.path.join(sim, 'port_ut_1')))
        # ended, with the exit record: cleaned up with the rest
        _Append(sim, run.STATUS_FILE, dict(rec='exit', exit_code=0, killed=False))
        self.assertIsNone(run.LiveRun(sim))
        utilities.CleanupSimPath(sim)
        self.assertEqual(os.listdir(sim), [])
        # a runner that stopped touching its file, or whose process is gone
        _StatusFile(sim)
        old = time.time() - 2 * run.STALE_AFTER
        os.utime(os.path.join(sim, run.STATUS_FILE), (old, old))
        self.assertIsNone(run.LiveRun(sim))
        dead = _DeadPid()
        _StatusFile(sim, pid=dead)
        self.assertIsNone(run.LiveRun(sim))
        # on another computer only the touches tell
        _StatusFile(sim, pid=dead, host='elsewhere')
        self.assertIsNotNone(run.LiveRun(sim))

    def test_attached(self):
        sim = os.path.join(self.dir, 'sim')
        self.assertFalse(run.AttachedRun(sim).Found())
        _StatusFile(sim, dict(rec='hello', protocol=1, pid=1), dict(rec='phase', phase='run'),
                    dict(rec='setup', cells=100, max_timesteps=1000, end_criteria_dB=-50.0),
                    dict(rec='progress', t=1.0, ts=100, ts_per_s=100.0, max_timesteps=1000,
                         end_criteria_dB=-50.0, decay=[[100, -10.0]]))
        _Append(sim, run.LOG_FILE, 'line 1', 'line 2')
        texts, records = [], []
        ar = run.AttachedRun(sim, on_text=lambda line, stream: texts.append(line), on_record=records.append)
        self.assertTrue(ar.Found())
        self.assertTrue(ar.Poll())
        self.assertEqual(texts, ['line 1', 'line 2'])
        self.assertEqual([r['rec'] for r in records], ['runner', 'hello', 'phase', 'setup', 'progress'])
        status = ar.GetStatus()
        self.assertEqual((status['outcome'], status['ts'], status['runner']['pid']), ('running', 100, os.getpid()))
        self.assertEqual(status['log_tail'], ['line 1', 'line 2'])
        self.assertEqual(json.loads(json.dumps(status, default=float))['ts'], 100)
        self.assertIn('timestep 100 of 1,000', run.StatusText(status))
        # the commands go into the command file, Kill as kill, for the runner
        self.assertTrue(ar.SetEndCriteria(-40))
        ar.Kill()
        with open(os.path.join(sim, run.COMMAND_FILE)) as f:
            self.assertEqual(f.read(), 'end-criteria -40.0\nkill\n')
        # the end, as the runner writes it
        _Append(sim, run.STATUS_FILE, dict(rec='end', reason='end_criteria', ts=500, t=5.0, decay_dB=-50.0),
                dict(rec='exit', exit_code=0, killed=False, outcome='ok', t=time.time()))
        self.assertFalse(ar.Poll())
        self.assertEqual(ar.state.Outcome(), 'ok')
        self.assertIn('end criteria reached after 500 timesteps', ar.state.EndText())
        self.assertEqual(records[-1]['rec'], 'exit')
        self.assertFalse(ar.SetEndCriteria(-40))   # nothing to send to
        # a runner gone without its exit record, e.g. the computer was switched off
        gone = os.path.join(self.dir, 'gone')
        _StatusFile(gone, dict(rec='phase', phase='run'), pid=_DeadPid())
        ar = run.AttachedRun(gone)
        self.assertFalse(ar.Poll())
        self.assertEqual(ar.state.Outcome(), 'error')
        self.assertIn('ended without saying how the run ended', ar.state.ErrorMessage())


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
        # every energy estimate (every Nyquist period here), not one per record
        estimates = sum(len(r.get('decay', [])) for r in records if r['rec'] == 'progress')
        self.assertGreater(len(st.decay), len([r for r in records if r['rec'] == 'progress']))
        self.assertGreaterEqual(len(st.decay), estimates)
        ts = [d[0] for d in st.decay]
        self.assertEqual(ts, sorted(set(ts)))
        self.assertTrue(os.path.isfile(os.path.join(os.path.dirname(xml), 'port_ut_1')))
        # the time domain probes, announced after the run phase; read here as written
        self.assertEqual([(p['name'], p['quantity'], p['columns']) for p in st.probes],
                         [('port_ut_1', 'voltage', ['voltage']), ('port_it_1', 'current', ['current'])])
        kinds = [r['rec'] for r in records]
        self.assertLess(kinds.index('phase', kinds.index('setup')), kinds.index('probe'))
        for pf in rc.Probes():
            self.assertTrue(pf.Read())
            data = np.loadtxt(pf.path, comments='%', ndmin=2)
            np.testing.assert_array_equal(pf.t, data[:, 0])
            np.testing.assert_array_equal(pf.values, data[:, 1:])
        self.assertIs(rc.Probes()[0], rc.Probes()[0])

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
            # lowered by about a second of the run, so that it is still ahead
            # when openEMS reads it, on a busy machine too
            p = rc.state.progress
            ahead = max(20000, int(p.get('ts_per_s') or 0))
            rc.SetMaxTimesteps(min(p['ts'] + ahead, RUNNING // 10 - 1))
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

    def test_run_files(self):
        # the run writes its status and output into the simulation path, and takes commands from there
        xml = self._Xml(nts=RUNNING, end_criteria=0)
        sim = os.path.dirname(xml)
        seen = {}

        def on_running(rc):
            seen['live'] = run.LiveRun(sim)
            try:
                run.RunControl(xml).Start()   # a second run there
            except RuntimeError as err:
                seen['second'] = str(err)
            _Append(sim, run.COMMAND_FILE, 'end-criteria -3')
        rc, _ = self._Run(xml, on_running)
        self.assertEqual(rc.state.Outcome(), 'ok', rc.state.ErrorMessage())
        self.assertEqual(rc.state.end['reason'], 'end_criteria')
        self.assertEqual(seen['live']['pid'], os.getpid())
        self.assertIn('a run is going on in', seen['second'])
        self.assertIsNone(run.LiveRun(sim))
        with open(os.path.join(sim, run.STATUS_FILE)) as f:
            recs = [json.loads(line) for line in f]
        self.assertEqual((recs[0]['rec'], recs[-1]['rec']), ('runner', 'exit'))
        self.assertEqual((recs[-1]['outcome'], recs[-1]['status']), ('ok', run.EXIT_OK))
        self.assertIn('ack', [r['rec'] for r in recs])
        self.assertGreater(os.path.getsize(os.path.join(sim, run.LOG_FILE)), 0)
        # followed afterwards, from the files alone
        ar = run.AttachedRun(sim)
        self.assertFalse(ar.Poll())
        self.assertEqual((ar.state.Outcome(), ar.state.end['reason']), ('ok', 'end_criteria'))
        # a kill through the command file
        rc, _ = self._Run(xml, lambda rc: _Append(sim, run.COMMAND_FILE, 'kill'))
        self.assertEqual(rc.state.Outcome(), 'killed')
        self.assertTrue(run.ReadRunner(sim)[1]['killed'])

    def test_detach(self):
        # openems-run in the background, followed and controlled by its commands
        xml = self._Xml(nts=RUNNING, end_criteria=0)
        sim = os.path.dirname(xml)

        def cli(*args):
            p = subprocess.run([sys.executable, '-m', 'openEMS.run'] + list(args), stdin=subprocess.DEVNULL,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True,
                               timeout=120)
            return p.returncode, p.stdout, p.stderr
        try:
            code, out, err = cli('--detach', '--json', xml)
            self.assertEqual(code, run.EXIT_OK, err)
            self.assertEqual(json.loads(out)['rec'], 'runner')
            code, out, err = cli('--status', '--json', sim)
            self.assertEqual(code, run.EXIT_OK, err)
            self.assertEqual(json.loads(out)['outcome'], 'running')
            code, _, err = cli('--no-gui', xml)   # a second run there
            self.assertEqual(code, run.EXIT_USAGE)
            self.assertIn('a run is going on in', err)
            code, out, err = cli('--send', 'end-criteria -3', '--json', sim)
            self.assertEqual(code, run.EXIT_OK, err)
            self.assertNotEqual(json.loads(out).get('rec'), 'error', out)   # ack, or no answer yet
            code, out, err = cli('--attach', '--no-gui', '--json', sim)
            self.assertEqual(code, run.EXIT_OK, err)
            recs = [json.loads(line) for line in out.splitlines()]
            self.assertEqual(recs[-1]['rec'], 'exit')
            self.assertEqual([r['reason'] for r in recs if r['rec'] == 'end'], ['end_criteria'])
            code, out, err = cli('--status', sim)
            self.assertEqual(code, run.EXIT_OK, err)
            self.assertIn('end criteria reached', out)
            code, _, err = cli('--send', 'stop', sim)
            self.assertEqual(code, run.EXIT_USAGE)
            self.assertIn('has ended', err)
            code, _, err = cli('--send', 'halt', sim)
            self.assertEqual(code, run.EXIT_USAGE)
            self.assertIn('valid: stop, kill, dump-fd', err)
            code, _, err = cli('--status', os.path.join(self.dir, 'nothing'))
            self.assertEqual(code, run.EXIT_USAGE)
            self.assertIn('no run in', err)
        finally:
            if run.LiveRun(sim) is not None:
                _Append(sim, run.COMMAND_FILE, 'kill')
                deadline = time.time() + 30
                while run.LiveRun(sim) is not None and time.time() < deadline:
                    time.sleep(0.2)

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
        # in the time loop: the fields follow openEMS, edits become commands on Apply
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
        self.assertFalse(panel.apply_btn.isEnabled())
        panel.crit_spin.setValue(-40.0)
        panel.max_spin.setValue(5000)
        self.assertEqual(rc.sent, [])
        self.assertEqual(panel.Pending(), {'crit': -40.0, 'max': 5000})
        self.assertTrue(panel.apply_btn.isEnabled() and panel.max_spin.font().bold())
        self.assertTrue(panel.plot.new_crit.get_visible() and panel.plot.new_max.get_visible())
        # a record meanwhile keeps the edits
        rc.lines = _Lines(dict(rec='ack', cmd='status', value=None))
        panel._Tick()
        self.assertEqual((panel.crit_spin.value(), panel.max_spin.value()), (-40.0, 5000))
        panel.apply_btn.click()
        self.assertEqual(rc.sent, ['end-criteria -40.0', 'max-timesteps 5000'])
        self.assertFalse(panel.apply_btn.isEnabled() or panel.max_spin.font().bold())
        # openEMS confirms: the fields stay, nothing pending
        rc.lines = _Lines(dict(rec='ack', cmd='end-criteria', value=-40.0),
                          dict(rec='ack', cmd='max-timesteps', value=5000))
        panel._Tick()
        self.assertEqual(panel.Pending(), {})
        self.assertFalse(panel.plot.new_crit.get_visible())
        panel.crit_none.setChecked(True)
        panel.apply_btn.click()
        # the line dragged in the plot is an edit too; Revert drops it
        rc.lines = _Lines(dict(rec='ack', cmd='end-criteria', value=None))
        panel._Tick()
        panel.plot.endCriteriaDragged.emit(-30.0)
        self.assertEqual(panel.Pending(), {'crit': -30.0})
        self.assertFalse(panel.crit_none.isChecked())
        panel.revert_btn.click()
        self.assertEqual(panel.Pending(), {})
        self.assertTrue(panel.crit_none.isChecked())
        rc.lines = _Lines(dict(rec='ack', cmd='end-criteria', value=-50.0),
                          dict(rec='ack', cmd='max-timesteps', value=1000))
        panel._Tick()
        panel.dump_btn.click()
        panel.stop_btn.click()
        self.assertEqual(rc.sent, ['end-criteria -40.0', 'max-timesteps 5000', 'end-criteria none',
                                   'dump-fd', 'stop'])
        del rc.sent[:]
        # a decay that runs out before the end criteria: offered to raise the max., once
        # half of them are done (an estimate before is rough)
        def decay(*steps):
            rc.lines = _Lines(*[dict(rec='progress', t=1.0, ts=ts, ts_per_s=100.0, max_timesteps=1000,
                                     end_criteria_dB=-50.0, decay_dB=-0.01 * (ts - 100)) for ts in steps])
            panel._Tick()
        decay(*range(200, 451, 50))
        self.assertTrue(panel.rc.state.DecayEstimate()['runs_out'])
        self.assertTrue(panel.runout.isHidden() and panel.raise_max.isHidden())
        decay(*range(500, 901, 100))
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

    @staticmethod
    def _Running(rc):
        rc.lines = _Lines(dict(rec='hello', protocol=1),
                          dict(rec='setup', cells=100, max_timesteps=1000, end_criteria_dB=-50.0,
                               excitation=0, engine='e', threads=2),
                          dict(rec='phase', phase='run'))

    def test_attached(self):
        # a run started elsewhere: commands through its files, closing leaves it running
        from openEMS.Viewer.RunPanel import RunPanel
        sim = tempfile.mkdtemp()
        try:
            _StatusFile(sim, dict(rec='hello', protocol=1, pid=1),
                        dict(rec='setup', cells=100, max_timesteps=1000, end_criteria_dB=-50.0, excitation=0,
                             engine='e', threads=2),
                        dict(rec='phase', phase='run'))
            panel = RunPanel(run.AttachedRun(sim))
            outcomes = []
            panel.finished.connect(outcomes.append)
            panel.Start()
            panel._Tick()
            self.assertTrue(panel.Attached())
            self.assertIn('Watching a run started by pid {}'.format(os.getpid()), panel.message.text())
            self.assertTrue(panel.AskClose())   # no question: it goes on
            self.assertTrue(panel.stop_btn.isEnabled())
            panel.Stop()
            with open(os.path.join(sim, run.COMMAND_FILE)) as f:
                self.assertEqual(f.read(), 'stop\n')
            _Append(sim, run.STATUS_FILE, dict(rec='end', reason='stopped', ts=500, t=1.0),
                    dict(rec='exit', exit_code=0, killed=False, outcome='ok', t=time.time()))
            panel._Tick()
            self.assertEqual(outcomes, ['ok'])
            panel.timer.stop()
        finally:
            shutil.rmtree(sim, ignore_errors=True)

    @staticmethod
    def _End(rc):
        rc.lines = _Lines(dict(rec='end', reason='end_criteria', ts=500, t=1.0, decay_dB=-50.0),
                          dict(rec='phase', phase='done'))
        rc.state.exit_code = 0

    def test_questions_and_keep_open(self):
        from PySide6.QtCore import QTimer, QSettings
        from PySide6.QtWidgets import QApplication
        from openEMS.Viewer.RunPanel import RunWindow
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        for fmt in (QSettings.Format.NativeFormat, QSettings.Format.IniFormat):
            QSettings.setPath(fmt, QSettings.Scope.UserScope, d)

        def end_while_asking(rc):
            QTimer.singleShot(300, lambda: self._End(rc))
            # never hang on a question left open
            QTimer.singleShot(10000, lambda: QApplication.activeModalWidget() and
                              QApplication.activeModalWidget().reject())

        def window(**kw):
            rc = _FakeRun()
            win = RunWindow(rc, **kw)
            closed = []
            win.closed.connect(lambda: closed.append(1))
            win.show()
            win.panel.Start()
            self._Running(rc)
            win.panel._Tick()
            return rc, win, closed

        # Kill? asked while the run ends: the question goes, nothing killed, the window closes at the end
        rc, win, closed = window(close=True)
        self.assertFalse(win.panel.keep_open.isHidden())
        end_while_asking(rc)
        win.panel.AskKill()
        QApplication.processEvents()
        self.assertNotIn('KILL', rc.sent)
        self.assertEqual((closed, win.isVisible()), ([1], False))
        # closing during the run, which ends while asking: the question goes, unanswered,
        # and the window does what it does at the end of a run ...
        rc, win, closed = window()
        self.assertTrue(win.panel.keep_open.isHidden())
        end_while_asking(rc)
        win.close()
        QApplication.processEvents()
        self.assertEqual((closed, win.isVisible(), rc.sent), ([], True, []))
        win.close()   # no question after the run
        self.assertEqual((closed, win.isVisible()), ([1], False))
        # ... closes with it
        rc, win, closed = window(close=True)
        end_while_asking(rc)
        win.close()
        QApplication.processEvents()
        self.assertEqual((closed, win.isVisible(), rc.sent), ([1], False, []))
        # ... or stays with Keep open
        rc, win, closed = window(close=True)
        win.panel.keep_open.setChecked(True)
        end_while_asking(rc)
        win.close()
        QApplication.processEvents()
        self.assertEqual((closed, win.isVisible(), rc.sent), ([], True, []))
        self.assertIsNone(QApplication.activeModalWidget())
        win.close()
        self.assertEqual((closed, win.isVisible()), ([1], False))
        # kept open at the end; closed afterwards without a question
        rc, win, closed = window(close=True)
        win.panel.keep_open.setChecked(True)
        self._End(rc)
        win.panel._Tick()
        QApplication.processEvents()
        self.assertTrue(win.isVisible())
        self.assertIn('Kept open', win.panel.message.text())
        self.assertFalse(win.panel.keep_open.isEnabled())
        win.close()
        self.assertEqual((closed, win.isVisible()), ([1], False))

    def test_tabs_and_probes(self):
        from openEMS.Viewer.RunPanel import RunPanel, _Envelope
        d = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, d, ignore_errors=True)
        rc = _FakeRun()
        rc.sim_path = d
        panel = RunPanel(rc)
        self.assertEqual(panel.Tab(), 'decay')
        panel.SetTab('bogus')   # a stored setting of another version
        self.assertEqual(panel.Tab(), 'decay')
        panel.Start()
        probes = (('port_ut_1', 'voltage'), ('port_it_1', 'current'), ('port_ut_2', 'voltage'))
        rc.lines = _Lines(dict(rec='hello', protocol=1), dict(rec='phase', phase='run'),
                          *[dict(rec='probe', name=n, file=n, quantity=q, columns=[q], interval=1)
                            for n, q in probes],
                          text=['Warning: a primitive is unused'])
        t = np.arange(1, 101) * 2e-11
        for name, q in probes:
            np.savetxt(os.path.join(d, name), np.column_stack([t, np.sin(t * 1e10)]),
                       header='t/s\t' + q, comments='% ')
        panel._Tick()
        self.assertEqual(panel.tabs.tabText(0), 'Output (1 warning)')
        # drawn once shown: the voltages
        panel.SetTab('probes')
        pp = panel.probe_plot
        self.assertEqual([pf.name for pf in pp.Checked()], ['port_ut_1', 'port_ut_2'])
        self.assertEqual([line.get_label() for pf, c, line in pp._lines], ['port_ut_1', 'port_ut_2'])
        self.assertEqual(len(pp._lines[0][2].get_xdata()), 100)
        self.assertEqual(pp._axes[-1].get_xlabel(), 'time (ns)')
        # a current: an axis of its own
        pp.SetChecked({'port_ut_1', 'port_it_1'})
        self.assertEqual([ax.get_ylabel() for ax in pp._axes], ['voltage (V)', 'current (A)'])
        # a run that fails shows its output
        rc.lines = _Lines(dict(rec='error', kind='exception', message='out of memory'))
        rc.state.exit_code = 1
        panel._Tick()
        self.assertEqual(panel.Tab(), 'output')
        panel.deleteLater()
        # narrow, for a dock at the side: icon buttons, the end criteria and max. in a dialog
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QHBoxLayout, QSplitter, QToolButton, QDialogButtonBox
        rc = _FakeRun()
        narrow = RunPanel(rc, narrow=True)
        self.assertIsInstance(RunPanel(_FakeRun()).limits.layout(), QHBoxLayout)   # the window's
        self.assertEqual(narrow.probe_plot.findChild(QSplitter).orientation(), Qt.Orientation.Vertical)
        self.assertLess(narrow.minimumSizeHint().width(), 400)
        for b in (narrow.stop_btn, narrow.kill_btn, narrow.dump_btn, narrow.limits_btn):
            self.assertIsInstance(b, QToolButton)
            self.assertFalse(b.icon().isNull())
        self.assertFalse(narrow.limits_btn.isEnabled())
        narrow.Start()
        self._Running(rc)
        narrow._Tick()
        self.assertTrue(narrow.limits_btn.isEnabled())
        self.assertIn('end criteria -50.0 dB or 1,000 timesteps', narrow.limits_btn.toolTip())
        narrow.limits_btn.click()
        dialog = narrow.limits_dialog
        box = dialog.findChild(QDialogButtonBox)
        self.assertTrue(dialog.isVisible())
        narrow.crit_spin.setValue(-45.0)
        self.assertEqual(rc.sent, [])
        box.button(QDialogButtonBox.StandardButton.Ok).click()
        self.assertEqual((rc.sent, dialog.isVisible()), (['end-criteria -45.0'], False))
        # Cancel drops the edits
        narrow.ShowLimits()
        narrow.max_spin.setValue(3000)
        box.button(QDialogButtonBox.StandardButton.Cancel).click()
        self.assertEqual((rc.sent, dialog.isVisible(), narrow.max_spin.value()), (['end-criteria -45.0'], False, 1000))
        # the line dragged in the plot: the dialog, to apply it
        narrow.plot.endCriteriaDragged.emit(-30.0)
        self.assertTrue(dialog.isVisible())
        self.assertEqual(narrow.Pending(), {'crit': -30.0})
        # the end of the run closes it, the edit dropped
        self._End(rc)
        narrow._Tick()
        self.assertFalse(dialog.isVisible())
        self.assertEqual(rc.sent, ['end-criteria -45.0'])
        # a long signal is drawn as its envelope
        t = np.arange(100000.0)
        y = np.sin(t / 7.0)
        y[54321] = 5.0
        tt, yy = _Envelope(t, y)
        self.assertEqual(len(tt), 4000)
        self.assertTrue(np.all(np.diff(tt) > 0))
        self.assertEqual((yy.max(), yy.min()), (5.0, y.min()))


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
        from PySide6.QtCore import QTimer, QSettings
        from PySide6.QtWidgets import QWidget
        from CSXCAD.Viewer import Viewer, GUI
        from CSXCAD.Viewer.GUI.MainWindow import MainWindow
        from openEMS.Viewer import CLI
        GUI.GetApp()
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
        # as openems-view does it, with a viewer and a window that need no display
        v = Viewer(FDTD.GetCSX(), offscreen=True)
        GUI.ShowGUI(v, block=False, window_class=lambda viewer: MainWindow(viewer, render_widget=QWidget()))
        win = GUI.OpenWindow(v)
        events = []

        def panel():
            dock = getattr(win, 'dock_simulation', None)
            return dock.widget() if dock is not None else None

        def drive():
            p = panel()
            if p is None:
                return
            st = p.rc.state
            items = v.GetItems()
            ef = items.get('results/fields/Ef')
            if st.progress and 'dump' not in events:
                events.append('dump')
                p._DumpFD()
            elif st.fd_dumps and 'snapshot' not in events and ef is not None:
                # a copy is shown during the run, not the file openEMS writes again at the end
                events.append('snapshot')
                self.assertNotEqual(os.path.dirname(ef.source.path), sim)
                v.SetVisible('results/fields/Ef', True)
                p.Stop()
            elif st.Finished() and 'end' not in events and ef is not None \
                    and os.path.dirname(ef.source.path) == sim:   # the results added after the run
                events.append('end')
                self.assertTrue(v.GetVisible('results/fields/Ef'))   # kept from the snapshot
                win.close()

        def never_hang():
            if panel() is not None:
                panel().rc.Kill()
            QTimer.singleShot(1000, win.close)
        timer = QTimer()
        timer.timeout.connect(drive)
        guard = QTimer()
        guard.setSingleShot(True)
        guard.timeout.connect(never_hang)
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            timer.start(50)
            guard.start(60000)
            code = CLI.RunAndShow(v, FDTD, results, sim_dir, args)
            timer.stop()
            guard.stop()
        self.assertEqual(events, ['dump', 'snapshot', 'end'])
        self.assertEqual(code, run.EXIT_OK)
        self.assertIsNone(GUI.OpenWindow(v))

    def test_view_attached(self):
        """ openems-view on a run going on: it follows the run in the dock, and closing the
        window leaves it running; Stop reaches it through its command file. """
        from PySide6.QtCore import QTimer, QSettings
        from PySide6.QtWidgets import QWidget
        from CSXCAD.Viewer import Viewer, GUI
        from CSXCAD.Viewer.GUI.MainWindow import MainWindow
        from openEMS.Viewer import CLI
        GUI.GetApp()
        for fmt in (QSettings.Format.NativeFormat, QSettings.Format.IniFormat):
            QSettings.setPath(fmt, QSettings.Scope.UserScope, self.dir)
        sim = os.path.join(self.dir, 'sim')
        with contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(_Model(nts=RUNNING, end_criteria=0).Run(sim, setup_only=True), 0)
        # the run, started elsewhere: here, polled by a timer as its runner does
        rc = run.RunControl(os.path.join(sim, setup_file.RUN_SETUP), sim, on_text=lambda *a: None)
        rc.Start()
        runner = QTimer()
        runner.timeout.connect(lambda: rc.Poll(0))
        runner.start(50)

        def view(drive):
            FDTD, results, sim_dir = CLI.Load(sim)
            v = Viewer(FDTD.GetCSX(), offscreen=True)
            GUI.ShowGUI(v, block=False, window_class=lambda viewer: MainWindow(viewer, render_widget=QWidget()))
            win = GUI.OpenWindow(v)

            def tick():
                dock = getattr(win, 'dock_simulation', None)
                if dock is not None and dock.widget() is not None:
                    drive(dock.widget(), win)
            timer = QTimer()
            timer.timeout.connect(tick)
            guard = QTimer()
            guard.setSingleShot(True)
            guard.timeout.connect(win.close)
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                timer.start(50)
                guard.start(60000)
                code = CLI.RunAndShow(v, FDTD, results, sim_dir, CLI._Parser().parse_args([sim]),
                                      rc=run.AttachedRun(sim))
                timer.stop()
                guard.stop()
            return code
        try:
            # openems-view itself: no second run there; images with a warning
            err = io.StringIO()
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
                self.assertEqual(CLI.Main([sim, '--run']), 2)
                self.assertEqual(CLI.Main([sim, '--describe', 'json']), 0)
            self.assertIn('a run is going on in', err.getvalue())
            self.assertIn('its results may be incomplete', err.getvalue())
            # closed while it runs: the run goes on
            self.assertEqual(view(lambda panel, win: panel.rc.state.progress and win.close()), 0)
            self.assertTrue(rc.Running())
            # Stop in the dock reaches the run; the dock follows it to its end
            events = []

            def stop(panel, win):
                if panel.rc.state.progress and not events:
                    events.append('stop')
                    panel.Stop()
                elif panel.rc.state.Finished() and events == ['stop']:
                    events.append('end')
                    win.close()
            self.assertEqual(view(stop), run.EXIT_OK)
            self.assertEqual(events, ['stop', 'end'])
            self.assertEqual((rc.state.Outcome(), rc.state.end['reason']), ('ok', 'stopped'))
        finally:
            runner.stop()
            rc.Kill()
            while rc.Poll(0.1):
                pass

    def test_run_in_viewer(self):
        """ Run(viewer=v): the run in a dock of the viewer's window, which stays open for
        the results; closing it during the run asks, Stop closes it once written. """
        from PySide6.QtCore import Qt, QTimer, QSettings
        from PySide6.QtWidgets import QApplication, QWidget, QMessageBox
        from CSXCAD.Viewer import Viewer, GUI
        from CSXCAD.Viewer.GUI.MainWindow import MainWindow
        from openEMS.Viewer.RunPanel import RunPanel
        GUI.GetApp()
        for fmt in (QSettings.Format.NativeFormat, QSettings.Format.IniFormat):
            QSettings.setPath(fmt, QSettings.Scope.UserScope, self.dir)
        fdtd = model = _Model()   # model owns the CSX the viewer shows
        v = Viewer(model.GetCSX(), offscreen=True)
        # the window open already (a render widget that needs no display): the run uses it
        GUI.ShowGUI(v, block=False, window_class=lambda viewer: MainWindow(viewer, render_widget=QWidget()))
        win = GUI.OpenWindow(v)
        sim = os.path.join(self.dir, 'sim')
        quiet = (contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()))
        with quiet[0], quiet[1]:
            self.assertIsNone(fdtd.Run(sim, viewer=v, debug_PEC=True))   # control: 'viewer' with a viewer
        panel = win.dock_simulation.widget()
        # the metal edges of debug_PEC, shown once written, to hide or remove
        self.assertTrue(v.GetVisible('results/debug/PEC_dump.vtp'))
        self.assertIsInstance(panel, RunPanel)
        # at the side, stacked with the info, in front
        self.assertEqual(win.dockWidgetArea(win.dock_simulation), Qt.DockWidgetArea.LeftDockWidgetArea)
        self.assertEqual(win.tabifiedDockWidgets(win.dock_simulation), [win.dock_info])
        self.assertFalse(win.dock_simulation.visibleRegion().isEmpty())
        self.assertTrue(win.dock_info.visibleRegion().isEmpty())
        self.assertEqual(panel.rc.state.Outcome(), 'ok')
        self.assertTrue(win.isVisible())
        self.assertIs(GUI.OpenWindow(v), win)
        # again, long: closed during the run, Stop chosen; the window closes once written
        fdtd = _Model(nts=RUNNING, end_criteria=0)

        def close_when_running():
            p = win.dock_simulation.widget()
            if p is panel or not p.rc.state.progress:
                return QTimer.singleShot(50, close_when_running)
            QTimer.singleShot(100, answer_stop)
            win.close()

        def answer_stop():
            box = QApplication.activeModalWidget()
            if not isinstance(box, QMessageBox):
                return QTimer.singleShot(50, answer_stop)
            next(b for b in box.buttons() if b.text() == 'Stop').click()
        QTimer.singleShot(50, close_when_running)
        import shiboken6
        QTimer.singleShot(60000, lambda w=win: shiboken6.isValid(w) and w.dock_simulation.widget().rc.Kill())   # never hang
        with quiet[0], quiet[1]:
            self.assertIsNone(fdtd.Run(sim, viewer=v))
        second = win.dock_simulation.widget()
        self.assertIsNot(second, panel)
        self.assertEqual(second.rc.state.end['reason'], 'stopped')
        QApplication.processEvents()
        self.assertFalse(shiboken6.isValid(win) and win.isVisible())   # closed, and freed
        self.assertIsNone(GUI.OpenWindow(v))
        # a window opened again: the dock stacked with the info as the layout saved it
        GUI.ShowGUI(v, block=False, window_class=lambda viewer: MainWindow(viewer, render_widget=QWidget()))
        win = GUI.OpenWindow(v)
        with quiet[0], quiet[1]:
            self.assertIsNone(_Model().Run(sim, viewer=v))
        self.assertEqual(win.tabifiedDockWidgets(win.dock_simulation), [win.dock_info])
        self.assertFalse(win.dock_simulation.visibleRegion().isEmpty())
        # killed in the dock: the window stays, with the output, until closed; then Run() raises
        seen = []

        def kill_when_running():
            p = win.dock_simulation.widget()
            if p.rc.state.Finished() or not p.rc.state.progress:
                return QTimer.singleShot(50, kill_when_running)
            p.Kill()
            QTimer.singleShot(500, look_then_close)

        def look_then_close():
            seen.append((win.isVisible(), win.dock_simulation.widget().message.text()))
            win.close()
        QTimer.singleShot(50, kill_when_running)
        with quiet[0], quiet[1], self.assertRaisesRegex(RuntimeError, 'killed'):
            _Model(nts=RUNNING, end_criteria=0).Run(sim, viewer=v)
        self.assertTrue(seen[0][0])
        self.assertIn('ends when this window is closed', seen[0][1])
        self.assertFalse(shiboken6.isValid(win) and win.isVisible())
        # control='window' with a viewer: a window of its own; the metal edges go to the viewer after it
        v.RemoveItem('results/debug/PEC_dump.vtp')
        shown = []
        from openEMS.Viewer import RunPanel as RP
        real = RP.RunWindowed
        RP.RunWindowed = lambda rc, **kw: (shown.append('window'), real(rc, **kw))[1]
        try:
            with quiet[0], quiet[1]:
                self.assertIsNone(_Model().Run(sim, control='window', viewer=v, debug_PEC=True))
                self.assertIsNone(_Model().Run(sim, control='viewer'))   # no viewer: its own window
        finally:
            RP.RunWindowed = real
        self.assertEqual(shown, ['window', 'window'])
        self.assertIn('results/debug/PEC_dump.vtp', v.GetItems())

    def test_dock_place(self):
        """ The dock of a run in a viewer window: stacked with the info, wherever a layout
        saved before it has that; where the user put it, the next time. """
        from PySide6.QtCore import Qt, QSettings
        from PySide6.QtWidgets import QWidget
        from CSXCAD.Viewer import Viewer
        from CSXCAD.Viewer.GUI import GetApp
        from CSXCAD.Viewer.GUI.MainWindow import MainWindow
        from openEMS.Viewer.RunPanel import RunPanel, _AddSideDock
        app = GetApp()
        for fmt in (QSettings.Format.NativeFormat, QSettings.Format.IniFormat):
            QSettings.setPath(fmt, QSettings.Scope.UserScope, self.dir)
        fdtd = _Model()   # owns the CSX
        csx = fdtd.GetCSX()
        rc = run.RunControl(os.path.join(self.dir, 'model.xml'))
        rc.state.exit_code = 0   # not running: closes without asking

        def window(dock=True):
            w = MainWindow(Viewer(csx, offscreen=True), render_widget=QWidget())
            w.resize(1200, 900)
            w.show()
            app.processEvents()
            if dock:
                _AddSideDock(w, RunPanel(rc, w, narrow=True))
                app.processEvents()
            return w

        # the layout saved before the dock, the info moved above the structure
        w = window(dock=False)
        w.splitDockWidget(w.dock_info, w.dock_tree, Qt.Orientation.Vertical)
        w.close()
        w = window()
        self.assertEqual(w.tabifiedDockWidgets(w.dock_simulation), [w.dock_info])
        self.assertLess(w.dock_simulation.geometry().top(), w.dock_tree.geometry().top())   # where the info is
        self.assertFalse(w.dock_simulation.visibleRegion().isEmpty())
        w.close()
        w = window()   # stacked again, as saved
        self.assertEqual(w.tabifiedDockWidgets(w.dock_simulation), [w.dock_info])
        # moved to the right by the user: there again
        w.addDockWidget(Qt.DockWidgetArea.RightDockWidgetArea, w.dock_simulation)
        w.close()
        w = window()
        self.assertEqual(w.dockWidgetArea(w.dock_simulation), Qt.DockWidgetArea.RightDockWidgetArea)
        self.assertTrue(w.dock_simulation.isVisible())
        w.close()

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

    def test_busy(self):
        # a run going on in the simulation path: Run() and its cleanup keep away
        sim = os.path.join(self.dir, 'sim')
        _StatusFile(sim)
        fdtd = _Model()
        for kw in ({}, {'cleanup': True}, {'control': 'process'}):
            with self.assertRaisesRegex(RuntimeError, 'a run is going on in'):
                fdtd.Run(sim, **kw)
        self.assertEqual(os.listdir(sim), [run.STATUS_FILE])

    def test_unknown_control(self):
        fdtd = _Model()
        sim = os.path.join(self.dir, 'never')
        with self.assertRaisesRegex(ValueError, "control: unknown run control 'gui'; valid: 'viewer', 'window'"):
            fdtd.Run(sim, control='gui')
        self.assertFalse(os.path.exists(sim))


if __name__ == '__main__':
    unittest.main()
