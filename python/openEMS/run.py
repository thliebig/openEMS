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
Run a simulation in a child process, watch and control it: ``openems-run``.

openEMS started with ``--stdio-control`` writes status records on stdout,
each a line ``@openEMS {json}`` between its normal output, and takes commands
from stdin (``stop``, ``dump-fd``, ``end-criteria <dB>|none``,
``max-timesteps <n>``, ``status``). :class:`RunState` reads that output,
:class:`RunControl` starts the child process and sends the commands. Both are
free of Qt; the window of ``openems-run`` (:mod:`openEMS.Viewer.RunPanel`)
builds on them, and so does ``Run(control='process'|'window')``.
"""

import argparse
import json
import os
import queue
import signal
import subprocess
import sys
import threading
import time

import numpy as np

#: The start of a status record line
MARKER = '@openEMS '
#: The protocol version this module speaks
PROTOCOL = 1
#: The commands of the protocol
COMMANDS = ('stop', 'dump-fd', 'end-criteria <dB>|none', 'max-timesteps <n>', 'status')

#: Exit status of openems-run: the time loop ended, the results are written
EXIT_OK = 0
#: Exit status of openems-run: openEMS failed (setup, run or crash)
EXIT_ERROR = 1
#: Exit status of openems-run: wrong arguments
EXIT_USAGE = 2
#: Exit status of openems-run: killed by the user
EXIT_KILLED = 3

#: The most timesteps openEMS runs (it counts them as int)
MAX_TIMESTEPS = 2**31 - 1

#: The values of ``Run(control=...)`` and ``OPENEMS_RUN_CONTROL``
CONTROL_MODES = ('viewer', 'window', 'process', 'none')
#: The environment variable for the default of ``Run(control=...)``
CONTROL_ENV = 'OPENEMS_RUN_CONTROL'

# phases before the time loop: stopping there is a kill, nothing is written yet
_SETUP_PHASES = (None, 'start', 'read', 'setup')


def ControlMode(control):
    """ ControlMode(control)

    The run control asked for: ``'viewer'``, ``'window'``, ``'process'`` or
    None (in this process, as without run control). None and an empty string
    take the environment variable ``OPENEMS_RUN_CONTROL``; ``False`` and
    ``'none'`` run in this process whatever it says.
    """
    if control is False:
        return None
    where = 'control'
    if control is None or control == '':
        control = os.environ.get(CONTROL_ENV, '')
        where = CONTROL_ENV
        if control == '':
            return None
    if not isinstance(control, str) or control.lower() not in CONTROL_MODES:
        raise ValueError('{}: unknown run control {!r}; valid: {}'.format(
            where, control, ', '.join(repr(m) for m in CONTROL_MODES)))
    control = control.lower()
    return None if control == 'none' else control


def ShownMode(mode, viewer=None):
    """ ShownMode(mode, viewer=None)

    Where a run with the run control `mode` (see :func:`ControlMode`) can
    show, with the :class:`CSXCAD.Viewer.Viewer` `viewer`: ``'viewer'``
    without a viewer or its GUI runs as ``'window'``; ``'window'`` without
    PySide6 and a display, or with ``CSXCAD_VIEWER_OUTPUT`` set (images
    instead of windows, as the viewer does), as ``'process'``. Warns when a
    run asked for a window shows in the console or another window.
    """
    import warnings
    output_mode = bool(os.environ.get('CSXCAD_VIEWER_OUTPUT'))
    if mode == 'viewer':
        problem = 'no viewer given' if viewer is None else ViewerGUIProblem(viewer)
        if problem:
            if viewer is not None and not output_mode:
                warnings.warn('Run: the run shows in a window of its own, not in the viewer: ' + problem)
            mode = 'window'
    if mode == 'window' and output_mode:
        mode = 'process'
    elif mode == 'window' and not HaveDisplay():
        warnings.warn("Run: no window without PySide6 and a display, running with control='process'")
        mode = 'process'
    return mode


def OptionsToArgs(options):
    """ OptionsToArgs(options)

    The openEMS command line options for the keyword options of
    :meth:`openEMS.openEMS.Run`, e.g. ``{'engine': 'gpu', 'debug_PEC': True}``
    gives ``['--engine=gpu', '--debug-PEC']``. ``False`` leaves an option out,
    as ``Run()`` does.
    """
    args = []
    for key, val in options.items():
        key = key.replace('_', '-')
        if key.lower() not in ('verbose', 'numthreads', 'gpu-device'):
            if val is True or (val == 1 and not isinstance(val, str)):
                val = True
            elif val is False or (val == 0 and not isinstance(val, str)):
                val = False
        if val is False:
            continue
        args.append('--' + key if val is True else '--{}={}'.format(key, val))
    return args


def ArgsToOptions(args):
    """ ArgsToOptions(args)

    The reverse of :func:`OptionsToArgs`, for the child process:
    ``['--engine=gpu', '-vv']`` gives ``{'engine': 'gpu', 'verbose': 2}``.
    """
    options = {}
    for arg in args:
        if arg in ('-v', '-vv', '-vvv'):
            options['verbose'] = len(arg) - 1
            continue
        if not arg.startswith('--'):
            raise ValueError('not an openEMS option: {!r} (they start with --)'.format(arg))
        key, eq, val = arg[2:].partition('=')
        options[key] = val if eq else True
    return options


def SetupXML(path):
    """ SetupXML(path)

    The XML file of a simulation: `path` itself, or the
    ``openEMS_setup.xml`` that ``Run()`` writes into a simulation path.
    """
    from openEMS import setup_file
    if os.path.isdir(path):
        xml = os.path.join(path, setup_file.RUN_SETUP)
        if not os.path.isfile(xml):
            raise FileNotFoundError('{}: no {} in it (Run() writes it); give the XML file written by '
                                    'Write2XML or WriteOpenEMS'.format(path, setup_file.RUN_SETUP))
        return os.path.abspath(xml)
    if not os.path.isfile(path):
        raise FileNotFoundError('{}: no such file or directory'.format(path))
    return os.path.abspath(path)


def CleanupForRun(sim_path, xml):
    """ CleanupForRun(sim_path, xml)

    Remove the known openEMS output files from `sim_path` before running
    `xml` there (``--cleanup``), but not the setup to run nor the results
    stored with it, see :func:`openEMS.utilities.CleanupSimPath`.
    """
    from openEMS import setup_file, utilities
    utilities.CleanupSimPath(sim_path, keep=setup_file.SetupFiles(xml))


def FormatSeconds(sec):
    """ A duration as "1h02m", "3m05s" or "12.3s". """
    if sec is None or not np.isfinite(sec):
        return '-'
    sec = max(0.0, float(sec))
    if sec < 60:
        return '{:.1f}s'.format(sec)
    sec = int(round(sec))
    if sec < 3600:
        return '{}m{:02d}s'.format(sec // 60, sec % 60)
    return '{}h{:02d}m'.format(sec // 3600, (sec % 3600) // 60)


class RunState:
    """ RunState()

    The state of a run, read from the output of openEMS with
    ``--stdio-control``: :meth:`Feed` takes one line at a time and separates
    the status records from the console text.
    """
    def __init__(self):
        self.phase = None          # read, setup, run, postprocess, done
        self.hello = None
        self.setup = None          # the setup record
        self.progress = None       # the last progress record
        self.end = None            # the end record
        self.errors = []           # error records, also of commands
        self.acks = []             # ack records
        self.fd_dumps = []         # timesteps of the FD dumps written on request
        self.probes = []           # probe records: the time domain probe files of the run
        self.decay = []            # (ts, decay_dB) of every energy estimate
        self.steady_state = []     # (ts, dB) with the steady state detection
        self.max_timesteps = None
        self.end_criteria_dB = None
        self.exit_code = None      # of the process, once it ended
        self.killed = False
        self.started = None        # time.time() of the start
        self.finished = None       # time.time() of the exit
        self.stderr_tail = []      # the last lines on stderr, for an error message
        self.setup_only = False

    def Feed(self, line, stream='stdout'):
        """ Feed(line, stream='stdout')

        Take one line of output: a status record (on stdout) returns
        ``('record', dict)``, anything else ``('text', line)``. A line that
        looks like a record but cannot be read stays text.
        """
        line = line.rstrip('\r\n')
        if stream == 'stdout' and line.startswith(MARKER):
            try:
                rec = json.loads(line[len(MARKER):])
            except ValueError:
                rec = None
            if isinstance(rec, dict) and 'rec' in rec:
                self.Apply(rec)
                return 'record', rec
        if stream == 'stderr' and line.strip():
            self.stderr_tail = (self.stderr_tail + [line])[-20:]
        return 'text', line

    def Apply(self, rec):
        """ Apply one status record. """
        kind = rec.get('rec')
        if kind == 'hello':
            self.hello = rec
            self.phase = 'start'
        elif kind == 'phase':
            self.phase = rec.get('phase')
        elif kind == 'setup':
            self.setup = rec
            self.max_timesteps = rec.get('max_timesteps')
            self.end_criteria_dB = rec.get('end_criteria_dB')
        elif kind == 'progress':
            self.progress = rec
            self.max_timesteps = rec.get('max_timesteps', self.max_timesteps)
            self.end_criteria_dB = rec.get('end_criteria_dB', self.end_criteria_dB)
            if rec.get('decay'):   # every energy estimate since the last record
                for ts, dB in rec['decay']:
                    self._AddDecay(ts, dB)
            elif rec.get('decay_dB') is not None:   # an openEMS without them: the last one
                self._AddDecay(rec['ts'], rec['decay_dB'])
            if rec.get('steady_state_dB') is not None:
                self.steady_state.append((rec['ts'], rec['steady_state_dB']))
        elif kind == 'end':
            self.end = rec
            if rec.get('reason') == 'setup_only':
                self.setup_only = True
            if rec.get('decay_dB') is not None and rec.get('ts') is not None:
                self._AddDecay(rec['ts'], rec['decay_dB'])
            self.max_timesteps = rec.get('max_timesteps', self.max_timesteps)
            self.end_criteria_dB = rec.get('end_criteria_dB', self.end_criteria_dB)
        elif kind == 'error':
            self.errors.append(rec)
        elif kind == 'ack':
            self.acks.append(rec)
            if rec.get('cmd') == 'end-criteria':
                self.end_criteria_dB = rec.get('value')
            elif rec.get('cmd') == 'max-timesteps':
                self.max_timesteps = rec.get('value')
        elif kind == 'fd_dump':
            self.fd_dumps.append(rec.get('ts'))
        elif kind == 'probe':
            self.probes.append(rec)

    def _AddDecay(self, ts, dB):
        if not self.decay or ts > self.decay[-1][0]:
            self.decay.append((int(ts), dB))

    # -- results
    def Finished(self):
        """ Whether the process has ended. """
        return self.exit_code is not None or self.killed

    def RunError(self):
        """ The error that ended the run (an error record that is not about a
        command), or None. """
        for err in self.errors:
            if err.get('kind') != 'command':
                return err
        return None

    def Outcome(self):
        """ Outcome()

        How the run ended: ``'running'``, ``'ok'`` (the time loop ended or the
        setup only was asked for; the results are written), ``'killed'`` or
        ``'error'``.
        """
        if not self.Finished():
            return 'running'
        if self.killed:
            return 'killed'
        err = self.RunError()
        if err is None and (self.end or {}).get('reason') == 'setup_only':
            return 'ok'   # the binary with --no-simulation ends with exit status 1
        if err is not None or self.exit_code != 0:
            return 'error'
        if self.end is not None or self.setup_only:
            return 'ok'
        return 'error'

    def ErrorMessage(self):
        """ What went wrong, for an outcome ``'error'``: the error record, or
        the exit status and the last lines on stderr. """
        err = self.RunError()
        if err is not None:
            msg = err.get('message', 'error')
            if err.get('kind') == 'setup':
                msg = 'setup failed with error code {}: {}'.format(err.get('code'), msg)
        elif self.exit_code is not None and self.exit_code != 0:
            msg = 'the simulation process ended with exit status {}'.format(self.exit_code)
        else:
            msg = 'the simulation process ended without finishing the run'
        if self.stderr_tail and (err is None or err.get('kind') == 'setup'):
            msg += '\n' + '\n'.join(self.stderr_tail[-5:])
        return msg

    def EndText(self):
        """ One line on how the run ended. """
        outcome = self.Outcome()
        if outcome == 'killed':
            return 'killed, the results are incomplete'
        if outcome == 'error':
            return 'failed: ' + self.ErrorMessage().splitlines()[0]
        if outcome == 'running':
            return 'running'
        if self.setup_only and self.end is None:
            return 'setup only, done'
        end = self.end or {}
        reason = {'end_criteria': 'end criteria reached', 'max_timesteps': 'max. number of timesteps reached',
                  'stopped': 'stopped', 'setup_only': 'setup only, done'}.get(end.get('reason'), end.get('reason'))
        text = '{} after {} timesteps'.format(reason, end.get('ts'))
        dB = end.get('decay_dB', end.get('steady_state_dB'))
        if dB is not None:
            text += ' ({:.1f} dB)'.format(dB)
        if end.get('t') is not None:
            text += ' in ' + FormatSeconds(end['t'])
        return text

    # -- estimates
    def Remaining(self):
        """ Seconds until the max. number of timesteps at the current speed,
        or None. """
        p = self.progress
        if not p or not self.max_timesteps or not p.get('ts_per_s'):
            return None
        return max(0, self.max_timesteps - p['ts']) / p['ts_per_s']

    def DecayEstimate(self):
        """ DecayEstimate()

        When the energy decay reaches the end criteria, extrapolated in a
        straight line (in dB) from the second half of its curve after its
        maximum: a dict with ``ts`` (the timestep it is reached at), ``seconds``
        (from now, at the current speed), ``runs_out`` (True if that is
        beyond the max. number of timesteps) and ``stalled`` (the decay has
        come to a halt: it would need more timesteps than openEMS can run, ``ts``
        and ``seconds`` are None). None without enough points, a decay that
        does not fall at all, or no end criteria.
        """
        if self.end_criteria_dB is None or len(self.decay) < 6:
            return None
        ts = np.array([d[0] for d in self.decay], float)
        dB = np.array([d[1] for d in self.decay], float)
        peak = int(np.argmax(dB))
        ts, dB = ts[peak:], dB[peak:]
        if len(ts) < 6:
            return None
        half = ts >= ts[0] + 0.5 * (ts[-1] - ts[0])
        if np.count_nonzero(half) < 3:
            return None
        slope, offset = np.polyfit(ts[half], dB[half], 1)
        if slope >= 0:
            return None
        if dB[-1] <= self.end_criteria_dB:
            at = ts[-1]
        else:
            at = (self.end_criteria_dB - offset) / slope
        at = max(at, ts[-1])
        if at > MAX_TIMESTEPS:
            return dict(ts=None, seconds=None, runs_out=True, stalled=True)
        speed = (self.progress or {}).get('ts_per_s')
        now = (self.progress or {}).get('ts', ts[-1])
        return dict(ts=int(np.ceil(at - 1e-6)),   # not one more for a rounding error
                    seconds=(at - now) / speed if speed else None,
                    runs_out=bool(self.max_timesteps is not None and at > self.max_timesteps),
                    stalled=False)

    def Status(self):
        """ Status()

        The state as plain data: phase, timestep, speeds, decay, end and
        errors, for scripts and agents.
        """
        p = self.progress or {}
        status = dict(phase=self.phase, outcome=self.Outcome(),
                      ts=p.get('ts'), t=p.get('t'),
                      ts_per_s=p.get('ts_per_s'), mcells_per_s=p.get('mcells_per_s'),
                      max_timesteps=self.max_timesteps, end_criteria_dB=self.end_criteria_dB,
                      decay_dB=self.decay[-1][1] if self.decay else None,
                      steady_state_dB=self.steady_state[-1][1] if self.steady_state else None,
                      remaining_s=self.Remaining(), estimate=self.DecayEstimate(),
                      setup=self.setup, end=self.end, errors=list(self.errors),
                      fd_dumps=list(self.fd_dumps), exit_code=self.exit_code, killed=self.killed,
                      probes=[p.get('name') for p in self.probes])
        if status['outcome'] == 'error':
            status['error'] = self.ErrorMessage()
        return status


class ProbeFile:
    """ ProbeFile(rec, sim_path)

    A time domain probe file of a run, read while openEMS writes it: `rec`
    is its ``probe`` record, sent once the file is opened for the run.
    :meth:`Read` takes the samples added since the last call into ``t`` (in
    s) and ``values`` (a column per entry of ``columns``), numpy arrays.

    Examples
    --------

    >>> probes = [ProbeFile(rec, rc.sim_path) for rec in rc.state.probes]
    >>> probes[0].Read()
    True
    >>> probes[0].name, probes[0].quantity, probes[0].t[-1], probes[0].values[-1, 0]
    ('port_ut_1', 'voltage', 1.2e-09, 0.43)
    """
    def __init__(self, rec, sim_path):
        self.name = rec.get('name')
        #: voltage, current, E-field, H-field or other
        self.quantity = rec.get('quantity') or 'other'
        self.columns = list(rec.get('columns') or ['value'])
        self.path = os.path.join(sim_path, rec.get('file') or self.name)
        self._Reset()

    def _Reset(self):
        self._offset = 0
        self._rest = b''
        self.t = np.zeros(0)
        self.values = np.zeros((0, len(self.columns)))

    def Read(self):
        """ Read the lines added to the file; True if there were new samples. """
        try:
            with open(self.path, 'rb') as f:
                if os.fstat(f.fileno()).st_size < self._offset:
                    self._Reset()   # written anew
                f.seek(self._offset)
                data = f.read()
        except OSError:
            return False
        self._offset += len(data)
        data = self._rest + data
        end = data.rfind(b'\n') + 1   # a line still being written waits for the next call
        self._rest = data[end:]
        width = 1 + len(self.columns)
        rows = []
        for line in data[:end].decode('ascii', 'replace').splitlines():
            if not line.strip() or line.startswith('%'):
                continue
            try:
                row = [float(v) for v in line.split()]
            except ValueError:
                continue
            if len(row) == width:
                rows.append(row)
        if not rows:
            return False
        rows = np.array(rows)
        self.t = np.concatenate([self.t, rows[:, 0]])
        self.values = np.concatenate([self.values, rows[:, 1:]])
        return True


def ChildCommand(xml, sim_path, args=(), openems=None, setup_only=False):
    """ ChildCommand(xml, sim_path, args=(), openems=None, setup_only=False)

    ``(command, cwd)`` of the child process: the Python bindings of this
    installation, or the openEMS binary `openems`, with ``--stdio-control``
    and the openEMS options `args`.
    """
    args = [a for a in args if a != '--stdio-control']
    if openems:
        if setup_only:
            args = args + ['--no-simulation']
        return [openems, xml, '--stdio-control'] + args, sim_path
    cmd = [sys.executable, '-u', '-m', 'openEMS._run_child', '--sim-path', sim_path]
    if setup_only:
        cmd.append('--setup-only')
    # not in sim_path: python -m puts its working directory first on sys.path
    # (a stray file there must not shadow a module); the parent of the
    # package is on sys.path anyway
    import openEMS
    cwd = os.path.dirname(os.path.dirname(os.path.abspath(openEMS.__file__)))
    return cmd + [xml, '--'] + list(args), cwd


class RunControl:
    """ RunControl(xml, sim_path=None, args=(), openems=None, setup_only=False, on_text=None, on_record=None)

    Run the simulation of the XML file `xml` in a child process and control
    it. `sim_path` is where it runs (default: the directory of the XML),
    `args` are openEMS command line options such as ``['--engine=gpu']``.
    The child is the Python bindings of this installation, or the openEMS
    binary `openems`.

    :meth:`Poll` (or :meth:`Wait`) reads the output in the calling thread:
    `on_text(line, stream)` gets the console text, `on_record(rec)` each
    status record. The commands can be sent from any thread.

    Examples
    --------

    >>> rc = RunControl('/tmp/sim/model.xml', args=['--engine=cpu'])
    >>> rc.Start()
    >>> rc.Wait(on_progress=lambda status: print(status['ts']))
    >>> rc.state.Outcome()
    'ok'
    """
    def __init__(self, xml, sim_path=None, args=(), openems=None, setup_only=False,
                 on_text=None, on_record=None):
        self.xml = os.path.abspath(xml)
        self.sim_path = os.path.abspath(sim_path or os.path.dirname(self.xml))
        self.args = list(args)
        self.openems = openems
        self.setup_only = setup_only
        self.on_text = on_text
        self.on_record = on_record
        self.state = RunState()
        self.state.setup_only = setup_only
        self._proc = None
        self._queue = queue.Queue()
        self._readers = []
        self._send_lock = threading.Lock()
        self._fd_pending = False
        self._probe_files = []

    def Command(self):
        """ The command line of the child process. """
        return ChildCommand(self.xml, self.sim_path, self.args, self.openems, self.setup_only)[0]

    def Start(self):
        """ Start the child process. """
        cmd, cwd = ChildCommand(self.xml, self.sim_path, self.args, self.openems, self.setup_only)
        env = dict(os.environ)
        env['PYTHONUNBUFFERED'] = '1'
        kw = {}
        if os.name == 'nt':
            # Ctrl-C in the console reaches the runner only, which stops the child
            kw['creationflags'] = subprocess.CREATE_NEW_PROCESS_GROUP
        else:
            kw['start_new_session'] = True
        if not os.path.isdir(self.sim_path):
            os.makedirs(self.sim_path)
        self.state.started = time.time()
        self._proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdin=subprocess.PIPE,
                                      stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                      universal_newlines=True, encoding='utf-8', errors='replace',
                                      bufsize=1, **kw)
        for stream in ('stdout', 'stderr'):
            t = threading.Thread(target=self._Read, args=(stream,), daemon=True)
            t.start()
            self._readers.append(t)

    def _Read(self, stream):
        pipe = getattr(self._proc, stream)
        for line in iter(pipe.readline, ''):
            self._queue.put((stream, line))
        self._queue.put((stream, None))

    def Poll(self, timeout=0.0):
        """ Poll(timeout=0.0)

        Handle the output that arrived, waiting up to `timeout` seconds for
        the first line; True while the process runs or output is pending.
        """
        if self._proc is None:
            return False
        try:
            item = self._queue.get(timeout=timeout) if timeout else self._queue.get_nowait()
        except queue.Empty:
            item = None
        while item is not None:
            self._Handle(*item)
            try:
                item = self._queue.get_nowait()
            except queue.Empty:
                item = None
        if self.state.exit_code is None and not any(t.is_alive() for t in self._readers) \
                and self._queue.empty():
            self.state.exit_code = self._proc.wait()
            self.state.finished = time.time()
            self._fd_pending = False
            with self._send_lock:
                for pipe in (self._proc.stdin, self._proc.stdout, self._proc.stderr):
                    try:
                        pipe.close()
                    except (OSError, ValueError):
                        pass
            return False
        return self.state.exit_code is None

    def _Handle(self, stream, line):
        if line is None:
            return
        kind, val = self.state.Feed(line, stream)
        if kind == 'record':
            if val.get('rec') == 'fd_dump':
                self._fd_pending = False
            if self.on_record:
                self.on_record(val)
        elif self.on_text:
            self.on_text(val, stream)

    def Wait(self, on_progress=None, interval=0.1, interruptible=True, timeout=None):
        """ Wait(on_progress=None, interval=0.1, interruptible=True, timeout=None)

        Handle the output until the process ends; `on_progress(status)` is
        called with :meth:`GetStatus` after each new progress record. With
        `interruptible`, Ctrl-C stops the run, a second Ctrl-C kills it. After
        `timeout` seconds the run is killed. Returns the :class:`RunState`.
        """
        last = None
        interrupts = 0
        deadline = None if timeout is None else time.time() + timeout
        while True:
            try:
                if deadline is not None and time.time() > deadline and self.Running():
                    self.Kill()
                running = self.Poll(interval)
                if on_progress and self.state.progress is not last:
                    last = self.state.progress
                    on_progress(self.GetStatus())
                if not running:
                    return self.state
            except KeyboardInterrupt:
                if not interruptible:
                    raise
                interrupts += 1
                if interrupts == 1 and self.state.phase not in _SETUP_PHASES:
                    sys.stderr.write('\nStopping the simulation, the results are written; '
                                     'Ctrl-C again kills it\n')
                    self.Stop()
                else:
                    sys.stderr.write('\nKilling the simulation\n')
                    self.Kill()

    def Running(self):
        """ Whether the child process runs. """
        return self._proc is not None and self.state.exit_code is None and not self.state.killed \
            and self._proc.poll() is None

    def Send(self, command):
        """ Send(command)

        Send a command line, e.g. ``'end-criteria -40'``; False if the
        process does not take any more.
        """
        if self._proc is None or self._proc.stdin is None:
            return False
        with self._send_lock:
            try:
                self._proc.stdin.write(command.strip() + '\n')
                self._proc.stdin.flush()
                return True
            except (OSError, ValueError):
                return False

    def Stop(self):
        """ Stop()

        End the run with its results written. Before the time loop there is
        nothing to write: then it is a kill.
        """
        if self.state.phase in _SETUP_PHASES:
            self.Kill()
        else:
            self.Send('stop')

    def Kill(self):
        """ End the process at once; the results are incomplete. """
        if self._proc is not None and self._proc.poll() is None:
            self.state.killed = True
            self._proc.kill()

    def DumpFD(self):
        """ Write the frequency domain dumps with the results so far. """
        self._fd_pending = self.Send('dump-fd')
        return self._fd_pending

    def FDDumpPending(self):
        """ Whether a dump asked for by :meth:`DumpFD` is not written yet. """
        return self._fd_pending

    def SetEndCriteria(self, dB):
        """ SetEndCriteria(dB)

        A new end criteria in dB (below 0), or None to run all timesteps.
        openEMS answers with an ack or an error record.
        """
        return self.Send('end-criteria ' + ('none' if dB is None else repr(float(dB))))

    def SetMaxTimesteps(self, n):
        """ SetMaxTimesteps(n)

        A new max. number of timesteps; openEMS answers with an ack or an
        error record (e.g. not above the current timestep, or above the setup
        with a custom excitation).
        """
        return self.Send('max-timesteps {}'.format(int(n)))

    def RequestStatus(self):
        """ Ask for a progress record now. """
        return self.Send('status')

    def Close(self):
        """ Close stdin: a running simulation stops, with its results written. """
        if self._proc is not None and self._proc.stdin is not None:
            with self._send_lock:
                try:
                    self._proc.stdin.close()
                except OSError:
                    pass

    def Probes(self):
        """ The :class:`ProbeFile` of each time domain probe announced so far,
        the same objects on every call. """
        for rec in self.state.probes[len(self._probe_files):]:
            self._probe_files.append(ProbeFile(rec, self.sim_path))
        return list(self._probe_files)

    def GetStatus(self):
        """ The state as plain data, see :meth:`RunState.Status`. """
        status = self.state.Status()
        status['fd_dump_pending'] = self._fd_pending
        status['sim_path'] = self.sim_path
        status['xml'] = self.xml
        return status


# ----------------------------------------------------------------------
# openems-run

DESCRIPTION = """\
Run an openEMS simulation and watch it: the console output, the progress and
the energy decay, with Stop, Kill and new end criteria or max. timesteps while
it runs. A window if PySide6 and a display are there, else the console."""

EPILOG = """\
openEMS options go after the XML file, e.g.
  openems-run sim/model.xml --engine=gpu --numThreads=8 -v

In the console (and with --json) the lines of stdin go to openEMS as commands:
  {}

exit status: 0 results written (also after Stop), 1 openEMS failed,
2 wrong arguments, 3 killed""".format(', '.join(COMMANDS))


class _Parser(argparse.ArgumentParser):
    def error(self, message):
        self.print_usage(sys.stderr)
        sys.stderr.write('{}: error: {}\n(runner options go before the XML file, openEMS '
                         'options after it; --help lists them)\n'.format(self.prog, message))
        sys.exit(EXIT_USAGE)


def Parser():
    p = _Parser(prog='openems-run', description=DESCRIPTION, epilog=EPILOG,
                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('xml', help='the XML file (Write2XML, WriteOpenEMS), or a simulation path '
                               'with the openEMS_setup.xml of Run()')
    p.add_argument('options', nargs=argparse.REMAINDER, help='openEMS options, e.g. --engine=gpu')
    p.add_argument('--sim-path', metavar='DIR', help='run in DIR (default: the directory of the XML)')
    p.add_argument('--openems', metavar='PATH', help='run the openEMS binary PATH instead of the '
                                                    'Python bindings of this installation')
    p.add_argument('--cleanup', action='store_true',
                   help='remove the known openEMS output files from the simulation path first')
    p.add_argument('--no-gui', action='store_true', help='console only, also with a display')
    p.add_argument('--close', action='store_true', help='close the window when the run ends')
    p.add_argument('--quiet', action='store_true', help='do not pass the openEMS output to the console')
    p.add_argument('--json', action='store_true',
                   help='write the status records as JSON lines instead of the openEMS output')
    p.add_argument('--setup-only', action='store_true', help='only set up the simulation, no time loop')
    return p


def HaveDisplay():
    """ Whether a window can be shown: PySide6 and matplotlib importable, no
    other Qt binding loaded, and on X11 and Wayland systems a display set. """
    if sys.platform.startswith('linux') or 'bsd' in sys.platform:
        if not (os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY')):
            if os.environ.get('QT_QPA_PLATFORM', '') not in ('offscreen', 'minimal'):
                return False
    for other in ('PyQt5', 'PyQt6', 'PySide2'):
        if other in sys.modules:
            return False   # a second Qt binding in one process can crash
    try:
        import PySide6  # noqa: F401
        import matplotlib  # noqa: F401
    except ImportError:
        return False
    return True


def ViewerGUIProblem(viewer=None):
    """ Why the window of the :class:`CSXCAD.Viewer.Viewer` `viewer` cannot
    show a run (no PySide6 or display, in Jupyter), or '' if it can: always
    when its window is open. """
    try:
        from CSXCAD.Viewer import GUI
        from CSXCAD.Viewer.Core import InJupyter
        if viewer is not None and GUI.OpenWindow(viewer) is not None:
            return ''
        ok, reason = GUI.CanUseGUI()
    except (ImportError, AttributeError) as err:   # AttributeError: a CSXCAD without OpenWindow
        return str(err)
    if not ok:
        return reason or 'no GUI'
    if InJupyter():
        return 'the viewer shows images in Jupyter'
    return ''


def ExitStatus(state):
    """ The exit status of openems-run for a finished :class:`RunState`. """
    return {'ok': EXIT_OK, 'killed': EXIT_KILLED}.get(state.Outcome(), EXIT_ERROR)


def ForwardStdin(rc):
    """ ForwardStdin(rc)

    Pass the lines of our stdin to the run `rc` as commands, e.g. ``stop`` or
    ``end-criteria -40`` typed in the console or written by a program. The end
    of our stdin does not stop the run: ``openems-run < /dev/null`` runs to its
    end.
    """
    def forward():
        try:
            for line in sys.stdin:
                if line.strip():
                    rc.Send(line)
        except (OSError, ValueError):
            pass
    threading.Thread(target=forward, daemon=True).start()


def RunConsole(rc, quiet=False, as_json=False, name='openems-run', forward_stdin=False):
    """ RunConsole(rc, quiet=False, as_json=False, name='openems-run', forward_stdin=False)

    Run `rc` (a :class:`RunControl`, not started) in the console: its output
    passed through (or the records as JSON lines), Ctrl-C stops, a second one
    kills; with `forward_stdin` the lines of our stdin go to openEMS as
    commands (:func:`ForwardStdin`). At the end a line "`name`: how it ended"
    on stderr. Returns the exit status.
    """
    def on_text(line, stream):
        if quiet or as_json:
            return
        out = sys.stderr if stream == 'stderr' else sys.stdout
        out.write(line + '\n')
        out.flush()

    def on_record(rec):
        if as_json:
            sys.stdout.write(json.dumps(rec) + '\n')
            sys.stdout.flush()

    rc.on_text = on_text
    rc.on_record = on_record
    rc.Start()
    if forward_stdin:
        ForwardStdin(rc)
    previous = None
    if threading.current_thread() is threading.main_thread():
        # Ctrl-C reaches only us (the child runs in its own process group)
        previous = signal.getsignal(signal.SIGINT)
        signal.signal(signal.SIGINT, signal.default_int_handler)
    try:
        state = rc.Wait()
    finally:
        if previous is not None:
            signal.signal(signal.SIGINT, previous)
    if not as_json:
        sys.stderr.write('{}: {}\n'.format(name, state.EndText()))
    return ExitStatus(state)


def Main(argv=None):
    """ The command line of ``openems-run``; returns the exit status. """
    p = Parser()
    a = p.parse_args(argv)
    options = list(a.options)
    if options and options[0] == '--':
        options = options[1:]
    try:
        ArgsToOptions(options)   # the form only; openEMS checks the names and values
    except ValueError as err:
        p.error(str(err))
    try:
        xml = SetupXML(a.xml)
    except FileNotFoundError as err:
        sys.stderr.write('openems-run: {}\n'.format(err))
        return EXIT_USAGE
    sim_path = os.path.abspath(a.sim_path) if a.sim_path else os.path.dirname(xml)
    if a.cleanup:
        # not the setup to run, nor the results stored with it
        CleanupForRun(sim_path, xml)
    rc = RunControl(xml, sim_path, options, openems=a.openems, setup_only=a.setup_only)
    if not a.no_gui and not a.json and HaveDisplay():
        from openEMS.Viewer.RunPanel import RunWindowed
        return RunWindowed(rc, close=a.close, echo=not a.quiet)
    return RunConsole(rc, quiet=a.quiet, as_json=a.json, forward_stdin=True)


if __name__ == '__main__':
    sys.exit(Main())
