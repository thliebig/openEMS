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

Every such run writes its status records and console output into its
simulation path and takes commands from a file there (:data:`RUN_FILES`), so
that :class:`AttachedRun` follows and controls it from another process:
``openems-run --status``, ``--attach`` and ``--send``, ``openems-view``.
``openems-run --detach`` starts a run in the background this way.
"""

import argparse
import json
import os
import queue
import signal
import socket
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
#: Exit status of openems-run: the run goes on (``--attach`` stopped watching)
EXIT_RUNNING = 4

#: The status file in the simulation path: the runner's record, the status
#: records (progress at most once a second, and every one with an energy
#: estimate) and at the end an ``exit`` record, one JSON object per line
STATUS_FILE = 'openEMS_run.jsonl'
#: The console output of the run in the simulation path
LOG_FILE = 'openEMS_run.log'
#: The command file in the simulation path: lines appended to it go to the
#: run as commands (:data:`FILE_COMMANDS`)
COMMAND_FILE = 'openEMS_run.cmd'
#: The files a run with run control writes into its simulation path
RUN_FILES = (STATUS_FILE, LOG_FILE, COMMAND_FILE)
#: The commands of the command file: those of openEMS, and ``kill`` for the runner
FILE_COMMANDS = ('stop', 'kill', 'dump-fd', 'end-criteria <dB>|none', 'max-timesteps <n>', 'status')
#: A runner that has not touched its status file for this many seconds is gone
STALE_AFTER = 30.0
_HEARTBEAT = 2.0        # s between touches of the status file
_PROGRESS_EVERY = 1.0   # s between progress records in the status file
_COMMAND_POLL = 0.2     # s between looks at the command file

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
            # (without a display: the warning below, it runs in the console)
            if viewer is not None and not output_mode and HaveDisplay():
                warnings.warn('Run: the run shows in a window of its own, not in the viewer: ' + problem)
            mode = 'window'
    if mode == 'window' and output_mode:
        mode = 'process'
    elif mode == 'window' and not HaveDisplay():
        warnings.warn("Run: no window ({}), running with control='process'".format(DisplayProblem()))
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
    return cmd + [xml, '--'] + list(args), _PackageParent()


def _PackageParent():
    """ The directory holding the openEMS package: the working directory of
    a ``python -m openEMS...`` child, not the simulation path, where a stray
    file could shadow a module (``python -m`` puts it first on sys.path). """
    import openEMS
    return os.path.dirname(os.path.dirname(os.path.abspath(openEMS.__file__)))


def _Version():
    try:
        import openEMS
        return openEMS.__version__
    except (ImportError, AttributeError):
        return None


# ----------------------------------------------------------------------
# the files of a run in its simulation path

class _LineReader:
    """ The complete lines appended to a file since the last :meth:`Read`. """
    def __init__(self, path):
        self.path = path
        self.offset = 0
        self._rest = b''

    def Read(self):
        try:
            with open(self.path, 'rb') as f:
                if os.fstat(f.fileno()).st_size < self.offset:
                    self.offset, self._rest = 0, b''   # written anew
                f.seek(self.offset)
                data = f.read()
        except OSError:
            return []
        self.offset += len(data)
        data = self._rest + data
        end = data.rfind(b'\n') + 1   # a line still being written waits
        self._rest = data[end:]
        return data[:end].decode('utf-8', 'replace').splitlines()


class RunFiles:
    """ RunFiles(sim_path)

    The files of a run in `sim_path`, written by its runner
    (:class:`RunControl`): the status records (:data:`STATUS_FILE`), the
    console output (:data:`LOG_FILE`), and the command file
    (:data:`COMMAND_FILE`) that others append commands to. All three start
    empty.
    """
    def __init__(self, sim_path):
        self.status_path, self.log_path, self.command_path = (os.path.join(sim_path, f) for f in RUN_FILES)
        for fn in (self.status_path, self.log_path, self.command_path):
            open(fn, 'w').close()
        # appended to: the log is also the stderr of a runner in the background
        self._status = open(self.status_path, 'a', encoding='utf-8')
        self._log = open(self.log_path, 'a', encoding='utf-8')
        self._commands = _LineReader(self.command_path)
        self._last_progress = None
        self._force_progress = False
        self._beat = time.time()
        self._warned = False

    def Record(self, rec):
        """ Write a status record; of the progress records only one a second
        and those with energy estimates. """
        if rec.get('rec') == 'progress':
            now = time.monotonic()
            news = rec.get('decay') or rec.get('decay_dB') is not None or rec.get('steady_state_dB') is not None
            if not (news or self._force_progress or self._last_progress is None
                    or now - self._last_progress >= _PROGRESS_EVERY):
                return
            self._last_progress = now
            self._force_progress = False
        self._Write(self._status, json.dumps(rec))

    def Text(self, line):
        """ Write a line of the console output. """
        self._Write(self._log, line)

    def ForceProgress(self):
        """ The next progress record goes into the file, e.g. one asked for
        with ``status``. """
        self._force_progress = True

    def _Write(self, f, line):
        if f.closed:
            return
        try:
            f.write(line + '\n')
            f.flush()
        except (OSError, ValueError) as err:
            if not self._warned:
                self._warned = True
                import warnings
                warnings.warn('run control: cannot write {}: {}'.format(f.name, err))

    def Commands(self):
        """ The command lines appended to the command file since the last call. """
        return [line.strip() for line in self._commands.Read() if line.strip()]

    def Beat(self):
        """ Touch the status file every few seconds: the runner is alive. """
        now = time.time()
        if now - self._beat >= _HEARTBEAT:
            self._beat = now
            try:
                os.utime(self.status_path)
            except OSError:
                pass

    def Close(self):
        for f in (self._status, self._log):
            try:
                f.close()
            except OSError:
                pass


def ProcessAlive(pid):
    """ Whether the process `pid` of this computer exists. """
    try:
        pid = int(pid)
    except (TypeError, ValueError):
        return False
    if pid <= 0:
        return False
    if os.name == 'nt':
        import ctypes
        kernel32 = ctypes.windll.kernel32
        handle = kernel32.OpenProcess(0x1000, False, pid)   # PROCESS_QUERY_LIMITED_INFORMATION
        if not handle:
            return False
        try:
            code = ctypes.c_ulong()
            return bool(kernel32.GetExitCodeProcess(handle, ctypes.byref(code))) and code.value == 259
        finally:
            kernel32.CloseHandle(handle)   # 259: STILL_ACTIVE
    try:
        os.kill(pid, 0)
    except PermissionError:
        return True
    except OSError:
        return False
    return True


def ReadRunner(sim_path):
    """ ReadRunner(sim_path)

    ``(runner, last)``: the first record of the status file in `sim_path`
    (the runner's, with its ``pid``, ``host``, ``started``, ``xml`` and
    ``command``) and the last one (``exit`` once the run has ended); None
    each without them.
    """
    try:
        with open(os.path.join(sim_path, STATUS_FILE), 'rb') as f:
            first = f.readline()
            f.seek(0, os.SEEK_END)
            size = f.tell()
            f.seek(max(0, size - 8192))
            tail = f.read()
    except OSError:
        return None, None

    def parse(line):
        try:
            rec = json.loads(line.decode('utf-8', 'replace'))
        except ValueError:
            return None
        return rec if isinstance(rec, dict) else None
    runner = parse(first) if first.endswith(b'\n') else None
    if runner is None or runner.get('rec') != 'runner':
        return None, None
    lines = [line for line in tail.split(b'\n')[:-1] if line.strip()]   # complete lines only
    last = parse(lines[-1]) if lines else None
    return runner, last


def RunnerAlive(runner, sim_path):
    """ RunnerAlive(runner, sim_path)

    Whether the runner of the record `runner` is alive: it has touched the
    status file in `sim_path` within :data:`STALE_AFTER` seconds and, on this
    computer, its process exists.
    """
    try:
        age = time.time() - os.path.getmtime(os.path.join(sim_path, STATUS_FILE))
    except OSError:
        return False
    if age > STALE_AFTER:
        return False
    if runner.get('host') == socket.gethostname():
        return ProcessAlive(runner.get('pid'))
    return True


def LiveRun(sim_path):
    """ LiveRun(sim_path)

    The runner record of a run going on in `sim_path` (see
    :func:`ReadRunner`), or None.
    """
    runner, last = ReadRunner(sim_path)
    if runner is None or (last or {}).get('rec') == 'exit':
        return None
    return runner if RunnerAlive(runner, sim_path) else None


def BusyText(sim_path, runner):
    """ The error message for a run going on in `sim_path`. """
    return ('a run is going on in {} (started {} by pid {} on {}): watch it with openems-run --attach, '
            'stop it with openems-run --send stop, or use another simulation path'.format(
                sim_path, time.strftime('%Y-%m-%d %H:%M:%S', time.localtime(runner.get('started') or 0)),
                runner.get('pid'), runner.get('host')))


#: held while a runner checks the simulation path and claims it
START_LOCK = 'openEMS_run.lock'


class _StartLock:
    """ The lock file :data:`START_LOCK`, created exclusively, for the
    moment a runner checks for a live run and writes its first record. One
    left by a runner that died in that moment goes after 30 s. """

    def __init__(self, sim_path):
        self.path = os.path.join(sim_path, START_LOCK)

    def __enter__(self):
        for _ in range(2):
            try:
                os.close(os.open(self.path, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
                return self
            except FileExistsError:
                try:
                    if time.time() - os.path.getmtime(self.path) > 30:
                        os.remove(self.path)
                        continue
                except OSError:
                    continue   # gone meanwhile
                raise RuntimeError('another run is starting in {}'.format(os.path.dirname(self.path)))
        raise RuntimeError('another run is starting in {}'.format(os.path.dirname(self.path)))

    def __exit__(self, *exc):
        try:
            os.remove(self.path)
        except OSError:
            pass
        return False


def CheckNoLiveRun(sim_path):
    """ CheckNoLiveRun(sim_path)

    Raise :class:`RuntimeError` if a run is going on in `sim_path`, which a
    new run or a cleanup there would spoil.
    """
    runner = LiveRun(sim_path)
    if runner is not None:
        raise RuntimeError(BusyText(sim_path, runner))


def LogTail(sim_path, lines=10):
    """ The last `lines` lines of the console output of the run in `sim_path`. """
    try:
        with open(os.path.join(sim_path, LOG_FILE), 'rb') as f:
            f.seek(0, os.SEEK_END)
            f.seek(max(0, f.tell() - 16384))
            data = f.read()
    except OSError:
        return []
    return data.decode('utf-8', 'replace').splitlines()[-lines:]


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

    The run writes its files into `sim_path` as :meth:`Poll` handles the
    output (:class:`RunFiles`): the status records, the console output, and
    the command file, whose lines :meth:`Poll` sends to the run, so that
    :class:`AttachedRun` follows and controls it from another process. A
    run going on in `sim_path` already keeps :meth:`Start` from starting
    another one there.

    Examples
    --------

    >>> rc = RunControl('/tmp/sim/model.xml', args=['--engine=cpu'])
    >>> rc.Start()
    >>> rc.Wait(on_progress=lambda status: print(status['ts']))
    >>> rc.state.Outcome()
    'ok'
    """
    #: a run this object started, see :class:`AttachedRun`
    attached = False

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
        self.files = None
        self._proc = None
        self._queue = queue.Queue()
        self._readers = []
        self._send_lock = threading.Lock()
        self._fd_pending = False
        self._probe_files = []
        self._commands_at = 0.0

    def Command(self):
        """ The command line of the child process. """
        return ChildCommand(self.xml, self.sim_path, self.args, self.openems, self.setup_only)[0]

    def Start(self):
        """ Start the child process; :class:`RuntimeError` if a run is going
        on in the simulation path already. """
        cmd, cwd = ChildCommand(self.xml, self.sim_path, self.args, self.openems, self.setup_only)
        env = dict(os.environ)
        env['PYTHONUNBUFFERED'] = '1'
        kw = {}
        if os.name == 'nt':
            # Ctrl-C in the console reaches the runner only, which stops the
            # child; no console of its own when the runner has none (pythonw,
            # --detach): closing that window would end the simulation
            kw['creationflags'] = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
        else:
            kw['start_new_session'] = True
        if not os.path.isdir(self.sim_path):
            os.makedirs(self.sim_path)
        with _StartLock(self.sim_path):
            # checked and claimed in one step: two runners starting at once
            # cannot both find the path free
            CheckNoLiveRun(self.sim_path)
            self.files = RunFiles(self.sim_path)
            self.state.started = time.time()
            # the child's pid comes with its hello record
            self.files.Record(dict(rec='runner', protocol=PROTOCOL, pid=os.getpid(), host=socket.gethostname(),
                                   started=self.state.started, xml=self.xml, sim_path=self.sim_path,
                                   args=self.args, command=cmd, version=_Version()))
        try:
            self._proc = subprocess.Popen(cmd, cwd=cwd, env=env, stdin=subprocess.PIPE,
                                          stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                          universal_newlines=True, encoding='utf-8', errors='replace',
                                          bufsize=1, **kw)
        except Exception as err:
            self.files.Record(dict(rec='exit', exit_code=None, killed=False, outcome='error',
                                   status=EXIT_ERROR, message='cannot start {}: {}'.format(cmd[0], err),
                                   t=time.time()))
            self.files.Close()
            raise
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
        if self.state.exit_code is None:
            self._FileCommands()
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
            self._WriteExit()
            return False
        return self.state.exit_code is None

    def _Handle(self, stream, line):
        if line is None:
            return
        at = line.find(MARKER) if stream == 'stdout' else -1
        if at > 0:
            # a record after output that did not end its line ("... "
            # progress fragments): the text, then the record
            self._Handle(stream, line[:at])
            line = line[at:]
        kind, val = self.state.Feed(line, stream)
        if kind == 'record':
            if val.get('rec') == 'fd_dump':
                self._fd_pending = False
            if self.files is not None:
                self.files.Record(val)
            if self.on_record:
                self.on_record(val)
        else:
            if self.files is not None:
                self.files.Text(val)
            if self.on_text:
                self.on_text(val, stream)

    def _FileCommands(self):
        """ Send the lines appended to the command file, and keep the status
        file fresh. """
        if self.files is None:
            return
        self.files.Beat()
        now = time.monotonic()
        if now - self._commands_at < _COMMAND_POLL:
            return
        self._commands_at = now
        for line in self.files.Commands():
            word = line.split()[0].lower()
            if word == 'kill':
                self.Kill()
            elif word == 'stop':
                self.Stop()   # a kill during the setup, as the Stop of the window
            else:
                self.Send(line)

    def _WriteExit(self):
        """ The exit record, the last of the status file. """
        if self.files is None:
            return
        st = self.state
        rec = dict(rec='exit', exit_code=st.exit_code, killed=st.killed, outcome=st.Outcome(),
                   status=ExitStatus(st), message=st.EndText(), t=st.finished)
        if st.stderr_tail:
            rec['stderr_tail'] = st.stderr_tail
        self.files.Record(rec)
        self.files.Close()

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
        if command.strip() == 'status' and self.files is not None:
            self.files.ForceProgress()   # the answer goes into the status file too
        with self._send_lock:
            try:
                self._proc.stdin.write(command.strip() + '\n')
                self._proc.stdin.flush()
                return True
            except (OSError, ValueError):
                return False

    def Started(self):
        """ Whether :meth:`Start` has started the child process. """
        return self._proc is not None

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
        status['log'] = os.path.join(self.sim_path, LOG_FILE)
        return status


class AttachedRun(RunControl):
    """ AttachedRun(sim_path, on_text=None, on_record=None, log=True)

    A run going on in `sim_path` that another process started (with
    ``openems-run``, its ``--detach``, ``openems-view --run`` or
    ``Run(control=...)``), followed through the files its runner writes there
    (:class:`RunFiles`), also after it ended. :meth:`Poll` reads what was
    added to them: `on_text(line, 'stdout')` gets the console output (not
    with `log` False), `on_record(rec)` the status records, also the
    runner's first one (``runner``) and its last (``exit``). The commands go
    through the command file to the runner, :meth:`Kill` as ``kill``. It
    works as a :class:`RunControl` for :class:`openEMS.Viewer.RunPanel.RunPanel`;
    closing the window leaves the run going on.

    Examples
    --------

    >>> run = AttachedRun('/tmp/Simp_Patch')
    >>> run.Found()
    True
    >>> run.Poll()
    True
    >>> run.GetStatus()['ts'], run.state.Outcome()
    (12000, 'running')
    >>> run.SetEndCriteria(-40)
    True
    """
    attached = True

    def __init__(self, sim_path, on_text=None, on_record=None, log=True):
        self.sim_path = os.path.abspath(sim_path)
        self.on_text = on_text
        self.on_record = on_record
        self.state = RunState()
        self.files = None
        self.runner, last = ReadRunner(self.sim_path)
        self.exit = None
        runner = self.runner or {}
        self.xml = runner.get('xml') or self.sim_path
        self.args = list(runner.get('args') or [])
        self.openems = None
        self.setup_only = False
        self.state.started = runner.get('started')
        self._status = _LineReader(os.path.join(self.sim_path, STATUS_FILE))
        self._log = _LineReader(os.path.join(self.sim_path, LOG_FILE)) if log else None
        self._fd_pending = False
        self._probe_files = []
        self._checked = 0.0

    def Found(self):
        """ Whether `sim_path` has the status file of a run. """
        return self.runner is not None

    def Start(self):
        """ Nothing to start: :meth:`Poll` reads what the run wrote. """

    def Started(self):
        return True

    def Command(self):
        return list((self.runner or {}).get('command') or [])

    def Poll(self, timeout=0.0):
        """ Poll(timeout=0.0)

        Handle what the run wrote since the last call, waiting up to
        `timeout` seconds if nothing came; True while it runs.
        """
        if self.runner is None:
            return False
        if not self._Read() and timeout:
            time.sleep(timeout)
            self._Read()
        if not self.state.Finished():
            now = time.monotonic()
            if now - self._checked >= 1.0:
                self._checked = now
                self._CheckRunner()
        return not self.state.Finished()

    def _Read(self):
        got = False
        if self._log is not None:
            for line in self._log.Read():
                got = True
                if self.on_text:
                    self.on_text(line, 'stdout')
        for line in self._status.Read():
            try:
                rec = json.loads(line)
            except ValueError:
                continue
            if isinstance(rec, dict) and 'rec' in rec:
                got = True
                self._Record(rec)
        return got

    def _Record(self, rec):
        kind = rec.get('rec')
        if kind == 'runner':
            if rec.get('started') != self.runner.get('started'):
                return   # the status file of a new run: see _CheckRunner
        elif kind == 'exit':
            self.exit = rec
            st = self.state
            st.killed = bool(rec.get('killed'))
            st.exit_code = rec.get('exit_code')
            if st.exit_code is None and not st.killed:
                st.exit_code = -1
                if rec.get('message') and not st.errors:
                    st.errors.append(dict(rec='error', kind='runner', message=rec['message']))
            st.finished = rec.get('t') or time.time()
            st.stderr_tail = list(rec.get('stderr_tail') or [])
            self._fd_pending = False
        else:
            self.state.Apply(rec)
            if kind == 'fd_dump':
                self._fd_pending = False
        if self.on_record:
            self.on_record(rec)

    def _CheckRunner(self):
        """ A runner gone without the exit record (killed itself, the
        computer restarted), or a new run in its place: the run has ended. """
        runner, _ = ReadRunner(self.sim_path)
        replaced = runner is None or runner.get('started') != self.runner.get('started')
        if not replaced and RunnerAlive(self.runner, self.sim_path):
            return
        if not replaced:
            self._Read()   # the exit record may have come meanwhile
            if self.state.Finished():
                return
        why = ('a new run has replaced it' if replaced else
               'its runner (pid {} on {}) ended without saying how the run ended'.format(
                   self.runner.get('pid'), self.runner.get('host')))
        st = self.state
        st.errors.append(dict(rec='error', kind='runner', message=why))
        st.exit_code = -1
        st.finished = time.time()

    def Running(self):
        return self.runner is not None and not self.state.Finished()

    def Send(self, command):
        """ Send(command)

        Append a command line to the command file, e.g. ``'end-criteria
        -40'``; the runner passes it on. False once the run has ended.
        """
        if not self.Running():
            return False
        try:
            with open(os.path.join(self.sim_path, COMMAND_FILE), 'a', encoding='utf-8') as f:
                f.write(command.strip() + '\n')
            return True
        except OSError:
            return False

    def Kill(self):
        """ Have the runner end the process at once; the results are incomplete. """
        self.Send('kill')

    def Close(self):
        """ Nothing to close: the run goes on. """

    def Wait(self, on_progress=None, interval=0.1, interruptible=True, timeout=None):
        """ Wait(on_progress=None, interval=0.1, interruptible=True, timeout=None)

        Follow the run until it ends, at most `timeout` seconds;
        `on_progress(status)` as :meth:`RunControl.Wait`. Ctrl-C, with
        `interruptible`, stops following it, the run goes on. Returns the
        :class:`RunState`.
        """
        last = None
        deadline = None if timeout is None else time.monotonic() + timeout
        try:
            while self.Poll(interval):
                if on_progress and self.state.progress is not last:
                    last = self.state.progress
                    on_progress(self.GetStatus())
                if deadline is not None and time.monotonic() > deadline:
                    break
        except KeyboardInterrupt:
            if not interruptible:
                raise
        return self.state

    def GetStatus(self):
        """ The state as plain data (see :meth:`RunState.Status`), with the
        runner (``runner``: ``pid``, ``host``, ``started``, ``command``), the
        console output's file (``log``) and its last lines (``log_tail``). """
        status = super().GetStatus()
        runner = self.runner or {}
        status['runner'] = {k: runner.get(k) for k in ('pid', 'host', 'started', 'command', 'version')}
        status['log_tail'] = LogTail(self.sim_path)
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

In the background, e.g. for scripts and agents; SIM is the simulation path:
  openems-run --detach sim/model.xml -v     start it and return at once
  openems-run --status SIM                  its state now (--json: as JSON)
  openems-run --send 'end-criteria -40' SIM a command: {}
  openems-run --attach SIM                  watch it until it ends, in the window or
                                            the console (--no-gui); --timeout S stops
                                            watching after S seconds
  openems-view SIM                          the viewer shows a run going on there
Every run of openems-run, openems-view --run and Run(control=...) writes its
status records to SIM/{} and its output to SIM/{}, and takes
the lines appended to SIM/{} as commands; a second run in SIM is
refused while it runs.

exit status: 0 results written (also after Stop), 1 openEMS failed,
2 wrong arguments (also: no run in SIM to watch), 3 killed, 4 still running
(--attach with --timeout or Ctrl-C)""".format(', '.join(COMMANDS), ', '.join(FILE_COMMANDS),
                                              STATUS_FILE, LOG_FILE, COMMAND_FILE)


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
                               'with the openEMS_setup.xml of Run(); with --status, --attach and --send '
                               'the simulation path of the run')
    p.add_argument('options', nargs=argparse.REMAINDER, help='openEMS options, e.g. --engine=gpu')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--detach', action='store_true',
                      help='run in the background: start the run and return at once')
    mode.add_argument('--status', action='store_true',
                      help='print the state of the run in the simulation path and exit')
    mode.add_argument('--attach', action='store_true',
                      help='watch the run in the simulation path until it ends; closing the window '
                           'or Ctrl-C leaves it running')
    mode.add_argument('--send', metavar='COMMAND',
                      help="send a command to the run in the simulation path, e.g. stop, kill or "
                           "'end-criteria -40'")
    p.add_argument('--timeout', type=float, metavar='S',
                   help='with --attach: stop watching after S seconds (exit status 4 if it still runs)')
    p.add_argument('--sim-path', metavar='DIR', help='run in DIR (default: the directory of the XML)')
    p.add_argument('--openems', metavar='PATH', help='run the openEMS binary PATH instead of the '
                                                    'Python bindings of this installation')
    p.add_argument('--cleanup', action='store_true',
                   help='remove the known openEMS output files from the simulation path first')
    p.add_argument('--no-gui', action='store_true', help='console only, also with a display')
    p.add_argument('--close', action='store_true', help='close the window when the run ends')
    p.add_argument('--quiet', action='store_true', help='do not pass the openEMS output to the console')
    p.add_argument('--json', action='store_true',
                   help='write the status records as JSON lines instead of the openEMS output; '
                        'with --status, --send and --detach the answer as JSON')
    p.add_argument('--setup-only', action='store_true', help='only set up the simulation, no time loop')
    return p


def HaveDisplay():
    """ Whether a window can be shown, see :func:`DisplayProblem`. """
    return DisplayProblem() is None


def DisplayProblem():
    """ Why no window can be shown, or None: it needs PySide6 and
    matplotlib, no other Qt binding loaded, and on X11 and Wayland systems a
    display. """
    if sys.platform.startswith('linux') or 'bsd' in sys.platform:
        if not (os.environ.get('DISPLAY') or os.environ.get('WAYLAND_DISPLAY')):
            if os.environ.get('QT_QPA_PLATFORM', '') not in ('offscreen', 'minimal'):
                return 'no display'
    for other in ('PyQt5', 'PyQt6', 'PySide2'):
        if other in sys.modules:
            return '{} is loaded already'.format(other)   # a second Qt binding in one process can crash
    missing = []
    for module in ('PySide6', 'matplotlib'):
        try:
            __import__(module)
        except ImportError:
            missing.append(module)
    if missing:
        return 'no {} (pip install {})'.format(' and '.join(missing), ' '.join(
            'PySide6-Essentials' if m == 'PySide6' else m for m in missing))
    return None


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
    """ The exit status of openems-run for a :class:`RunState`. """
    return {'ok': EXIT_OK, 'killed': EXIT_KILLED, 'running': EXIT_RUNNING}.get(state.Outcome(), EXIT_ERROR)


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


def RunConsole(rc, quiet=False, as_json=False, name='openems-run', forward_stdin=False, timeout=None):
    """ RunConsole(rc, quiet=False, as_json=False, name='openems-run', forward_stdin=False, timeout=None)

    Run `rc` (a :class:`RunControl`, not started) in the console: its output
    passed through (or the records as JSON lines), Ctrl-C stops, a second one
    kills; with `forward_stdin` the lines of our stdin go to openEMS as
    commands (:func:`ForwardStdin`). At the end a line "`name`: how it ended"
    on stderr. Returns the exit status. An :class:`AttachedRun` is followed
    instead, Ctrl-C or `timeout` (in s) end the following (exit status
    :data:`EXIT_RUNNING`).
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
        state = rc.Wait(timeout=timeout) if rc.attached else rc.Wait()
    finally:
        if previous is not None:
            signal.signal(signal.SIGINT, previous)
    if not as_json:
        if state.Finished():
            sys.stderr.write('{}: {}\n'.format(name, state.EndText()))
        else:
            sys.stderr.write('{}: stopped watching, the run goes on in {}\n'.format(name, rc.sim_path))
    return ExitStatus(state)


def _Number(v, fmt='{:,}'):
    return '?' if v is None else fmt.format(v)


def StatusText(status):
    """ StatusText(status)

    One line on a run from its :meth:`AttachedRun.GetStatus`, e.g.
    ``'running, timestep 12,000 of 100,000, 3,500 TS/s, energy -23.4 dB of
    -40.0 dB, about 1m20s left'``.
    """
    if status['outcome'] != 'running':
        return status.get('end_text') or status['outcome']
    runner = status.get('runner') or {}
    phase = status.get('phase')
    if phase in _SETUP_PHASES:
        return 'setting up (runner pid {} on {})'.format(runner.get('pid'), runner.get('host'))
    if phase in ('postprocess', 'done'):
        return 'post-processing'
    parts = ['running', 'timestep {} of {}'.format(_Number(status.get('ts')),
                                                   _Number(status.get('max_timesteps')))]
    if status.get('ts_per_s'):
        parts.append('{:,.0f} TS/s'.format(status['ts_per_s']))
    if status.get('decay_dB') is not None:
        crit = status.get('end_criteria_dB')
        parts.append('energy {:.1f} dB'.format(status['decay_dB']) +
                     (' of {:.1f} dB'.format(crit) if crit is not None else ''))
    est = status.get('estimate') or {}
    if est.get('stalled'):
        parts.append('the decay has stalled')
    elif est.get('seconds') is not None and not est.get('runs_out'):
        parts.append('about {} left'.format(FormatSeconds(est['seconds'])))
    elif status.get('remaining_s') is not None:
        parts.append('max. timesteps in {}'.format(FormatSeconds(status['remaining_s'])))
        if est.get('runs_out'):
            parts.append('the end criteria will not be reached in time')
    return ', '.join(parts)


def _PrintJSON(data):
    sys.stdout.write(json.dumps(data, default=float) + '\n')
    sys.stdout.flush()


def _FindRun(sim_path, log=True):
    """ The :class:`AttachedRun` of `sim_path`, or None with a message why not. """
    ar = AttachedRun(sim_path, log=log)
    if not ar.Found():
        if not os.path.isdir(sim_path):
            why = 'no such directory'
        else:
            why = ('no {} in it: runs of openems-run, openems-view --run and Run(control=...) write it'
                   .format(STATUS_FILE))
        sys.stderr.write('openems-run: no run in {}: {}\n'.format(sim_path, why))
        return None
    return ar


def PrintStatus(sim_path, as_json=False):
    """ ``openems-run --status``: print the state of the run in `sim_path`. """
    ar = _FindRun(sim_path, log=False)
    if ar is None:
        return EXIT_USAGE
    ar.Poll()
    status = ar.GetStatus()
    status['end_text'] = ar.state.EndText()
    if as_json:
        _PrintJSON(status)
    else:
        sys.stdout.write('{}: {}\n'.format(sim_path, StatusText(status)))
    return EXIT_OK


def SendCommand(sim_path, command, as_json=False, wait=5.0):
    """ ``openems-run --send``: append `command` to the command file of the
    run in `sim_path`; for ``end-criteria`` and ``max-timesteps`` wait up to
    `wait` seconds for openEMS's answer. """
    words = command.split()
    valid = [c.split()[0] for c in FILE_COMMANDS]
    if not words or words[0].lower() not in valid:
        sys.stderr.write('openems-run: unknown command {!r}; valid: {}\n'.format(command, ', '.join(FILE_COMMANDS)))
        return EXIT_USAGE
    ar = _FindRun(sim_path, log=False)
    if ar is None:
        return EXIT_USAGE
    ar.Poll()
    if not ar.Running():
        sys.stderr.write('openems-run: the run in {} has ended ({}); nothing to send to\n'.format(
            sim_path, ar.state.EndText()))
        return EXIT_USAGE
    acks, errors = len(ar.state.acks), len(ar.state.errors)
    ar.Send(command)
    answer = None
    if words[0].lower() in ('end-criteria', 'max-timesteps'):
        deadline = time.monotonic() + wait
        running = True
        while answer is None and running and time.monotonic() < deadline:
            running = ar.Poll(0.1)   # the ack may come with the end it caused: read it anyway
            new = ar.state.acks[acks:] + [e for e in ar.state.errors[errors:] if e.get('kind') == 'command']
            answer = new[0] if new else None
    if as_json:
        _PrintJSON(answer or {'sent': command})
    elif answer is None:
        sys.stdout.write('openems-run: sent {!r} to the run in {}{}\n'.format(
            command, sim_path, '' if words[0].lower() not in ('end-criteria', 'max-timesteps')
            else '; no answer yet (openEMS answers once its time loop runs)'))
    elif answer.get('rec') == 'ack':
        sys.stdout.write('openems-run: {} {}: applied\n'.format(answer.get('cmd'), answer.get('value')))
    else:
        sys.stderr.write('openems-run: {}: {}\n'.format(answer.get('cmd', words[0]), answer.get('message')))
    return EXIT_ERROR if answer is not None and answer.get('rec') == 'error' else EXIT_OK


def Attach(sim_path, a):
    """ ``openems-run --attach``: follow the run in `sim_path` until it ends. """
    ar = _FindRun(sim_path)
    if ar is None:
        return EXIT_USAGE
    if not a.no_gui and not a.json and a.timeout is None and HaveDisplay():
        from openEMS.Viewer.RunPanel import RunWindowed
        return RunWindowed(ar, close=a.close, echo=not a.quiet)
    return RunConsole(ar, quiet=a.quiet, as_json=a.json, forward_stdin=True, timeout=a.timeout)


def Detach(xml, sim_path, options, a, wait=60.0):
    """ ``openems-run --detach``: start a runner of its own in the
    background, and return once it has started the run. """
    cmd = [sys.executable, '-m', 'openEMS.run', '--no-gui', '--quiet', '--sim-path', sim_path]
    if a.openems:
        cmd += ['--openems', a.openems]
    if a.setup_only:
        cmd.append('--setup-only')
    cmd += [xml, '--'] + options
    kw = {}
    if os.name == 'nt':
        # its own invisible console: it outlives ours
        kw['creationflags'] = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
    else:
        kw['start_new_session'] = True
    os.makedirs(sim_path, exist_ok=True)
    log = os.path.join(sim_path, LOG_FILE)
    started = time.time()
    with open(log, 'w'):
        pass
    # its own messages (Python's, a traceback) go to the end of the log
    with open(log, 'ab') as err:
        proc = subprocess.Popen(cmd, cwd=_PackageParent(), stdin=subprocess.DEVNULL,
                                stdout=subprocess.DEVNULL, stderr=err, **kw)
    deadline = time.monotonic() + wait
    while True:
        runner, _ = ReadRunner(sim_path)
        if runner is not None and (runner.get('started') or 0) >= started - 1:
            break
        if proc.poll() is not None:
            sys.stderr.write('openems-run: the run did not start (exit status {}):\n{}\n'.format(
                proc.returncode, '\n'.join(LogTail(sim_path))))
            return proc.returncode or EXIT_ERROR
        if time.monotonic() > deadline:
            sys.stderr.write('openems-run: the runner in the background (pid {}) did not start the run '
                             'within {:.0f} s; see {}\n'.format(proc.pid, wait, log))
            return EXIT_ERROR
        time.sleep(0.05)
    if a.json:
        _PrintJSON(runner)
    else:
        sys.stdout.write(
            'openems-run: running in the background in {0} (pid {1})\n'
            '  openems-run --status {0}        its state (--json for scripts)\n'
            '  openems-run --attach {0}        watch it, in the window or with --no-gui in the console\n'
            '  openems-run --send stop {0}     stop it, the results are written (kill: at once)\n'
            '  openems-view {0}                the viewer shows it while it runs\n'.format(
                sim_path, runner.get('pid')))
    return EXIT_OK


def RunSimPath(path, sim_path=None):
    """ The simulation path of a run for ``--status``, ``--attach`` and
    ``--send``: `sim_path` (``--sim-path``), `path` itself, or the directory
    of the XML file `path`. """
    if sim_path:
        return os.path.abspath(sim_path)
    if os.path.isfile(path):
        return os.path.dirname(os.path.abspath(path))
    return os.path.abspath(path)


def Main(argv=None):
    """ The command line of ``openems-run``; returns the exit status. """
    p = Parser()
    a = p.parse_args(argv)
    options = list(a.options)
    if options and options[0] == '--':
        options = options[1:]
    if a.timeout is not None and not a.attach:
        p.error('--timeout only goes with --attach')
    if a.status or a.attach or a.send is not None:
        if options:
            p.error('openEMS options go with a run to start, not with --status, --attach or --send')
        sim_path = RunSimPath(a.xml, a.sim_path)
        if a.status:
            return PrintStatus(sim_path, as_json=a.json)
        if a.send is not None:
            return SendCommand(sim_path, a.send, as_json=a.json)
        return Attach(sim_path, a)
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
    runner = LiveRun(sim_path)
    if runner is not None:
        sys.stderr.write('openems-run: {}\n'.format(BusyText(sim_path, runner)))
        return EXIT_USAGE
    if a.cleanup:
        # not the setup to run, nor the results stored with it
        CleanupForRun(sim_path, xml)
    if a.detach:
        return Detach(xml, sim_path, options, a)
    rc = RunControl(xml, sim_path, options, openems=a.openems, setup_only=a.setup_only)
    if not a.no_gui and not a.json and HaveDisplay():
        from openEMS.Viewer.RunPanel import RunWindowed
        return RunWindowed(rc, close=a.close, echo=not a.quiet)
    return RunConsole(rc, quiet=a.quiet, as_json=a.json, forward_stdin=True)


if __name__ == '__main__':
    sys.exit(Main())
