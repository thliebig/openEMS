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
The progress of a long computation after a run, e.g. the NF2FF
transformation or the SAR averaging: in the status bar of an open viewer
window, which stays usable meanwhile (``CSXCAD.Viewer.GUI.ShowProgress``),
and on stderr, a line updated in place in a terminal, else one line when it
is done. A computation shorter than :data:`DELAY` stays quiet.

The computation runs in a worker thread (a C++ call that releases the GIL),
while the calling thread polls how far it has come:

>>> with Progress('NF2FF far_field.h5') as p:
...     ok = p.Run(lambda: nfc.AnalyseFile(e_file, h_file), poll)

`poll()` returns ``(fraction, detail)``: the fraction done from 0 to 1, or
None if unknown, and a text such as ``'plane 2 of 6'`` (or None).
Free of Qt: the viewer is only used when it is open in this process.
"""

import sys
import threading
import time

#: Seconds a computation runs before its progress shows
DELAY = 0.5
#: Seconds between two polls
INTERVAL = 0.1


def _ShowInViewer(text, fraction=None):
    """ The progress in the status bar of the open viewer windows, from the
    main thread only (Qt); False without one. """
    gui = sys.modules.get('CSXCAD.Viewer.GUI')
    if gui is None or threading.current_thread() is not threading.main_thread():
        return False
    try:
        return gui.ShowProgress(text, fraction)
    except Exception:   # never let the display break the computation
        return False


class Progress:
    """ Progress(text, delay=DELAY)

    The progress of a computation named `text`, see :mod:`openEMS.progress`;
    a context manager, which ends it.
    """
    def __init__(self, text, delay=DELAY):
        self.text = text
        self.delay = delay
        self.start = time.time()
        self.shown = False         # shown at all (after the delay)
        self._in_viewer = False
        self._width = 0            # of the terminal line

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.Close(ok=exc[0] is None)
        return False

    def Update(self, fraction=None, detail=None):
        """ Update(fraction=None, detail=None)

        The fraction done (0 to 1, None: unknown) and a detail text; shown
        once the computation took :attr:`delay` seconds. In the viewer this
        also handles its pending events: call it often (see :meth:`Run`). """
        if time.time() - self.start < self.delay:
            return
        self.shown = True
        label = self.text if not detail else '{}: {}'.format(self.text, detail)
        self._in_viewer = _ShowInViewer(label, fraction) or self._in_viewer
        if _IsTerminal():
            pct = '' if fraction is None else '{:3.0f}%'.format(100 * min(max(fraction, 0.0), 1.0))
            line = '{}: {}{}'.format(self.text, pct, ' ({})'.format(detail) if detail else '')
            _Write('\r' + line.ljust(self._width))
            self._width = len(line)

    def Run(self, func, poll=None, interval=INTERVAL):
        """ Run(func, poll=None, interval=INTERVAL)

        Run `func()` in a worker thread and report `poll()` (``(fraction,
        detail)``, see :meth:`Update`) every `interval` seconds until it is
        done. Returns what `func` returns; its exception is raised here.
        `func` must release the GIL for the reports to come (a C++ call in
        ``nogil``). Ctrl-C raises KeyboardInterrupt once `func` has
        returned (a second one at once). """
        result = {}

        def work():
            try:
                result['value'] = func()
            except BaseException as err:   # raised in the calling thread
                result['error'] = err
        worker = threading.Thread(target=work, name='openEMS progress: ' + self.text, daemon=True)
        worker.start()
        try:
            while worker.is_alive():
                worker.join(interval)
                if worker.is_alive():
                    fraction, detail = poll() if poll is not None else (None, None)
                    self.Update(fraction, detail)
        except KeyboardInterrupt:
            # the C++ call cannot be stopped: it finishes first, so that no
            # result file is cut off (a second Ctrl-C does not wait)
            sys.stderr.write('\n{}: Ctrl-C, stopping once the running computation ends '
                             '(Ctrl-C again leaves it unfinished)\n'.format(self.text))
            worker.join()
            raise
        if 'error' in result:
            raise result['error']
        return result.get('value')

    def Close(self, ok=True):
        """ End it: the status bar of the viewer is cleared, the terminal
        line says how long it took. """
        if self._in_viewer:
            _ShowInViewer(None)
            self._in_viewer = False
        if not self.shown:
            return
        took = '{} in {:.1f} s'.format('done' if ok else 'failed', time.time() - self.start)
        if _IsTerminal():
            _Write('\r' + '{}: {}'.format(self.text, took).ljust(self._width) + '\n')
        else:
            _Write('{}: {}\n'.format(self.text, took))
        self.shown = False


def Run(text, func, poll=None):
    """ Run(text, func, poll=None)

    Run `func()` with its progress reported, see :meth:`Progress.Run`.
    """
    with Progress(text) as p:
        return p.Run(func, poll)


def _IsTerminal():
    try:
        return sys.stderr.isatty()
    except (AttributeError, ValueError):
        return False


def _Write(text):
    try:
        sys.stderr.write(text)
        sys.stderr.flush()
    except (AttributeError, ValueError, OSError):
        pass

