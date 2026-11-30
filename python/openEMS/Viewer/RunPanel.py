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
The window of ``openems-run``: a running simulation, its console output,
progress and energy decay, with Stop, Kill, Dump FD now and new end criteria
or max. timesteps. :class:`RunPanel` is the widget, also docked in
``openems-view --run``; :func:`RunWindowed` shows it in a window of its own.
Needs PySide6 and matplotlib, not VTK.
"""

import html
import os
import signal
import sys
import time

# matplotlib's Qt backend: the binding of the viewer (see CSXCAD.Viewer._PrepareQt)
os.environ.setdefault('QT_API', 'pyside6')

from PySide6.QtCore import Qt, QTimer, Signal, QSettings, QEventLoop   # noqa: E402
from PySide6.QtGui import QFontDatabase                                 # noqa: E402
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton,   # noqa: E402
                               QProgressBar, QPlainTextEdit, QSplitter, QDoubleSpinBox, QSpinBox,
                               QCheckBox, QMessageBox, QMainWindow, QFileDialog, QSizePolicy)

from openEMS import run   # noqa: E402

#: Excitation::CustomExcite, see the setup record
_CUSTOM_EXCITATION = 10
_INT_MAX = 2**31 - 1


def _Level(line, stream):
    """ 'error', 'warning' or None for a console line. """
    low = line.lower()
    if 'error' in low:
        return 'error'
    if 'warning' in low or stream == 'stderr':
        return 'warning'
    return None


class DecayPlot(QWidget):
    """ The energy decay in dB over the timesteps, with the end criteria as a
    line to drag and the max. number of timesteps. """
    endCriteriaDragged = Signal(float)

    def __init__(self, parent=None):
        super().__init__(parent)
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        self.figure = Figure(figsize=(5, 2.5), layout='constrained')
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.canvas)
        self.ax = self.figure.add_subplot()
        self.ax.set_xlabel('timestep')
        self.ax.set_ylabel('energy decay (dB)')
        self.ax.grid(True, alpha=0.3)
        self.curve, = self.ax.plot([], [], color='C0', label='decay')
        self.fit, = self.ax.plot([], [], color='C0', ls=':', label='extrapolated')
        self.crit = self.ax.axhline(0, color='C3', ls='--', label='end criteria')
        self.crit.set_visible(False)
        self.max_line = self.ax.axvline(0, color='C2', ls='-.', label='max. timesteps')
        self.max_line.set_visible(False)
        self._dragging = False
        self._ylabel = 'energy decay (dB)'
        self.canvas.mpl_connect('button_press_event', self._OnPress)
        self.canvas.mpl_connect('motion_notify_event', self._OnMove)
        self.canvas.mpl_connect('button_release_event', self._OnRelease)

    def Update(self, state):
        """ Show the decay (or the steady state) of a :class:`openEMS.run.RunState`. """
        data = state.decay or state.steady_state
        label = 'energy decay (dB)' if state.decay or not state.steady_state else 'steady state (dB)'
        if label != self._ylabel:
            self._ylabel = label
            self.ax.set_ylabel(label)
        if data:
            ts, dB = zip(*data)
            self.curve.set_data(ts, dB)
        crit = state.end_criteria_dB
        if not self._dragging:
            self.crit.set_visible(crit is not None)
            if crit is not None:
                self.crit.set_ydata([crit, crit])
        est = state.DecayEstimate() if state.decay else None
        if est is not None and est['ts'] is None:
            est = None   # stalled, nothing to draw
        if est is not None and crit is not None:
            self.fit.set_data([state.decay[-1][0], est['ts']], [state.decay[-1][1], crit])
        else:
            self.fit.set_data([], [])
        mx = state.max_timesteps
        self.max_line.set_visible(bool(mx))
        if mx:
            self.max_line.set_xdata([mx, mx])
        # x: the run so far, and what is ahead of it up to the estimate
        now = max([1] + [d[0] for d in data[-1:]])
        # the estimate and the max. as long as they do not squeeze the run so far
        x_hi = max(now, min(est['ts'], 4 * now)) if est else now
        if mx and mx < 4 * now:
            x_hi = max(x_hi, mx)
        self.ax.set_xlim(0, x_hi * 1.05)
        y = [d[1] for d in data]
        y_lo = min(y + ([crit] if crit is not None else []) + [-10])
        self.ax.set_ylim(y_lo - 5, max(y + [0]) + 3)
        self.canvas.draw_idle()

    def _NearCriteria(self, event):
        if not self.crit.get_visible() or event.inaxes is not self.ax or event.y is None:
            return False
        y = self.ax.transData.transform((0, self.crit.get_ydata()[0]))[1]
        return abs(event.y - y) < 6

    def _OnPress(self, event):
        if event.button == 1 and self._NearCriteria(event):
            self._dragging = True

    def _OnMove(self, event):
        if self._dragging and event.inaxes is self.ax and event.ydata is not None:
            y = min(event.ydata, -0.1)
            self.crit.set_ydata([y, y])
            self.canvas.draw_idle()
        else:
            near = self._NearCriteria(event)
            self.canvas.setCursor(Qt.CursorShape.SizeVerCursor if near else Qt.CursorShape.ArrowCursor)

    def _OnRelease(self, event):
        if self._dragging:
            self._dragging = False
            self.endCriteriaDragged.emit(round(float(self.crit.get_ydata()[0]), 1))


class RunPanel(QWidget):
    """ RunPanel(rc, parent=None, echo=False)

    The panel of a run: header, progress, a run-out warning, the decay plot,
    the console and the buttons. Drives the :class:`openEMS.run.RunControl`
    `rc` (started by :meth:`Start`) from a timer in the GUI thread. With
    `echo`, the console output goes to the terminal as well.
    """
    #: the run ended, with its outcome (ok, killed, error)
    finished = Signal(str)
    #: the frequency domain dumps were written on request, at a timestep
    fdDumped = Signal(int)

    def __init__(self, rc, parent=None, echo=False):
        super().__init__(parent)
        self.rc = rc
        self.echo = echo
        self._lines = []           # (text, level) of the console
        self._last_draw = 0.0
        self._dirty = False
        self._emitted = False
        self._close_after = False  # stop asked by closing the window

        layout = QVBoxLayout(self)
        self.header = QLabel()
        self.header.setTextFormat(Qt.TextFormat.RichText)
        self.header.setWordWrap(True)
        layout.addWidget(self.header)

        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setFormat('%p%')
        layout.addWidget(self.progress)
        self.stats = QLabel()
        layout.addWidget(self.stats)

        warn = QHBoxLayout()
        self.runout = QLabel()
        self.runout.setStyleSheet('color: #b35900;')
        self.runout.setWordWrap(True)
        self.raise_max = QPushButton()
        self.raise_max.clicked.connect(self._RaiseMax)
        warn.addWidget(self.runout, 1)
        warn.addWidget(self.raise_max)
        layout.addLayout(warn)
        self.runout.hide()
        self.raise_max.hide()

        controls = QHBoxLayout()
        self.stop_btn = QPushButton('Stop')
        self.stop_btn.setToolTip('End the run, the results so far are written')
        self.stop_btn.clicked.connect(self.Stop)
        self.kill_btn = QPushButton('Kill')
        self.kill_btn.setToolTip('End the process at once, the results stay incomplete')
        self.kill_btn.clicked.connect(self.AskKill)
        self.dump_btn = QPushButton('Dump FD now')
        self.dump_btn.setToolTip('Write the frequency domain field dumps with the results so far')
        self.dump_btn.clicked.connect(self._DumpFD)
        for b in (self.stop_btn, self.kill_btn, self.dump_btn):
            controls.addWidget(b)
        controls.addSpacing(12)
        controls.addWidget(QLabel('End criteria'))
        self.crit_none = QCheckBox('none')
        self.crit_none.setToolTip('No end criteria: run all timesteps')
        self.crit_spin = QDoubleSpinBox()
        self.crit_spin.setRange(-400.0, -0.1)
        self.crit_spin.setDecimals(1)
        self.crit_spin.setSuffix(' dB')
        self.crit_spin.setKeyboardTracking(False)
        self.crit_spin.valueChanged.connect(self._EndCriteriaEdited)
        self.crit_none.toggled.connect(self._EndCriteriaEdited)
        controls.addWidget(self.crit_spin)
        controls.addWidget(self.crit_none)
        controls.addSpacing(12)
        controls.addWidget(QLabel('Max. timesteps'))
        self.max_spin = QSpinBox()
        self.max_spin.setRange(1, _INT_MAX)
        self.max_spin.setGroupSeparatorShown(True)
        self.max_spin.setKeyboardTracking(False)
        self.max_spin.valueChanged.connect(self._MaxEdited)
        controls.addWidget(self.max_spin)
        controls.addStretch(1)
        layout.addLayout(controls)
        self.message = QLabel()
        self.message.setWordWrap(True)
        layout.addWidget(self.message)

        split = QSplitter(Qt.Orientation.Vertical)
        self.plot = DecayPlot()
        self.plot.endCriteriaDragged.connect(self.SetEndCriteria)
        split.addWidget(self.plot)
        console = QWidget()
        cl = QVBoxLayout(console)
        cl.setContentsMargins(0, 0, 0, 0)
        bar = QHBoxLayout()
        bar.addWidget(QLabel('Output'))
        self.only_warnings = QCheckBox('warnings and errors only')
        self.only_warnings.toggled.connect(self._Refilter)
        bar.addWidget(self.only_warnings)
        bar.addStretch(1)
        save = QPushButton('Save…')
        save.setToolTip('Save the output as a text file')
        save.clicked.connect(self._SaveLog)
        bar.addWidget(save)
        cl.addLayout(bar)
        self.console = QPlainTextEdit()
        self.console.setReadOnly(True)
        self.console.setMaximumBlockCount(50000)
        self.console.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.console.setFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont))
        cl.addWidget(self.console)
        split.addWidget(console)
        split.setStretchFactor(0, 2)
        split.setStretchFactor(1, 3)
        layout.addWidget(split, 1)

        self.timer = QTimer(self)
        self.timer.setInterval(100)
        self.timer.timeout.connect(self._Tick)
        self._Enable()
        self._UpdateView(force=True)

    # ------------------------------------------------------------------
    def Start(self):
        """ Start the run (unless started already) and follow it. """
        self.rc.on_text = self._OnText
        self.rc.on_record = self._OnRecord
        if self.rc._proc is None:
            self.rc.Start()
        self.timer.start()

    def Running(self):
        return not self.rc.state.Finished()

    def Stop(self):
        """ Stop the run; before the time loop this kills it. """
        if not self.Running():
            return
        if self.rc.state.phase in run._SETUP_PHASES:
            self._Message('Stopped during the setup: the process is ended, nothing is written yet.')
        else:
            self._Message('Stopping, the results so far are written...')
        self.rc.Stop()

    def AskKill(self):
        if not self.Running():
            return
        ok = QMessageBox.question(self, 'Kill the simulation',
                                  'End the simulation process at once? The results stay incomplete; '
                                  'Stop ends it with the results so far written.')
        if ok == QMessageBox.StandardButton.Yes:
            self.Kill()

    def Kill(self):
        if self.Running():
            self._Message('Killed.')
            self.rc.Kill()

    def SetEndCriteria(self, dB):
        """ New end criteria in dB, None: run all timesteps. """
        if self.rc.SetEndCriteria(dB):
            self._Message('End criteria: {}'.format('none' if dB is None else '{:.1f} dB'.format(dB)))

    def SetMaxTimesteps(self, n):
        if self.rc.SetMaxTimesteps(n):
            self._Message('Max. timesteps: {:,}'.format(int(n)))

    def AskClose(self):
        """ Whether the window holding the panel may close: during a run the
        user chooses Stop (the window closes once the results are written),
        Kill or Cancel. """
        if not self.Running():
            return True
        box = QMessageBox(self)
        box.setWindowTitle('The simulation is running')
        box.setText('The simulation is still running.')
        box.setInformativeText('Stop: end it with the results so far written, then close.\n'
                               'Kill: end it at once, the results stay incomplete.')
        stop = box.addButton('Stop', QMessageBox.ButtonRole.AcceptRole)
        kill = box.addButton('Kill', QMessageBox.ButtonRole.DestructiveRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        box.exec()
        if box.clickedButton() is stop:
            self._close_after = True
            self.Stop()
        elif box.clickedButton() is kill:
            self.Kill()
            return True
        return False

    # ------------------------------------------------------------------
    def _Tick(self):
        try:
            running = self.rc.Poll(0)
        except Exception as err:   # never let a broken line stop the timer
            self._Message('Error reading the run: {}'.format(err), error=True)
            running = self.rc.Running()
        self._UpdateView()
        if not running and self.rc.state.Finished() and not self._emitted:
            self._emitted = True
            self.timer.stop()
            if self.rc.state.Outcome() == 'error':
                self._Message(self.rc.state.ErrorMessage(), error=True)
            else:
                self._Message('')
            self._UpdateView(force=True)
            self._Enable()
            self.finished.emit(self.rc.state.Outcome())

    def _OnText(self, line, stream):
        level = _Level(line, stream)
        self._lines.append((line, level))
        if len(self._lines) > 200000:
            del self._lines[:50000]
        if not self.only_warnings.isChecked() or level:
            self._Append(line, level)
        if self.echo:
            out = sys.stderr if stream == 'stderr' else sys.stdout
            out.write(line + '\n')
            out.flush()

    def _Append(self, line, level):
        # follow the end, unless scrolled up to read
        bar = self.console.verticalScrollBar()
        at_end = bar.value() >= bar.maximum() - 2
        if level is None:
            self.console.appendPlainText(line)
        else:
            color = '#c00000' if level == 'error' else '#b35900'
            self.console.appendHtml('<span style="color:{}; white-space:pre">{}</span>'.format(
                color, html.escape(line)))
        if at_end:
            bar.setValue(bar.maximum())

    def _Refilter(self):
        self.console.clear()
        only = self.only_warnings.isChecked()
        for line, level in self._lines:
            if not only or level:
                self._Append(line, level)

    def _OnRecord(self, rec):
        kind = rec.get('rec')
        if kind == 'error' and rec.get('kind') == 'command':
            self._Message('{}: {}'.format(rec.get('cmd'), rec.get('message')), error=True)
        elif kind == 'error':
            self._Message(rec.get('message', 'error'), error=True)
        elif kind == 'fd_dump':
            self._Message('Frequency domain dumps written at timestep {:,}.'.format(rec.get('ts', 0)))
            self.fdDumped.emit(int(rec.get('ts', 0)))
        elif kind in ('setup', 'ack'):
            self._SyncFields()
        if kind in ('setup', 'phase', 'end'):
            self._Enable()
        self._dirty = True

    def _Message(self, text, error=False):
        self.message.setStyleSheet('color: #c00000;' if error else '')
        self.message.setText(text)

    def _SyncFields(self):
        """ The fields show what openEMS works with. """
        st = self.rc.state
        for widget, val in ((self.crit_spin, st.end_criteria_dB), (self.max_spin, st.max_timesteps)):
            if val is not None and not widget.hasFocus():
                widget.blockSignals(True)
                widget.setValue(val)
                widget.blockSignals(False)
        self.crit_none.blockSignals(True)
        self.crit_none.setChecked(st.setup is not None and st.end_criteria_dB is None)
        self.crit_none.blockSignals(False)
        self.crit_spin.setEnabled(self._InLoop() and not self.crit_none.isChecked())

    def _InLoop(self):
        st = self.rc.state
        return self.Running() and st.setup is not None and st.phase not in ('postprocess', 'done')

    def _Enable(self):
        running = self.Running()
        loop = self._InLoop()
        self.stop_btn.setEnabled(running and self.rc._proc is not None)
        self.kill_btn.setEnabled(running and self.rc._proc is not None)
        self.dump_btn.setEnabled(loop)
        self.crit_none.setEnabled(loop)
        self.crit_spin.setEnabled(loop and not self.crit_none.isChecked())
        self.max_spin.setEnabled(loop)
        if not loop:
            self.runout.hide()
            self.raise_max.hide()

    def _EndCriteriaEdited(self, *args):
        if not self._InLoop():
            return
        self.crit_spin.setEnabled(not self.crit_none.isChecked())
        self.SetEndCriteria(None if self.crit_none.isChecked() else self.crit_spin.value())

    def _MaxEdited(self, value):
        if self._InLoop() and value != self.rc.state.max_timesteps:
            self.SetMaxTimesteps(value)

    def _DumpFD(self):
        if self.rc.DumpFD():
            self._Message('Writing the frequency domain dumps...')

    def _RaiseMax(self):
        est = self.rc.state.DecayEstimate()
        if est is not None:
            # a little more than the estimate, which is a straight line through a wavy curve
            self.SetMaxTimesteps(min(_INT_MAX, int(est['ts'] * 1.1)))

    def _SaveLog(self):
        name, _ = QFileDialog.getSaveFileName(self, 'Save the output',
                                              os.path.join(self.rc.sim_path, 'openEMS_output.txt'),
                                              'Text files (*.txt);;All files (*)')
        if name:
            with open(name, 'w') as f:
                f.write('\n'.join(line for line, _ in self._lines) + '\n')

    # ------------------------------------------------------------------
    def _UpdateView(self, force=False):
        st = self.rc.state
        if not (force or self._dirty):
            return
        now = time.time()
        self._dirty = False
        self.header.setText(self._HeaderText())
        p = st.end or st.progress or {}
        mx = st.max_timesteps
        if p.get('ts') is not None and mx:
            self.progress.setValue(int(1000 * min(1.0, p['ts'] / float(mx))))
            self.progress.setFormat('{:,} / {:,} timesteps (%p%)'.format(p['ts'], mx))
        elif st.Finished() and st.Outcome() == 'ok':
            self.progress.setValue(1000)
        self.stats.setText(self._StatsText())
        self._UpdateRunOut()
        # the plot costs, at most twice a second
        if force or now - self._last_draw > 0.5:
            self._last_draw = now
            self.plot.Update(st)

    def _HeaderText(self):
        st = self.rc.state
        s = st.setup or {}
        name = html.escape(os.path.basename(self.rc.xml))
        if st.Finished():
            outcome = st.Outcome()
            color = {'ok': '#007a00', 'killed': '#c00000', 'error': '#c00000'}[outcome]
            phase = '<span style="color:{}">{}</span>'.format(color, html.escape(st.EndText()))
        else:
            phase = html.escape({None: 'starting', 'start': 'starting', 'read': 'reading the setup',
                                 'setup': 'setting up', 'run': 'running', 'postprocess': 'post-processing',
                                 'done': 'finishing'}.get(st.phase, str(st.phase)))
        parts = ['<b>{}</b>: {}'.format(name, phase)]
        if s:
            parts.append('{:,.0f} cells, timestep {:.3g} s, {} ({} threads)'.format(
                s.get('cells', 0), s.get('timestep', 0), html.escape(str(s.get('engine', '?'))),
                s.get('threads', '?')))
        parts.append('<span style="color:gray">{}</span>'.format(html.escape(self.rc.sim_path)))
        return '<br>'.join(parts)

    def _StatsText(self):
        st = self.rc.state
        p = st.progress or {}
        bits = []
        if st.started:
            end = st.finished or time.time()
            bits.append('elapsed ' + run.FormatSeconds(end - st.started))
        if p.get('ts_per_s'):
            bits.append('{:,.0f} TS/s, {:,.1f} MC/s'.format(p['ts_per_s'], p.get('mcells_per_s', 0)))
        if st.decay:
            bits.append('decay {:.1f} dB'.format(st.decay[-1][1]))
        elif st.steady_state:
            bits.append('steady state {:.1f} dB'.format(st.steady_state[-1][1]))
        if not st.Finished():
            rem = st.Remaining()
            if rem is not None:
                bits.append('max. timesteps in ' + run.FormatSeconds(rem))
            est = st.DecayEstimate()
            if est is not None and not est['runs_out'] and est.get('seconds') is not None:
                bits.append('end criteria in about ' + run.FormatSeconds(est['seconds']))
        return ' · '.join(bits)

    def _UpdateRunOut(self):
        st = self.rc.state
        est = st.DecayEstimate() if self._InLoop() else None
        if est is None or not est['runs_out']:
            self.runout.hide()
            self.raise_max.hide()
            return
        if est['stalled']:
            self.runout.setText('The energy decay has come to a halt at {0:.1f} dB: the end criteria of {1:.1f} dB '
                                'will not be reached, the run goes on to the max. timesteps. Stop it, or set '
                                'the end criteria above {0:.1f} dB.'.format(st.decay[-1][1], st.end_criteria_dB))
            self.runout.show()
            self.raise_max.hide()
            return
        self.runout.setText('At this rate the end criteria needs about {:,} timesteps, more than the max. '
                            'of {:,}: the run will stop before.'.format(est['ts'], st.max_timesteps))
        custom = (st.setup or {}).get('excitation') == _CUSTOM_EXCITATION
        self.raise_max.setText('Raise the max. to {:,}'.format(min(_INT_MAX, int(est['ts'] * 1.1))))
        self.raise_max.setEnabled(not custom)
        self.raise_max.setToolTip('A custom excitation is sampled for the max. timesteps of the setup, '
                                  'they cannot be raised' if custom else '')
        self.runout.show()
        self.raise_max.show()


class RunWindow(QMainWindow):
    """ RunWindow(rc, close=False, echo=False)

    :class:`RunPanel` in a window of its own; with `close` it closes when the
    run ends. Closing it during a run asks: Stop, Kill or Cancel.
    """
    closed = Signal()
    SETTINGS = ('openEMS', 'openems-run')

    def __init__(self, rc, close=False, echo=False):
        super().__init__()
        self.panel = RunPanel(rc, self, echo=echo)
        self.setCentralWidget(self.panel)
        self.setWindowTitle('openEMS run - ' + os.path.basename(rc.xml))
        self.close_at_end = close
        self.panel.finished.connect(self._Finished)
        self._settings = QSettings(*self.SETTINGS)
        geom = self._settings.value('geometry')
        if geom is not None:
            self.restoreGeometry(geom)
        else:
            self.resize(900, 750)

    def _Finished(self, outcome):
        if self.close_at_end or self.panel._close_after:
            self.close()

    def closeEvent(self, event):
        if not self.panel.AskClose():
            event.ignore()
            return
        if self.panel.Running():
            # Stop chosen: close once the results are written
            event.ignore()
            return
        self._settings.setValue('geometry', self.saveGeometry())
        self.panel.timer.stop()
        super().closeEvent(event)
        self.closed.emit()


def ViewerWindowClass(rc, on_finished=None, on_fd_dump=None, echo=True):
    """ ViewerWindowClass(rc, on_finished=None, on_fd_dump=None, echo=True)

    A viewer window class (for ``Viewer.Show(window_class=...)``) with the
    :class:`RunPanel` of `rc` as the dock "Simulation"; the run starts when
    the window opens. `on_finished(outcome)` and `on_fd_dump(ts)` are called
    in the GUI thread. Closing it during the run asks as :class:`RunWindow`
    does.
    """
    from CSXCAD.Viewer.GUI.MainWindow import MainWindow

    class RunViewerWindow(MainWindow):
        TITLE = 'openEMS'
        SETTINGS = ('openEMS', 'openems-view-run')

        def Customize(self):
            self.run_panel = RunPanel(rc, self, echo=echo)
            self.AddDock('run', 'Simulation', self.run_panel, Qt.DockWidgetArea.BottomDockWidgetArea)
            self.run_panel.finished.connect(self._RunFinished)
            if on_fd_dump is not None:
                self.run_panel.fdDumped.connect(on_fd_dump)

        def Start(self):
            super().Start()
            self._previous_sigint = StopOnCtrlC(self.run_panel)
            self.run_panel.Start()

        def _RunFinished(self, outcome):
            if on_finished is not None:
                on_finished(outcome)
            if self.run_panel._close_after:
                self.close()

        def closeEvent(self, event):
            if not self.run_panel.AskClose() or self.run_panel.Running():
                event.ignore()   # Cancel, or Stop: closes once the results are written
                return
            self.run_panel.timer.stop()
            if getattr(self, '_previous_sigint', None) is not None:
                signal.signal(signal.SIGINT, self._previous_sigint)
            super().closeEvent(event)

    return RunViewerWindow


def StopOnCtrlC(panel):
    """ StopOnCtrlC(panel)

    Ctrl-C in the terminal stops the run of `panel`, a second one kills it,
    while the Qt event loop runs (the poll timer gives Python the chance).
    Returns the previous handler for :func:`signal.signal`, or None.
    """
    interrupts = []

    def on_sigint(signum, frame):
        interrupts.append(1)
        if len(interrupts) == 1:
            sys.stderr.write('\nStopping the simulation; Ctrl-C again kills it\n')
            panel.Stop()
        else:
            panel.Kill()
    try:
        return signal.signal(signal.SIGINT, on_sigint)
    except ValueError:   # not in the main thread
        return None


def RunWindowed(rc, close=False, echo=True, name='openems-run'):
    """ RunWindowed(rc, close=False, echo=True, name='openems-run')

    Run `rc` (a :class:`openEMS.run.RunControl`) in a :class:`RunWindow`
    until the window is closed (with `close`: until the run ends). With
    `echo` the output also goes to the terminal, where Ctrl-C stops the run
    and a second one kills it, and a last line "`name`: how it ended".
    Returns the exit status of ``openems-run``.
    """
    from CSXCAD.Viewer.GUI import GetApp
    GetApp()
    win = RunWindow(rc, close=close, echo=echo)
    win.show()
    win.panel.Start()
    previous = StopOnCtrlC(win.panel)
    loop = QEventLoop()
    win.closed.connect(loop.quit)
    try:
        if win.isVisible():
            loop.exec()
    finally:
        if previous is not None:
            signal.signal(signal.SIGINT, previous)
    # closed early by a kill: let the process end, collect the rest of its output
    if rc._proc is not None:
        deadline = time.time() + 30
        while rc.Poll(0.1) and time.time() < deadline:
            pass
    if echo:
        sys.stderr.write('{}: {}\n'.format(name, rc.state.EndText()))
    return run.ExitStatus(rc.state)
