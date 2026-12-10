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
The window of ``openems-run``: a running simulation, its progress, and in
tabs its console output, energy decay and time domain probes (the port
voltages and currents), with Stop, Kill, Dump FD now and new end criteria or
max. timesteps. :class:`RunPanel` is the widget, also docked in
``openems-view --run``; :func:`RunWindowed` shows it in a window of its own,
:func:`RunInViewer` in the window of a script's viewer.
Needs PySide6 and matplotlib, not VTK.
"""

import html
import os
import signal
import sys
import time

# matplotlib's Qt backend: the binding of the viewer (see CSXCAD.Viewer._PrepareQt)
os.environ.setdefault('QT_API', 'pyside6')

from PySide6.QtCore import Qt, QTimer, Signal, QSettings, QEventLoop, QObject, QEvent, QSize   # noqa: E402
from PySide6.QtGui import QFontDatabase                                 # noqa: E402
from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton,   # noqa: E402
                               QProgressBar, QPlainTextEdit, QSplitter, QDoubleSpinBox, QSpinBox,
                               QCheckBox, QMessageBox, QMainWindow, QFileDialog, QSizePolicy,
                               QTabWidget, QListWidget, QListWidgetItem, QGroupBox, QGridLayout,
                               QDialog, QDialogButtonBox, QToolButton, QStyle, QApplication)

import numpy as np   # noqa: E402

from openEMS import run   # noqa: E402

#: Excitation::CustomExcite, see the setup record
_CUSTOM_EXCITATION = 10
#: The run-out warning waits for this fraction of the max. timesteps: before,
#: e.g. while the excitation is still on, the estimate is rough
RUNOUT_AFTER = 0.5


#: the run panel's own icons, in the style of the viewer's
_ICON_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'icons')


def _Icon(name, fallback):
    """ The viewer's icon `name` (or an SVG path), tinted like its others,
    or Qt's standard icon `fallback` without the viewer (vtk). """
    try:
        from CSXCAD.Viewer.GUI.MainWindow import Icon
        icon = Icon(name)
    except ImportError:
        icon = None
    if icon is None or icon.isNull():
        icon = QApplication.style().standardIcon(fallback)
    return icon


def _Canvas(narrow):
    """ A matplotlib figure and its Qt canvas for a plot of the panel; the
    figure size is the canvas' size hint: `narrow` for a dock at the side. """
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    figure = Figure(figsize=(3.4, 2.5) if narrow else (5, 2.5), layout='constrained')
    canvas = FigureCanvasQTAgg(figure)
    canvas.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
    return figure, canvas


def _CritText(dB, none='none'):
    """ An end criteria for a message: `none` for None (run all timesteps). """
    return none if dB is None else '{:.1f} dB'.format(dB)


def _Level(line, stream):
    """ 'error', 'warning' or None for a console line. """
    low = line.lower()
    if 'error' in low:
        return 'error'
    if 'warning' in low or stream == 'stderr':
        return 'warning'
    return None


class DecayPlot(QWidget):
    """ The energy decay in dB over the timesteps, with the end criteria and
    the max. number of timesteps; dragging the end criteria line suggests a
    new one, shown as a line of its own until applied (:meth:`SetPending`). """
    endCriteriaDragged = Signal(float)

    def __init__(self, parent=None, narrow=False):
        super().__init__(parent)
        self.figure, self.canvas = _Canvas(narrow)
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
        # edited in the panel, not applied yet
        self.new_crit = self.ax.axhline(0, color='C1', ls=':', lw=2, label='new end criteria')
        self.new_crit.set_visible(False)
        self.new_max = self.ax.axvline(0, color='C1', ls=':', lw=2, label='new max. timesteps')
        self.new_max.set_visible(False)
        self._pending = {}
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
        new_mx = self._pending.get('max')
        if new_mx and new_mx < 4 * now:
            x_hi = max(x_hi, new_mx)
        self.ax.set_xlim(0, x_hi * 1.05)
        y = [d[1] for d in data]
        new_crit = self._pending.get('crit')
        y_lo = min(y + [c for c in (crit, new_crit) if c is not None] + [-10])
        self.ax.set_ylim(y_lo - 5, max(y + [0]) + 3)
        self.canvas.draw_idle()

    def SetPending(self, pending):
        """ SetPending(pending)

        Show the values edited but not applied yet: `pending` may hold
        ``'crit'`` (dB, None for no end criteria) and ``'max'``.
        """
        self._pending = dict(pending)
        new_crit = self._pending.get('crit')
        if not self._dragging:
            self.new_crit.set_visible(new_crit is not None)
            if new_crit is not None:
                self.new_crit.set_ydata([new_crit, new_crit])
        new_mx = self._pending.get('max')
        self.new_max.set_visible(bool(new_mx))
        if new_mx:
            self.new_max.set_xdata([new_mx, new_mx])
        self.canvas.draw_idle()

    def _GrabLine(self):
        """ The end criteria line to drag: the new one, if there is one. """
        return self.new_crit if self.new_crit.get_visible() else self.crit

    def _NearCriteria(self, event):
        line = self._GrabLine()
        if not line.get_visible() or event.inaxes is not self.ax or event.y is None:
            return False
        y = self.ax.transData.transform((0, line.get_ydata()[0]))[1]
        return abs(event.y - y) < 6

    def _OnPress(self, event):
        if event.button == 1 and self._NearCriteria(event):
            self._dragging = True

    def _OnMove(self, event):
        if self._dragging and event.inaxes is self.ax and event.ydata is not None:
            y = min(event.ydata, -0.1)
            self.new_crit.set_ydata([y, y])
            self.new_crit.set_visible(True)
            self.canvas.draw_idle()
        else:
            near = self._NearCriteria(event)
            self.canvas.setCursor(Qt.CursorShape.SizeVerCursor if near else Qt.CursorShape.ArrowCursor)

    def _OnRelease(self, event):
        if self._dragging:
            self._dragging = False
            if self.new_crit.get_visible():
                self.endCriteriaDragged.emit(round(float(self.new_crit.get_ydata()[0]), 1))


#: the axes of the probe plot, in this order: (label, unit)
_QUANTITIES = {'voltage': ('voltage', 'V'), 'current': ('current', 'A'),
               'E-field': ('E-field', 'V/m'), 'H-field': ('H-field', 'A/m'), 'other': ('other', '')}


def _TimeScale(t_max):
    """ (factor, unit) to show times up to `t_max` in s. """
    for factor, prefix in ((1e-15, 'f'), (1e-12, 'p'), (1e-9, 'n'), (1e-6, '\u00b5'), (1e-3, 'm')):
        if t_max < 1000 * factor:
            return factor, prefix + 's'
    return 1.0, 's'


def _Envelope(t, y, buckets=2000):
    """ At most about 2 * `buckets` points of the curve (t, y) with its
    envelope: the min. and the max. of each bucket, in their order. """
    if len(t) <= 2 * buckets:
        return t, y
    k = len(t) // buckets
    m = k * buckets
    tb, yb = t[:m].reshape(buckets, k), y[:m].reshape(buckets, k)
    i_min, i_max = np.nanargmin(yb, axis=1), np.nanargmax(yb, axis=1)
    rows = np.arange(buckets)
    first, second = np.minimum(i_min, i_max), np.maximum(i_min, i_max)
    tt = np.column_stack([tb[rows, first], tb[rows, second]]).ravel()
    yy = np.column_stack([yb[rows, first], yb[rows, second]]).ravel()
    return np.concatenate([tt, t[m:]]), np.concatenate([yy, y[m:]])


class ProbePlot(QWidget):
    """ ProbePlot(parent=None, narrow=False)

    The time domain probes of a run while openEMS writes them
    (:class:`openEMS.run.ProbeFile`): a list to choose them, at first the
    voltages (`narrow`: above the plot), and an axis for each quantity. """
    #: the most voltage probes shown at first
    MAX_DEFAULT = 8

    def __init__(self, parent=None, narrow=False):
        super().__init__(parent)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        # narrow: the list above the plot
        split = QSplitter(Qt.Orientation.Vertical if narrow else Qt.Orientation.Horizontal)
        self.list = QListWidget()
        self.list.setToolTip('The time domain probes of the simulation, check those to plot')
        self.list.itemChanged.connect(self._Changed)
        split.addWidget(self.list)
        self.figure, self.canvas = _Canvas(narrow)
        split.addWidget(self.canvas)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        split.setSizes([100, 400] if narrow else [170, 600])
        layout.addWidget(split)
        self.probes = []      # ProbeFile, in the order of the list
        self._lines = []      # (ProbeFile, column, Line2D)
        self._axes = []
        self._relayout = True
        self._empty = 'No time domain probes reported (yet).'

    def SetProbes(self, probes, empty=None):
        """ SetProbes(probes, empty=None)

        Show the list `probes` (:class:`openEMS.run.ProbeFile`), which only
        grows; `empty` is the text while there are none.
        """
        if empty is not None and empty != self._empty:
            self._empty = empty
            self._relayout = True
        new = probes[len(self.probes):]
        if not new:
            return
        voltages = sum(1 for p in self.probes if p.quantity == 'voltage')
        self.list.blockSignals(True)
        for pf in new:
            item = QListWidgetItem(pf.name)
            item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            show = pf.quantity == 'voltage' and voltages < self.MAX_DEFAULT
            voltages += pf.quantity == 'voltage'
            item.setCheckState(Qt.CheckState.Checked if show else Qt.CheckState.Unchecked)
            item.setToolTip('{}: {}'.format(pf.quantity, ', '.join(pf.columns)))
            self.list.addItem(item)
            self.probes.append(pf)
        if not self.Checked():   # no voltages: the first few of what there is
            for i in range(min(4, self.list.count())):
                self.list.item(i).setCheckState(Qt.CheckState.Checked)
        self.list.blockSignals(False)
        self._relayout = True

    def Checked(self):
        """ The :class:`openEMS.run.ProbeFile` checked in the list. """
        return [pf for i, pf in enumerate(self.probes)
                if self.list.item(i).checkState() == Qt.CheckState.Checked]

    def SetChecked(self, names):
        """ Check the probes named in `names`, uncheck the others. """
        self.list.blockSignals(True)
        for i, pf in enumerate(self.probes):
            self.list.item(i).setCheckState(Qt.CheckState.Checked if pf.name in names
                                            else Qt.CheckState.Unchecked)
        self.list.blockSignals(False)
        self._Changed()

    def _Changed(self, *args):
        self._relayout = True
        self.Update()

    def Update(self):
        """ Read the new samples of the checked probes and draw them. """
        checked = self.Checked()
        new = False
        for pf in checked:
            if pf.Read():
                new = True
        if self._relayout:
            self._Layout(checked)
            new = True
        if new:
            self._Draw()

    def _Layout(self, checked):
        self._relayout = False
        self.figure.clear()
        self._lines = []
        self._axes = []
        if not checked:
            text = self._empty if not self.probes else 'Check the probes to plot in the list.'
            self.figure.text(0.5, 0.5, text, ha='center', va='center', color='gray')
            return
        order = [q for q in _QUANTITIES if any(pf.quantity == q for pf in checked)]
        order += sorted(set(pf.quantity for pf in checked) - set(order))
        first = None
        for n, q in enumerate(order):
            ax = self.figure.add_subplot(len(order), 1, n + 1, sharex=first)
            first = first or ax
            label, unit = _QUANTITIES.get(q, (q, ''))
            ax.set_ylabel('{} ({})'.format(label, unit) if unit else label)
            ax.grid(True, alpha=0.3)
            for pf in checked:
                if pf.quantity != q:
                    continue
                # a voltage or current: the first column (a mode match has its purity next)
                columns = range(len(pf.columns)) if q in ('E-field', 'H-field', 'other') else [0]
                for c in columns:
                    name = pf.name if len(columns) == 1 else '{} {}'.format(pf.name, pf.columns[c].split('/')[0])
                    line, = ax.plot([], [], label=name, lw=1)
                    self._lines.append((pf, c, line))
            if len(ax.lines) <= 12:
                ax.legend(loc='upper right', fontsize='small')
            if n < len(order) - 1:
                ax.tick_params(labelbottom=False)
            self._axes.append(ax)

    def _Draw(self):
        t_max = max([pf.t[-1] for pf, c, line in self._lines if len(pf.t)] + [0.0])
        scale, unit = _TimeScale(t_max)
        for pf, c, line in self._lines:
            t, y = _Envelope(pf.t, pf.values[:, c])
            line.set_data(t / scale, y)
        for ax in self._axes:
            ax.relim()
            ax.autoscale_view()
        if self._axes:
            self._axes[-1].set_xlabel('time ({})'.format(unit))
            if t_max > 0:
                self._axes[-1].set_xlim(0, t_max / scale)
        self.canvas.draw_idle()


class RunPanel(QWidget):
    """ RunPanel(rc, parent=None, echo=False, narrow=False)

    The panel of a run: header, progress, a run-out warning, the buttons,
    and the tabs output, energy decay and probes; `narrow` arranges them for
    a dock at the side of a window (the button groups below one another).
    Drives the :class:`openEMS.run.RunControl`
    `rc` (started by :meth:`Start`) from a timer in the GUI thread. With
    `echo`, the console output goes to the terminal as well.
    """
    #: the run ended, with its outcome (ok, killed, error)
    finished = Signal(str)
    #: the frequency domain dumps were written on request, at a timestep
    fdDumped = Signal(int)
    #: a status record of the run (a dict, see :mod:`openEMS.run`)
    record = Signal(object)

    def __init__(self, rc, parent=None, echo=False, narrow=False):
        super().__init__(parent)
        self.rc = rc
        self.echo = echo
        self._lines = []           # (text, level) of the console
        self._last_draw = 0.0
        self._dirty = False
        self._emitted = False
        self._close_after = False  # stop asked by closing the window
        self._question = None      # the question shown, which the end of the run makes moot
        self._asking = None        # what it asks: 'close' or 'kill'

        self.header = QLabel()
        self.header.setTextFormat(Qt.TextFormat.RichText)
        self.header.setWordWrap(True)
        self.progress = QProgressBar()
        self.progress.setRange(0, 1000)
        self.progress.setFormat('%p%')
        self.stats = QLabel()
        # for a window that closes when the run ends (RunWindow shows it)
        self.keep_open = QCheckBox('Keep open')
        self.keep_open.setToolTip('Keep this window open when the run ends, to look at the output and the '
                                  'plots; what waits for the run goes on once it is closed')
        self.keep_open.hide()

        self.runout = QLabel()
        self.runout.setStyleSheet('color: #b35900;')
        self.runout.setWordWrap(True)
        self.raise_max = QPushButton()
        self.raise_max.clicked.connect(self._RaiseMax)
        self.runout.hide()
        self.raise_max.hide()

        def button(text, icon, fallback, tip, slot):
            """ A push button in the window, a square icon button in the narrow dock. """
            if narrow:
                b = QToolButton()
                b.setIcon(_Icon(icon, fallback))
                b.setIconSize(QSize(18, 18))
                b.setToolTip('{}: {}'.format(text, tip))
            else:
                b = QPushButton(text)
                b.setToolTip(tip)
            b.clicked.connect(slot)
            return b
        SP = QStyle.StandardPixmap
        self.stop_btn = button('Stop', 'stop', SP.SP_MediaStop,
                               'end the run, the results so far are written', self.Stop)
        self.kill_btn = button('Kill', os.path.join(_ICON_DIR, 'kill.svg'), SP.SP_BrowserStop,
                               'end the process at once, the results stay incomplete', self.AskKill)
        self.dump_btn = button('Dump FD now', 'save', SP.SP_DialogSaveButton,
                               'write the frequency domain field dumps with the results so far', self._DumpFD)
        # narrow: the end criteria and the max. timesteps in a dialog
        self.limits_btn = button('Run until', 'settings', SP.SP_FileDialogDetailedView,
                                 'the end criteria and the max. timesteps, to change while it runs',
                                 self.ShowLimits) if narrow else None
        # what the run works towards, edited together and sent on Apply
        self.limits = QGroupBox('Run until')
        self.limits.setToolTip('The run ends at the end criteria or the max. timesteps, whichever comes first; '
                               'edits reach openEMS on Apply')
        self.crit_none = QCheckBox('none')
        self.crit_none.setToolTip('No end criteria: run all timesteps')
        self.crit_spin = QDoubleSpinBox()
        self.crit_spin.setRange(-400.0, -0.1)
        self.crit_spin.setDecimals(1)
        self.crit_spin.setSuffix(' dB')
        self.crit_spin.valueChanged.connect(self._EndCriteriaEdited)
        self.crit_none.toggled.connect(self._EndCriteriaEdited)
        self.max_spin = QSpinBox()
        self.max_spin.setRange(1, run.MAX_TIMESTEPS)
        self.max_spin.setGroupSeparatorShown(True)
        self.max_spin.valueChanged.connect(self._MaxEdited)
        # the edits reach openEMS on Apply only
        self.apply_btn = QPushButton('Apply')
        self.apply_btn.setToolTip('Send the edited end criteria and max. timesteps to openEMS')
        self.apply_btn.clicked.connect(self.Apply)
        self.revert_btn = QPushButton('Revert')
        self.revert_btn.setToolTip('Back to the end criteria and max. timesteps openEMS works with')
        self.revert_btn.clicked.connect(self.Revert)
        self._edited = set()   # 'crit', 'max': fields edited since the last Apply
        self.message = QLabel()
        self.message.setWordWrap(True)

        self.tabs = QTabWidget()
        self.output_tab = QWidget()
        cl = QVBoxLayout(self.output_tab)
        cl.setContentsMargins(0, 0, 0, 0)
        bar = QHBoxLayout()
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
        self.plot = DecayPlot(narrow=narrow)
        self.plot.endCriteriaDragged.connect(self._CriteriaDragged)
        self.probe_plot = ProbePlot(narrow=narrow)
        self.tabs.addTab(self.output_tab, 'Output')
        self.tabs.addTab(self.plot, 'Energy decay')
        self.tabs.addTab(self.probe_plot, 'Probes')
        self.tabs.setCurrentWidget(self.plot)
        self.tabs.currentChanged.connect(lambda index: self._UpdateView(force=True))

        # the arrangement: wide for a window of its own, narrow for a dock at the side
        layout = QVBoxLayout(self)
        stats = QHBoxLayout()
        stats.addWidget(self.stats, 1)
        stats.addWidget(self.keep_open)
        warn = QHBoxLayout()
        warn.addWidget(self.runout, 1)
        warn.addWidget(self.raise_max)
        layout.addWidget(self.header)
        self._narrow = narrow
        self.limits_dialog = None
        if narrow:
            # square icon buttons next to the progress bar
            row = QHBoxLayout()
            row.addWidget(self.progress, 1)
            for b in (self.stop_btn, self.kill_btn, self.dump_btn, self.limits_btn):
                row.addWidget(b)
            layout.addLayout(row)
            # the stats wrap, rather than widen the side while the run goes on
            self.stats.setWordWrap(True)
            layout.addLayout(stats)
            # the end criteria and max. timesteps in a dialog: OK and Apply send them, Cancel drops them
            self.limits_dialog = QDialog(self)
            self.limits_dialog.setWindowTitle('Run until')
            self.limits.setTitle('')   # the dialog's
            dl = QVBoxLayout(self.limits_dialog)
            limits = QGridLayout(self.limits)
            limits.setHorizontalSpacing(12)
            limits.addWidget(QLabel('End criteria'), 0, 0)
            limits.addWidget(self.crit_spin, 0, 1)
            limits.addWidget(self.crit_none, 0, 2)
            limits.addWidget(QLabel('Max. timesteps'), 1, 0)
            limits.addWidget(self.max_spin, 1, 1, 1, 2)
            dl.addWidget(self.limits)
            box = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Apply
                                   | QDialogButtonBox.StandardButton.Cancel)
            # its Apply is the panel's; Revert stays hidden, Cancel does it
            self.apply_btn.deleteLater()
            self.apply_btn = box.button(QDialogButtonBox.StandardButton.Apply)
            self.apply_btn.setToolTip('Send the edited end criteria and max. timesteps to openEMS')
            self.apply_btn.clicked.connect(self.Apply)
            self.revert_btn.setParent(self.limits_dialog)
            self.revert_btn.hide()
            box.accepted.connect(self._LimitsOK)
            box.rejected.connect(self.limits_dialog.reject)
            self.limits_dialog.rejected.connect(self.Revert)
            dl.addWidget(box)
            layout.addLayout(warn)
        else:
            layout.addWidget(self.progress)
            layout.addLayout(stats)
            actions = QGroupBox('Simulation')
            al = QHBoxLayout(actions)
            for b in (self.stop_btn, self.kill_btn, self.dump_btn):
                al.addWidget(b)
            # the groups side by side, the fields in one row
            limits = QHBoxLayout(self.limits)
            limits.addWidget(QLabel('End criteria'))
            limits.addWidget(self.crit_spin)
            limits.addWidget(self.crit_none)
            limits.addSpacing(12)
            limits.addWidget(QLabel('Max. timesteps'))
            limits.addWidget(self.max_spin)
            limits.addSpacing(12)
            limits.addWidget(self.apply_btn)
            limits.addWidget(self.revert_btn)
            controls = QHBoxLayout()
            controls.addWidget(actions)
            controls.addWidget(self.limits)
            controls.addStretch(1)
            layout.addLayout(warn)
            layout.addLayout(controls)
        layout.addWidget(self.message)
        layout.addWidget(self.tabs, 1)
        self._warnings = 0
        self._errors = 0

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
        if not self.rc.Started():
            self.rc.Start()
        if self.Attached():
            runner = getattr(self.rc, 'runner', None) or {}
            self._Message('Watching a run started by pid {} on {} at {}: closing leaves it running.'.format(
                runner.get('pid'), runner.get('host'),
                time.strftime('%H:%M:%S', time.localtime(runner.get('started') or 0))))
        self.timer.start()

    def Running(self):
        return not self.rc.state.Finished()

    def Attached(self):
        """ Whether the run was started elsewhere (:class:`openEMS.run.AttachedRun`):
        closing the panel's window leaves it running. """
        return bool(getattr(self.rc, 'attached', False))

    #: the names of the tabs, for :meth:`SetTab`
    TABS = ('output', 'decay', 'probes')

    def SetTab(self, name):
        """ Show the tab `name` (see :attr:`TABS`); another value is ignored,
        so a stored setting may be passed as it is. """
        if name in self.TABS:
            self.tabs.setCurrentIndex(self.TABS.index(name))

    def Tab(self):
        """ The name of the tab shown. """
        return self.TABS[self.tabs.currentIndex()]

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
        """ Kill the run if the user says so. """
        if not self.Running():
            return
        box = QMessageBox(QMessageBox.Icon.Question, 'Kill the simulation',
                          'End the simulation process at once? The results stay incomplete; '
                          'Stop ends it with the results so far written.',
                          QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No, self)
        if self._Ask(box, 'kill') is box.button(QMessageBox.StandardButton.Yes):
            self.Kill()

    def _Ask(self, box, what):
        """ Show the question `box` (about `what`: 'close' or 'kill') and
        return the button clicked; it goes away by itself when the run ends
        meanwhile (:meth:`_Tick`). """
        self._question, self._asking = box, what
        try:
            box.exec()
        finally:
            self._question, self._asking = None, None
        return box.clickedButton()

    def Kill(self):
        if self.Running():
            self._Message('Killed.')
            self.rc.Kill()

    def SetEndCriteria(self, dB):
        """ New end criteria in dB, None: run all timesteps; sent at once. """
        if self.rc.SetEndCriteria(dB):
            self._Message('End criteria: {}'.format(_CritText(dB)))

    def SetMaxTimesteps(self, n):
        """ New max. number of timesteps; sent at once. """
        if self.rc.SetMaxTimesteps(n):
            self._Message('Max. timesteps: {:,}'.format(int(n)))

    def Pending(self):
        """ The edits not applied yet: ``'crit'`` (dB, None for no end
        criteria) and ``'max'``, for the fields that differ from what openEMS
        works with. """
        st = self.rc.state
        pending = {}
        if not self._InLoop():
            return pending
        if 'crit' in self._edited:
            crit = None if self.crit_none.isChecked() else round(self.crit_spin.value(), 1)
            now = st.end_criteria_dB
            if (crit is None) != (now is None) or (crit is not None and abs(crit - now) > 0.05):
                pending['crit'] = crit
        if 'max' in self._edited and self.max_spin.value() != st.max_timesteps:
            pending['max'] = self.max_spin.value()
        return pending

    def Apply(self):
        """ Send the edited end criteria and max. timesteps to openEMS. """
        pending = self.Pending()
        self._edited.clear()
        sent = []
        if 'crit' in pending and self.rc.SetEndCriteria(pending['crit']):
            sent.append('end criteria ' + _CritText(pending['crit']))
        if 'max' in pending and self.rc.SetMaxTimesteps(pending['max']):
            sent.append('max. timesteps {:,}'.format(pending['max']))
        if sent:
            self._Message('New ' + ', '.join(sent))
        self._ShowPending()

    def Revert(self):
        """ Drop the edits: the fields show what openEMS works with. """
        self._edited.clear()
        self._SyncFields()
        self._ShowPending()

    def ShowLimits(self):
        """ Narrow: the dialog with the end criteria and the max. timesteps. """
        if self.limits_dialog is not None and self._InLoop():
            self.limits_dialog.show()
            self.limits_dialog.raise_()
            self.limits_dialog.activateWindow()

    def _LimitsOK(self):
        self.Apply()
        self.limits_dialog.accept()

    def AskClose(self):
        """ Whether the window holding the panel may close: during a run the
        user chooses Stop (the window closes once the results are written),
        Kill or Cancel. When the run ends meanwhile, the question goes away
        unanswered: the window does what it does at the end of a run (closes
        with it, or stays, e.g. with Keep open). """
        if self._asking == 'close':
            return False   # asked already, that answer decides
        if not self.Running() or self.Attached():
            return True
        box = QMessageBox(self)
        box.setWindowTitle('The simulation is running')
        box.setText('The simulation is still running.')
        box.setInformativeText('Stop: end it with the results so far written, then close.\n'
                               'Kill: end it at once, the results stay incomplete.')
        stop = box.addButton('Stop', QMessageBox.ButtonRole.AcceptRole)
        kill = box.addButton('Kill', QMessageBox.ButtonRole.DestructiveRole)
        box.addButton(QMessageBox.StandardButton.Cancel)
        clicked = self._Ask(box, 'close')
        if clicked is kill:
            self.Kill()
            return True
        if clicked is stop and self.Running():
            self._close_after = True
            self.Stop()
        return False   # Cancel, Stop (closes once written), or gone with the end of the run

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
                self.tabs.setCurrentWidget(self.output_tab)
            else:
                self._Message('')
            self._UpdateView(force=True)
            self._Enable()
            self.keep_open.setEnabled(False)
            if self._question is not None:
                # Stop or Kill? moot now, unanswered; the window closes at the end or stays
                self._question.reject()
            self.finished.emit(self.rc.state.Outcome())

    def _OnText(self, line, stream):
        level = _Level(line, stream)
        self._lines.append((line, level))
        if level == 'error':
            self._errors += 1
        elif level == 'warning':
            self._warnings += 1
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
            self._SyncFields()   # back to what openEMS works with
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
        self.record.emit(rec)

    def _Message(self, text, error=False):
        self.message.setStyleSheet('color: #c00000;' if error else '')
        self.message.setText(text)

    def _SyncFields(self):
        """ The fields not edited show what openEMS works with. """
        st = self.rc.state
        for widget, val, key in ((self.crit_spin, st.end_criteria_dB, 'crit'),
                                 (self.max_spin, st.max_timesteps, 'max')):
            if val is not None and key not in self._edited:
                widget.blockSignals(True)
                widget.setValue(val)
                widget.blockSignals(False)
        if 'crit' not in self._edited:
            self.crit_none.blockSignals(True)
            self.crit_none.setChecked(st.setup is not None and st.end_criteria_dB is None)
            self.crit_none.blockSignals(False)
        self.crit_spin.setEnabled(self._InLoop() and not self.crit_none.isChecked())
        if self.limits_btn is not None and st.setup is not None:
            self.limits_btn.setToolTip('Run until: end criteria {} or {:,} timesteps; click to change'.format(
                _CritText(st.end_criteria_dB), st.max_timesteps or 0))
        self._ShowPending()

    def _ShowPending(self):
        """ Edits not applied yet: in bold, as lines of their own in the plot,
        Apply and Revert enabled. """
        pending = self.Pending()
        for widget, key in ((self.crit_spin, 'crit'), (self.crit_none, 'crit'), (self.max_spin, 'max')):
            font = widget.font()
            if font.bold() != (key in pending):
                font.setBold(key in pending)
                widget.setFont(font)
        self.apply_btn.setEnabled(bool(pending))
        self.revert_btn.setEnabled(bool(self._edited) and self._InLoop())
        self.plot.SetPending(pending)

    def _InLoop(self):
        st = self.rc.state
        return self.Running() and st.setup is not None and st.phase not in ('postprocess', 'done')

    def _Enable(self):
        running = self.Running()
        loop = self._InLoop()
        self.stop_btn.setEnabled(running and self.rc.Started())
        self.kill_btn.setEnabled(running and self.rc.Started())
        self.dump_btn.setEnabled(loop)
        self.crit_none.setEnabled(loop)
        self.crit_spin.setEnabled(loop and not self.crit_none.isChecked())
        self.max_spin.setEnabled(loop)
        if self.limits_btn is not None:
            self.limits_btn.setEnabled(loop)
        if not loop:
            self.runout.hide()
            self.raise_max.hide()
            self._edited.clear()
            if self.limits_dialog is not None and self.limits_dialog.isVisible():
                self.limits_dialog.reject()
        self._ShowPending()

    def _EndCriteriaEdited(self, *args):
        if not self._InLoop():
            return
        self.crit_spin.setEnabled(not self.crit_none.isChecked())
        self._edited.add('crit')
        self._ShowPending()

    def _MaxEdited(self, value):
        if self._InLoop():
            self._edited.add('max')
            self._ShowPending()

    def _CriteriaDragged(self, dB):
        """ The end criteria line dragged in the plot: an edit, as in the field. """
        if not self._InLoop():
            self.plot.SetPending({})
            return
        self.crit_none.blockSignals(True)
        self.crit_none.setChecked(False)
        self.crit_none.blockSignals(False)
        self.crit_spin.blockSignals(True)
        self.crit_spin.setValue(dB)
        self.crit_spin.blockSignals(False)
        self._EndCriteriaEdited()
        self.ShowLimits()   # narrow: Apply is in the dialog

    def _DumpFD(self):
        if self.rc.DumpFD():
            self._Message('Writing the frequency domain dumps...')

    def _RaiseMax(self):
        est = self.rc.state.DecayEstimate()
        if est is not None:
            # a little more than the estimate, which is a straight line through a wavy curve;
            # an explicit action: sent at once, replacing an edit of the field
            self._edited.discard('max')
            self.SetMaxTimesteps(min(run.MAX_TIMESTEPS, int(est['ts'] * 1.1)))
            self._ShowPending()

    def _SaveLog(self):
        name, _ = QFileDialog.getSaveFileName(self, 'Save the output',
                                              os.path.join(self.rc.sim_path, 'openEMS_output.txt'),
                                              'Text files (*.txt);;All files (*)')
        if name:
            try:
                with open(name, 'w') as f:
                    f.write('\n'.join(line for line, _ in self._lines) + '\n')
            except OSError as err:
                QMessageBox.critical(self, 'Save the output', '{}: {}'.format(name, err.strerror or err))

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
        title = 'Output'
        if self._errors or self._warnings:
            counts = [(self._errors, 'error'), (self._warnings, 'warning')]
            title += ' ({})'.format(', '.join('{} {}{}'.format(n, what, 's' if n > 1 else '')
                                              for n, what in counts if n))
        if self.tabs.tabText(0) != title:
            self.tabs.setTabText(0, title)
        # the plots cost: the one shown, at most twice a second
        if force or now - self._last_draw > 0.5:
            self._last_draw = now
            if self.tabs.currentWidget() is self.plot:
                self.plot.Update(st)
            elif self.tabs.currentWidget() is self.probe_plot:
                after_run = st.Finished() or st.phase in ('postprocess', 'done')
                self.probe_plot.SetProbes(self.rc.Probes(), empty='This simulation has no time domain probes.'
                                          if after_run else None)
                self.probe_plot.Update()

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
        ts = (st.progress or {}).get('ts') or 0
        if est is not None and not est['stalled'] and ts < RUNOUT_AFTER * (st.max_timesteps or 0):
            est = None   # too early to say the max. timesteps are too few, see RUNOUT_AFTER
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
        self.raise_max.setText('Raise the max. to {:,}'.format(min(run.MAX_TIMESTEPS, int(est['ts'] * 1.1))))
        self.raise_max.setEnabled(not custom)
        self.raise_max.setToolTip('A custom excitation is sampled for the max. timesteps of the setup, '
                                  'they cannot be raised' if custom else '')
        self.runout.show()
        self.raise_max.show()


class RunWindow(QMainWindow):
    """ RunWindow(rc, close=False, echo=False)

    :class:`RunPanel` in a window of its own; with `close` it closes when the
    run ends, unless "Keep open" is checked. Closing it during a run asks:
    Stop, Kill or Cancel.
    """
    closed = Signal()
    SETTINGS = ('openEMS', 'openems-run')

    def __init__(self, rc, close=False, echo=False):
        super().__init__()
        self.panel = RunPanel(rc, self, echo=echo)
        self.setCentralWidget(self.panel)
        self.setWindowTitle('openEMS run - ' + os.path.basename(rc.xml))
        self.close_at_end = close
        self.panel.keep_open.setVisible(close)
        self.panel.finished.connect(self._Finished)
        self._settings = QSettings(*self.SETTINGS)
        geom = self._settings.value('geometry')
        if geom is not None:
            self.restoreGeometry(geom)
        else:
            self.resize(900, 750)
        self.panel.SetTab(self._settings.value('tab'))

    def _Finished(self, outcome):
        if self.panel._close_after or (self.close_at_end and not self.panel.keep_open.isChecked()):
            # later: inside a close in progress (its question gone with the end of the run)
            # Qt ignores a close
            QTimer.singleShot(0, self.close)
        elif self.close_at_end and not self.panel.message.text():
            self.panel._Message('Kept open: what waits for the run goes on once this window is closed.')

    def closeEvent(self, event):
        if not self.panel.AskClose():
            event.ignore()
            return
        if self.panel.Running() and not self.panel.Attached():
            # Stop chosen: close once the results are written
            event.ignore()
            return
        self._settings.setValue('geometry', self.saveGeometry())
        self._settings.setValue('tab', self.panel.Tab())
        self.panel.timer.stop()
        super().closeEvent(event)
        self.closed.emit()


def StopOnCtrlC(panel):
    """ StopOnCtrlC(panel)

    Ctrl-C in the terminal stops the run of `panel`, a second one kills it,
    while the Qt event loop runs (the poll timer gives Python the chance).
    A run started elsewhere goes on: Ctrl-C closes the window. Returns the
    previous handler for :func:`signal.signal`, or None.
    """
    interrupts = []

    def on_sigint(signum, frame):
        if panel.Attached():
            panel.window().close()
            return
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


def _InSavedLayout(win, dock):
    """ Whether the window layout of `win` saved before has a place for
    `dock`: Qt keeps the object names in it (UTF-16). """
    state = win._settings.value('window_state')
    try:
        data = bytes(state) if state is not None else b''
    except TypeError:
        data = b''
    return dock.objectName().encode('utf-16-be') in data


def _PlaceSideDock(win, dock):
    """ `dock` where the saved layout of `win` has it, else stacked with the
    info as a tab, wherever that is (at first at the left below the
    structure); raised either way. """
    if _InSavedLayout(win, dock):
        # the saved layout again, now with the dock: restoreDockWidget() for a dock added
        # after it claims success but loses a stacking (the dock went below the info).
        # It was saved with the view's controls shown: hidden again after it while a
        # figure is in front
        hidden = not getattr(win, '_view_in_front', True)
        if hidden:
            win._SetViewControls(True)
        win.restoreState(win._settings.value('window_state'))
        if hidden:
            win._SetViewControls(False)
    else:
        info = getattr(win, 'dock_info', None)
        if info is not None and not info.isFloating():
            win.tabifyDockWidget(info, dock)
        _ShareSide(win, dock)
    dock.show()
    dock.raise_()


def _AddSideDock(win, panel):
    """ The dock "Simulation" with `panel` in the open viewer window `win`. """
    dock = win.AddDock('simulation', 'Simulation', panel, Qt.DockWidgetArea.LeftDockWidgetArea)
    _PlaceSideDock(win, dock)
    return dock


def _ShareSide(win, dock):
    """ The side of `win` with `dock`: as wide as its panel asks for, the
    structure and `dock` (with what is stacked with it) about 3 : 7 of its
    height. """
    area = win.dockWidgetArea(dock)
    if area not in (Qt.DockWidgetArea.LeftDockWidgetArea, Qt.DockWidgetArea.RightDockWidgetArea):
        return
    tree = getattr(win, 'dock_tree', None)
    if tree is not None and win.dockWidgetArea(tree) == area and not tree.isFloating() \
            and tree not in win.tabifiedDockWidgets(dock):
        h = max(win.height(), 600)
        win.resizeDocks([tree, dock], [int(h * 0.3), int(h * 0.7)], Qt.Orientation.Vertical)
    win.resizeDocks([dock], [dock.widget().sizeHint().width()], Qt.Orientation.Horizontal)


class _CloseGuard(QObject):
    """ On the window of a viewer running a simulation in its dock: closing
    it during the run asks as :class:`RunWindow` does, and the tab shown is
    remembered. """
    def __init__(self, panel, win):
        super().__init__(win)
        self.panel = panel
        self.win = win
        panel.finished.connect(self._Finished)

    def eventFilter(self, obj, event):
        if obj is self.win and event.type() == QEvent.Type.Close:
            if self.panel.Running() and not self.panel.Attached() \
                    and (not self.panel.AskClose() or self.panel.Running()):
                event.ignore()   # Cancel, or Stop: closes once the results are written
                return True
            self.win._settings.setValue('run_tab', self.panel.Tab())
        return False

    def _Finished(self, outcome):
        if self.panel._close_after:
            QTimer.singleShot(0, self.win.close)   # see RunWindow._Finished

    def Remove(self):
        self.win.removeEventFilter(self)
        self.deleteLater()


def RunInViewer(rc, viewer, echo=True, name='Run', on_fd_dump=None):
    """ RunInViewer(rc, viewer, echo=True, name='Run', on_fd_dump=None)

    Run `rc` (a :class:`openEMS.run.RunControl`) in the dock "Simulation" of
    the window of `viewer` (a :class:`CSXCAD.Viewer.Viewer`, its window
    opened if it is not open yet) until the run ends; the metal edges of
    ``--debug-PEC`` show up in it once written. The window stays
    open, also after a kill or an error (the script stops then, the window
    stays until it is closed):
    a script adds its results to `viewer` and shows them with
    ``viewer.Show()``, in this window. Closing it during the run asks as
    :class:`RunWindow` does; with `echo` the output also goes to the terminal,
    where Ctrl-C stops the run and a second one kills it, and a last line
    "`name`: how it ended". `on_fd_dump(ts)` is called when the frequency
    domain dumps were written on request. Returns the exit status of
    ``openems-run``.
    """
    from CSXCAD.Viewer import GUI
    GUI.GetApp()
    win = GUI.OpenWindow(viewer)
    if win is None:
        if viewer.GetCSX() is not None:
            viewer.Update(render=False)   # as Show() does
        GUI.ShowGUI(viewer, block=False)
        win = GUI.OpenWindow(viewer)
    panel = RunPanel(rc, win, echo=echo, narrow=True)
    dock = getattr(win, 'dock_simulation', None)
    if dock is None:
        dock = _AddSideDock(win, panel)
        panel.SetTab(win._settings.value('run_tab'))
    else:   # a run before in this window
        old = dock.widget()
        panel.SetTab(old.Tab())
        if getattr(old, '_guard', None) is not None:
            old._guard.Remove()
        dock.setWidget(panel)
        old.deleteLater()
    dock.show()
    dock.raise_()
    panel._guard = _CloseGuard(panel, win)
    win.installEventFilter(panel._guard)

    def on_record(rec):
        # the setup done: the metal edges of debug_PEC are written, shown at once
        if rec.get('rec') == 'phase' and rec.get('phase') == 'run':
            from openEMS.Viewer.CLI import ShowDebugFiles
            ShowDebugFiles(viewer, rc.sim_path, since=rc.state.started)
    panel.record.connect(on_record)
    if on_fd_dump is not None:
        panel.fdDumped.connect(on_fd_dump)
    loop = QEventLoop()
    panel.finished.connect(loop.quit)
    win.closed.connect(loop.quit)   # closed with Kill
    try:
        panel.Start()
    except Exception:
        # never started (a run going on there, the process not started):
        # no guard asking to stop it, the window as it was
        panel._guard.Remove()
        panel._guard = None
        win.closed.disconnect(loop.quit)
        panel._Message('The run did not start.', error=True)
        raise
    previous = StopOnCtrlC(panel)
    try:
        if panel.Running():
            loop.exec()
    finally:
        if previous is not None:
            signal.signal(signal.SIGINT, previous)
        try:
            win.closed.disconnect(loop.quit)
        except (RuntimeError, TypeError):
            pass
    _Drain(rc, echo, name)
    outcome = rc.state.Outcome()
    from shiboken6 import isValid
    if outcome == 'running' or not isValid(panel):   # watched only, or the window closed (and freed)
        return run.ExitStatus(rc.state)
    if outcome == 'ok' and not panel.message.text():
        panel._Message('The run has ended; its results are added to this window.')
    if outcome in ('killed', 'error') and _IsOpen(win):
        _WaitForClose(win, panel, outcome)
    QApplication.processEvents()   # painted before the script goes on
    return run.ExitStatus(rc.state)


def _IsOpen(win):
    """ Whether the window `win` is shown: a closed viewer window is deleted. """
    from shiboken6 import isValid
    return isValid(win) and win.isVisible()


def _WaitForClose(win, panel, outcome):
    """ A run in the viewer window `win` killed or failed: the script stops
    (``Run()`` raises), so the window stays open with the output and the
    plots until it is closed (or Ctrl-C in the terminal). """
    text = 'Killed, the results stay incomplete.' if outcome == 'killed' else panel.message.text()
    panel._Message(text + '\nThe script stops here: it ends when this window is closed.',
                   error=outcome == 'error')
    loop = QEventLoop()
    win.closed.connect(loop.quit)
    tick = QTimer()   # lets Python see Ctrl-C while Qt waits
    tick.timeout.connect(lambda: None)
    tick.start(200)
    previous = None
    try:
        previous = signal.signal(signal.SIGINT, lambda signum, frame: win.close())
    except ValueError:   # not in the main thread
        pass
    try:
        if _IsOpen(win):
            loop.exec()
    finally:
        tick.stop()
        if previous is not None:
            signal.signal(signal.SIGINT, previous)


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
        if _IsOpen(win):
            loop.exec()
    finally:
        if previous is not None:
            signal.signal(signal.SIGINT, previous)
    _Drain(rc, echo, name)
    return run.ExitStatus(rc.state)


def _Drain(rc, echo, name):
    """ After the event loop of a run: let a process killed or closed early
    end, collect the rest of its output; with `echo` the line "`name`: how
    it ended" in the terminal. A run started elsewhere goes on. """
    if rc.attached:
        rc.Poll()
    elif rc.Started():
        deadline = time.time() + 30
        while rc.Poll(0.1) and time.time() < deadline:
            pass
    if echo:
        if rc.state.Finished():
            sys.stderr.write('{}: {}\n'.format(name, rc.state.EndText()))
        else:
            sys.stderr.write('{}: stopped watching, the run goes on in {}\n'.format(name, rc.sim_path))
