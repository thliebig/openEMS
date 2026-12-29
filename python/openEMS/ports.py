# -*- coding: utf-8 -*-
#
# Copyright (C) 2015,20016 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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
from __future__ import absolute_import

import os
import warnings
import numpy as np

from typing import TYPE_CHECKING, Optional, Sequence, List, Union

from CSXCAD import ContinuousStructure
from CSXCAD.CSProperties import CSProperties

if TYPE_CHECKING:
    from openEMS._types import (ComplexArray, Direction, FloatArray, Frequencies, Impedance,
                                ModeFunction, PathLike, SignalType, Vec3)
from CSXCAD.Utilities import CheckNyDir
from CSXCAD.CSRectGrid import CoordinateSystem
from CSXCAD.CSProperties import CSPropProbeBox, CSPropDumpBox
from openEMS import utilities
from openEMS.utilities import _format

from openEMS.physical_constants import *

def _load_ui_file(filepath):
    """Read an openEMS probe output file in a single pass.

    Returns (data, col_names) where data is a float64 array of shape (N, ncols)
    and col_names is the list of column-name strings from the last header line
    (e.g. ['t/s', 'voltage', 'mode_purity']), or None if no header was found.
    """
    comments = []
    rows = []
    with open(filepath) as f:
        for line in f:
            if line.startswith('%'):
                comments.append(line[1:].strip())
            else:
                s = line.strip()
                if s:
                    rows.append(s.split())
    col_names = comments[-1].split() if comments else None
    if col_names is not None and col_names[0] != 't/s':
        raise ValueError('{}: unexpected first column "{}", expected "t/s"'.format(filepath, col_names[0]))
    return np.array(rows, dtype=np.double), col_names


class UI_data:
    """
    Time signals of probe files and their spectra.

    Parameters
    ----------
    fns : str or list of str
        Probe file names in `path`.
    path : str
        Simulation directory.
    freq : float or sequence of float
        Frequencies to evaluate, in Hz.
    signal_type : {'pulse', 'periodic'}, optional
        See :func:`openEMS.utilities.DFT_time2freq`.

    Attributes
    ----------
    ui_time, ui_val : list of array
        Per file: time in s and the value there.
    ui_f_val : list of array
        Per file: the spectrum at `freq`.
    """
    def __init__(self, fns: Union[str, Sequence[str]], path: 'PathLike', freq: 'Frequencies',
                 signal_type: 'SignalType'='pulse') -> None:
        self.path = path
        if type(fns)==str:
            fns = [fns]
        self.fns  = fns

        if np.isscalar(freq):
            freq = [freq]
        self.freq = freq

        self.ui_time        = []
        self.ui_val         = []
        self.ui_f_val       = []
        self.col_names      = []  # column names per file, from the file header
        self.ui_mode_purity = []  # mode-purity time series or None

        for fn in fns:
            data, col_names = _load_ui_file(os.path.join(path, fn))
            self.col_names.append(col_names)
            self.ui_time.append(data[:, 0])
            self.ui_val.append(data[:, 1])
            self.ui_f_val.append(utilities.DFT_time2freq(data[:, 0], data[:, 1], freq, signal_type=signal_type))
            has_purity = (col_names is not None and len(col_names) > 1
                          and col_names[-1] == 'mode_purity')
            self.ui_mode_purity.append(data[:, -1] if has_purity else None)

# Port Base-Class
class Port(object):
    """
    Base class of the ports. A port is a source, probes and possibly a resistor or
    a piece of line in the structure. Do not create it directly: use the
    ``Add...Port`` methods of :class:`openEMS.openEMS.openEMS`.

    After the simulation, :meth:`CalcPort` reads the probes and sets the results:

    * `uf_tot`, `uf_inc`, `uf_ref`: total, incident and reflected voltage in V,
      over frequency; `if_tot`, `if_inc`, `if_ref` the currents in A
    * `ut_tot` over `u_time` and `it_tot` over `i_time` in s: the time signals, and
      for a real, scalar reference impedance also `ut_inc`, `ut_ref`, `it_inc`,
      `it_ref`. The time signals are those at the measurement plane
    * `P_inc`, `P_ref`, `P_acc`: incident, reflected and accepted power in W,
      over frequency
    * `Z_ref`: the reference impedance in ohm

    Over frequency, the values of a pulse (`signal_type` 'pulse') are its
    single-sided Fourier transform, i.e. a voltage in V*s, so compare them as
    ratios, e.g. S-parameters or ``P_acc/P_inc``; the values of a periodic signal
    are peak amplitudes. A power is ``0.5*Re(u*conj(i))``.
    """
    # set by ReadUIData(): totals, and the probe data they come from
    uf_tot: 'ComplexArray'      # V, over frequency
    if_tot: 'ComplexArray'      # A, over frequency
    ut_tot: 'FloatArray'        # V, over u_time
    it_tot: 'FloatArray'        # A, over i_time
    u_time: 'FloatArray'        # s
    i_time: 'FloatArray'        # s
    u_data: UI_data           # voltage probe files
    i_data: UI_data           # current probe files
    # set by CalcPort(): incident and reflected waves, and powers
    uf_inc: 'ComplexArray'      # V
    uf_ref: 'ComplexArray'      # V
    if_inc: 'ComplexArray'      # A
    if_ref: 'ComplexArray'      # A
    ut_inc: 'FloatArray'        # V, real scalar Z_ref only
    ut_ref: 'FloatArray'        # V, real scalar Z_ref only
    it_inc: 'FloatArray'        # A, real scalar Z_ref only
    it_ref: 'FloatArray'        # A, real scalar Z_ref only
    P_inc: 'FloatArray'         # W
    P_ref: 'FloatArray'         # W
    P_acc: 'FloatArray'         # W

    _TIME_WAVES = ('ut_inc', 'ut_ref', 'it_inc', 'it_ref')
    _RESULTS = ('uf_tot', 'if_tot', 'ut_tot', 'it_tot', 'u_time', 'i_time', 'u_data', 'i_data',
                'uf_inc', 'uf_ref', 'if_inc', 'if_ref', 'P_inc', 'P_ref', 'P_acc',
                'beta', 'ZL', 'u_mode_purity', 'i_mode_purity') + _TIME_WAVES

    if not TYPE_CHECKING:   # a type checker would accept every name otherwise
        def __getattr__(self, name):
            # only called for an attribute that is not there
            cls = type(self)
            declared = any(name in getattr(c, '__annotations__', ()) for c in cls.__mro__)
            if name in Port._RESULTS and declared:
                if name in Port._TIME_WAVES and 'uf_inc' in self.__dict__:
                    why = 'it is only there for a real, scalar reference impedance'
                else:
                    why = 'call CalcPort() first'
                raise AttributeError("{} {}: no '{}', {}".format(
                                     cls.__name__, self.__dict__.get('number'), name, why))
            raise AttributeError("'{}' object has no attribute '{}'".format(cls.__name__, name))

    def __init__(self, CSX: ContinuousStructure, port_nr: int, start: 'Vec3', stop: 'Vec3',
                 excite: float, *, priority: int=0, PortNamePrefix: str='', delay: float=0,
                 U_filenames: Optional[List[str]]=None,
                 I_filenames: Optional[List[str]]=None) -> None:
        self.CSX      = CSX
        self.number   = port_nr
        self.excite   = excite
        self.start    = np.array(start, np.double)
        self.stop     = np.array(stop, np.double)
        self.Z_ref: 'Impedance | None' = None
        self.U_filenames = [] if U_filenames is None else U_filenames
        self.I_filenames = [] if I_filenames is None else I_filenames
        self.port_props: List[CSProperties] = []

        self.priority = priority
        self.prefix = PortNamePrefix
        self.delay = delay

        self.lbl_temp = self.prefix + 'port_{}' +  '_{}'.format(self.number)

    def _ReprArgs(self):
        """Names and values a kind of port adds to its repr."""
        return []

    def __repr__(self) -> str:
        args = [_format(self.number)]
        named = self._ReprArgs() + [('start', self.start), ('stop', self.stop)]
        if self.excite:
            named.append(('excite', self.excite))
            # SetEnabled() switches the sources in the structure
            try:
                enabled = all(p.GetEnabled() for p in self.port_props if type(p).__name__ == 'CSPropExcitation')
            except Exception:       # the structure is gone
                enabled = True
            if not enabled:
                named.append(('enabled', False))
        for name, value, default in (('priority', self.priority, 0), ('PortNamePrefix', self.prefix, ''),
                                     ('delay', self.delay, 0)):
            if value != default:
                named.append((name, value))
        args += ['{}={}'.format(name, _format(value)) for name, value in named]
        if 'uf_inc' in self.__dict__:       # CalcPort() was called
            freq = self.u_data.freq
            if len(freq) == 1:
                args.append('results at {} Hz'.format(_format(freq[0])))
            else:
                args.append('results for {} frequencies {} ... {} Hz'.format(
                            len(freq), _format(freq[0]), _format(freq[-1])))
        return '{}({})'.format(type(self).__name__, ', '.join(args))

    def _AddProbe(self, CSX, name, **kw):
        # openEMS writes each probe to a file of its name, two probes with the
        # same name would corrupt each other's file
        for prop in CSX.GetPropertiesByName(name):
            if isinstance(prop, CSPropProbeBox) and not isinstance(prop, CSPropDumpBox):
                raise ValueError('port {}: a probe named "{}" already exists, port numbers '
                                 'must be unique (or use a different PortNamePrefix)'.format(self.number, name))
        return CSX.AddProbe(name, **kw)

    def SetEnabled(self, val: Union[bool, int]) -> None:
        """
        Switch this port's source on or off, so that the same structure can be run once
        per port without building it again. A port that is off still records.

        Parameters
        ----------
        val : bool
            True to excite from this port.

        Raises
        ------
        RuntimeError
            If the port was created with ``excite=0`` and so has no source.
        """
        from CSXCAD.CSProperties import CSPropExcitation
        found_any = False
        for prop in self.port_props:
            if type(prop) == CSPropExcitation:
                prop.SetEnabled(val)
                found_any = True
        if not found_any and val:
            # if we attempt to activate this port and it does not have any excitation set, raise an exception!
            raise RuntimeError('port {}: it has no source to enable, create it with excite != 0'.format(self.number))

    def _MeshLines(self, mesh, ny):
        lines = mesh.GetLines(ny)
        if len(lines)==0:
            raise ValueError('{} {}: no mesh lines in direction {}, complete the mesh before adding '
                             'the port'.format(type(self).__name__, self.number, 'xyz'[ny]))
        return lines

    def ReadUIData(self, sim_path: 'PathLike', freq: 'Frequencies',
                   signal_type: 'SignalType'='pulse') -> None:
        """
        Read the probe files of the port and sum them into the total voltage and
        current, over time (`ut_tot`, `it_tot`) and over frequency (`uf_tot`,
        `if_tot`). :meth:`CalcPort` calls this; call it only to look at the probe data.

        Parameters
        ----------
        sim_path : str
            Simulation directory with the probe files.
        freq : float or sequence of float
            Frequencies to evaluate, in Hz.
        signal_type : {'pulse', 'periodic'}, optional
            'pulse' (default) for a signal that has decayed, 'periodic' for a steady
            state, e.g. a sine excitation.
        """
        self.u_data = UI_data(self.U_filenames, sim_path, freq, signal_type )
        self.uf_tot = 0
        self.ut_tot = 0
        for n in range(len(self.u_data.fns)):
            self.uf_tot += self.u_data.ui_f_val[n]
            self.ut_tot += self.u_data.ui_val[n]
        self.u_time = self.u_data.ui_time[0]

        self.i_data = UI_data(self.I_filenames, sim_path, freq, signal_type )
        self.if_tot = 0
        self.it_tot = 0
        for n in range(len(self.i_data.fns)):
            self.if_tot += self.i_data.ui_f_val[n]
            self.it_tot += self.i_data.ui_val[n]
        self.i_time = self.i_data.ui_time[0]

        # mode purity: extra column written by ProcessModeMatch (index 0 = purity)
        self.u_mode_purity = self.u_data.ui_mode_purity
        self.i_mode_purity = self.i_data.ui_mode_purity


    def CalcPort(self, sim_path: 'PathLike', freq: 'Frequencies',
                 ref_impedance: 'Impedance | None'=None, ref_plane_shift: Optional[float]=None,
                 signal_type: 'SignalType'='pulse') -> None:
        """
        Read the probe files of the port and split voltage and current into incident
        and reflected waves. Call it after :meth:`openEMS.openEMS.openEMS.Run`, once
        per port; the results are listed at :class:`Port`.

        Parameters
        ----------
        sim_path : str
            Simulation directory with the probe files.
        freq : float or sequence of float
            Frequencies to evaluate, in Hz.
        ref_impedance : float, complex or array, optional
            Impedance to refer the waves to, in ohm. Default: the resistance of a
            lumped or curve port, the measured line impedance of a transmission line
            port, the wave impedance of a waveguide port.
        ref_plane_shift : float, optional
            Move the reference plane to this distance from the port's `start`, in
            drawing units. Transmission line and waveguide ports only; by default it is
            the measurement plane. Moves the results over frequency, not the time
            signals.
        signal_type : {'pulse', 'periodic'}, optional
            'pulse' (default) for a signal that has decayed, 'periodic' for a steady
            state, e.g. a sine excitation.

        Examples
        --------
        A two port measurement, `port1` excited:

        .. code-block:: python

            freq = np.linspace(1e9, 6e9, 501)
            for port in (port1, port2):
                port.CalcPort(sim_path, freq, ref_impedance=50)
            s11 = port1.uf_ref / port1.uf_inc
            s21 = port2.uf_ref / port1.uf_inc
        """
        self.ReadUIData(sim_path, freq, signal_type)

        # first, while Z_ref is still the line impedance
        if ref_plane_shift is not None:
            if not hasattr(self, 'beta'):
                raise ValueError('port {}: a {} has no reference plane to move, do not give '
                                 'ref_plane_shift'.format(self.number, type(self).__name__))
            shift = ref_plane_shift
            if self.measplane_shift:
                shift -= self.measplane_shift
            shift *= self.CSX.GetGrid().GetDeltaUnit()
            phase = np.real(self.beta)*shift
            uf_tot = self.uf_tot * np.cos(-phase) + 1j * self.if_tot * self.Z_ref * np.sin(-phase)
            if_tot = self.if_tot * np.cos(-phase) + 1j * self.uf_tot / self.Z_ref * np.sin(-phase)
            self.uf_tot = uf_tot
            self.if_tot = if_tot

        if ref_impedance is not None:
            self.Z_ref = ref_impedance
        if self.Z_ref is None:
            raise ValueError('port {}: no reference impedance, give ref_impedance'.format(self.number))

        self.uf_inc = 0.5 * ( self.uf_tot + self.if_tot * self.Z_ref )
        self.if_inc = 0.5 * ( self.if_tot + self.uf_tot / self.Z_ref )
        self.uf_ref = self.uf_tot - self.uf_inc
        self.if_ref = self.if_inc - self.if_tot

        if np.ndim(self.Z_ref)==0 and not np.iscomplexobj(self.Z_ref):
            self.ut_inc = 0.5 * ( self.ut_tot + self.it_tot * self.Z_ref )
            self.it_inc = 0.5 * ( self.it_tot + self.ut_tot / self.Z_ref )
            self.ut_ref = self.ut_tot - self.ut_inc
            self.it_ref = self.it_inc - self.it_tot

        # calc some more port parameter
        # incoming power
        self.P_inc = 0.5*np.real(self.uf_inc*np.conj(self.if_inc))
        # reflected power
        self.P_ref = 0.5*np.real(self.uf_ref*np.conj(self.if_ref))
        # accepted power (incoming - reflected)
        self.P_acc = 0.5*np.real(self.uf_tot*np.conj(self.if_tot))

class LumpedPort(Port):
    """
    A resistance between two points with a voltage probe, a current probe and, if
    excited, a source.

    Create it with :meth:`openEMS.openEMS.openEMS.AddLumpedPort`, which also passes the
    structure; the parameters are described there. Note that the direction argument is called
    `exc_dir` here.
    """
    def _ReprArgs(self):
        return [('R', self.R), ('p_dir', 'xyz'[self.exc_ny])]

    def __init__(self, CSX: ContinuousStructure, port_nr: int, R: float, start: 'Vec3',
                 stop: 'Vec3', exc_dir: 'Direction', excite: float=0, *, priority: int=0,
                 PortNamePrefix: str='', delay: float=0) -> None:
        super(LumpedPort, self).__init__(CSX, port_nr=port_nr, start=start, stop=stop, excite=excite,
                                         priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)
        if not R >= 0:
            raise ValueError('LumpedPort {}: R must be 0 (a short) or positive, in ohm, got {!r}'.format(port_nr, R))
        self.R = R
        self.exc_ny  = CheckNyDir(exc_dir)

        self.direction = np.sign(self.stop[self.exc_ny]-self.start[self.exc_ny])
        if not self.start[self.exc_ny]!=self.stop[self.exc_ny]:
            raise ValueError('LumpedPort {}: start and stop must differ in p_dir={!r}, got start={} stop={}'.format(
                             port_nr, exc_dir, _format(self.start), _format(self.stop)))

        if self.R > 0:
            lumped_R = CSX.AddLumpedElement(self.lbl_temp.format('resist'), ny=self.exc_ny, caps=True, R=self.R)
        elif self.R==0:
            lumped_R = CSX.AddMetal(self.lbl_temp.format('resist'))
        self.port_props.append(lumped_R)
        lumped_R.AddBox(self.start, self.stop, priority=self.priority)

        if excite!=0:
            exc_vec = np.zeros(3)
            exc_vec[self.exc_ny] = -1*self.direction*excite
            exc = CSX.AddExcitation(self.lbl_temp.format('excite'), exc_type=0, exc_val=exc_vec, delay=self.delay)
            exc.AddBox(self.start, self.stop, priority=self.priority)
            self.port_props.append(exc)

        self.U_filenames = [self.lbl_temp.format('ut'), ]
        u_start = 0.5*(self.start+self.stop)
        u_start[self.exc_ny] = self.start[self.exc_ny]
        u_stop  = 0.5*(self.start+self.stop)
        u_stop[self.exc_ny]  = self.stop[self.exc_ny]
        u_probe = self._AddProbe(CSX, self.U_filenames[0], p_type=0, weight=-1)
        u_probe.AddBox(u_start, u_stop)
        self.port_props.append(u_probe)

        self.I_filenames = [self.lbl_temp.format('it'), ]
        i_start = np.array(self.start)
        i_start[self.exc_ny] = 0.5*(self.start[self.exc_ny]+self.stop[self.exc_ny])
        i_stop  = np.array(self.stop)
        i_stop[self.exc_ny]  = 0.5*(self.start[self.exc_ny]+self.stop[self.exc_ny])
        i_probe = self._AddProbe(CSX, self.I_filenames[0], p_type=1, weight=self.direction, norm_dir=self.exc_ny)
        i_probe.AddBox(i_start, i_stop)
        self.port_props.append(i_probe)

    def CalcPort(self, sim_path: 'PathLike', freq: 'Frequencies',
                 ref_impedance: 'Impedance | None'=None, ref_plane_shift: Optional[float]=None,
                 signal_type: 'SignalType'='pulse') -> None:
        """
        As :meth:`Port.CalcPort`, the reference impedance being the port resistance `R`
        by default. A lumped port has no reference plane to move: do not give
        `ref_plane_shift`.
        """
        if ref_impedance is None:
            self.Z_ref = self.R
        super(LumpedPort, self).CalcPort(sim_path, freq, ref_impedance, ref_plane_shift, signal_type)

class MSLPort(Port):
    """
    A microstrip line with three voltage and two current probes, from which the
    line impedance and `beta`, the propagation constant in 1/m, are measured.

    Create it with :meth:`openEMS.openEMS.openEMS.AddMSLPort`, which also passes the
    structure; the parameters are described there.

    Attributes
    ----------
    measplane_shift : float
        Distance of the measurement plane from `start`, in drawing units, on a mesh
        line.
    """
    beta: 'ComplexArray'        # 1/m, propagation constant, set by CalcPort()
    measplane_shift: float    # drawing units, from start

    def _ReprArgs(self):
        args = [('prop_dir', 'xyz'[self.prop_ny]), ('exc_dir', 'xyz'[self.exc_ny]),
                ('measplane_shift', self.measplane_shift)]
        if not np.isinf(self.feed_R):
            args.append(('Feed_R', self.feed_R))
        return args

    def __init__(self, CSX: ContinuousStructure, port_nr: int, metal_prop: CSProperties,
                 start: 'Vec3', stop: 'Vec3', prop_dir: 'Direction', exc_dir: 'Direction',
                 excite: float=0, *, FeedShift: float=0, MeasPlaneShift: Optional[float]=None,
                 Feed_R: float=np.inf, priority: int=0, PortNamePrefix: str='',
                 delay: float=0) -> None:
        super(MSLPort, self).__init__(CSX, port_nr=port_nr, start=start, stop=stop, excite=excite,
                                      priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)
        self.exc_ny  = CheckNyDir(exc_dir)
        self.prop_ny = CheckNyDir(prop_dir)
        self.direction   = np.sign(stop[self.prop_ny]-start[self.prop_ny])
        self.upside_down = np.sign(stop[self.exc_ny]  -start[self.exc_ny])
        if not (self.start!=self.stop).all():
            raise ValueError('MSLPort {}: start and stop must differ in all three directions, got start={} '
                             'stop={}'.format(port_nr, _format(self.start), _format(self.stop)))
#        assert stop[self.prop_ny]!=start[self.prop_ny], 'port length in propergation direction may not be zero!'
#        assert stop[self.exc_ny] !=start[self.exc_ny], 'port length in propergation direction may not be zero!'
        if not self.exc_ny!=self.prop_ny:
            raise ValueError('MSLPort {}: exc_dir={!r} must differ from prop_dir={!r}'.format(port_nr, exc_dir, prop_dir))

        self.feed_shift = FeedShift
        self.measplane_shift = MeasPlaneShift
        if MeasPlaneShift is None:
            self.measplane_shift = 0.5*np.abs(self.start[self.prop_ny]-self.stop[self.prop_ny])
        self.measplane_pos = self.start[self.prop_ny] + self.measplane_shift*self.direction
        if not Feed_R >= 0:
            raise ValueError('MSLPort {}: Feed_R must be 0 (a short), positive or inf (none), got {!r}'.format(port_nr, Feed_R))
        self.feed_R = Feed_R

        # add metal msl-plane
        MSL_start = np.array(self.start)
        MSL_stop  = np.array(self.stop)
        MSL_stop[self.exc_ny] = MSL_start[self.exc_ny]
        metal_prop.AddBox(MSL_start, MSL_stop, priority=self.priority )

        mesh = CSX.GetGrid()
        prop_lines = mesh.GetLines(self.prop_ny)
        if not len(prop_lines)>5:
            raise ValueError('MSLPort {}: the mesh needs at least 6 lines in the propagation direction, got {}: '
                             'complete the mesh before adding the port'.format(port_nr, len(prop_lines)))
        meas_pos_idx = np.argmin(np.abs(prop_lines-self.measplane_pos))
        if meas_pos_idx==0:
            meas_pos_idx=1
        if meas_pos_idx>=len(prop_lines)-1:
            meas_pos_idx=len(prop_lines)-2
        self.measplane_shift = np.abs(self.start[self.prop_ny]-prop_lines[meas_pos_idx])
        prope_idx = np.array([meas_pos_idx-1, meas_pos_idx, meas_pos_idx+1], int)
        if self.direction<0:
            prope_idx = np.flipud(prope_idx)
        u_prope_pos = prop_lines[prope_idx]
        self.U_filenames = []
        self.U_delta = np.diff(u_prope_pos)
        suffix = ['A', 'B', 'C']
        for n in range(len(prope_idx)):
            u_start = 0.5*(self.start+self.stop)
            u_stop  = 0.5*(self.start+self.stop)
            u_start[self.prop_ny] = u_prope_pos[n]
            u_stop[self.prop_ny]  = u_prope_pos[n]
            u_start[self.exc_ny]  = self.start[self.exc_ny]
            u_stop[self.exc_ny]   = self.stop [self.exc_ny]
            u_name = self.lbl_temp.format('ut') + suffix[n]
            self.U_filenames.append(u_name)
            u_probe = self._AddProbe(CSX, u_name, p_type=0)
            u_probe.AddBox(u_start, u_stop)
            self.port_props.append(u_probe)

        i_prope_pos = u_prope_pos[0:2] + np.diff(u_prope_pos)/2.0
        self.I_filenames = []
        self.I_delta = np.diff(i_prope_pos)
        i_start = np.array(self.start)
        i_stop  = np.array(self.stop)
        i_stop[self.exc_ny] = self.start[self.exc_ny]
        for n in range(len(i_prope_pos)):
            i_start[self.prop_ny] = i_prope_pos[n]
            i_stop[self.prop_ny]  = i_prope_pos[n]
            i_name = self.lbl_temp.format('it') + suffix[n]
            self.I_filenames.append(i_name)
            i_probe = self._AddProbe(CSX, i_name, p_type=1, weight=self.direction, norm_dir=self.prop_ny)
            i_probe.AddBox(i_start, i_stop)
            self.port_props.append(i_probe)

        if excite!=0:
            excide_pos_idx = np.argmin(np.abs(prop_lines-(self.start[self.prop_ny] + self.feed_shift*self.direction)))
            exc_start = np.array(self.start)
            exc_stop  = np.array(self.stop)
            exc_start[self.prop_ny] = prop_lines[excide_pos_idx]
            exc_stop [self.prop_ny] = prop_lines[excide_pos_idx]
            exc_vec = np.zeros(3)
            exc_vec[self.exc_ny] = -1*self.upside_down*excite
            exc = CSX.AddExcitation(self.lbl_temp.format('excite'), exc_type=0, exc_val=exc_vec, delay=self.delay)
            exc.AddBox(exc_start, exc_stop, priority=self.priority)
            self.port_props.append(exc)

        if self.feed_R>=0 and not np.isinf(self.feed_R):
            R_start = np.array(self.start)
            R_stop  = np.array(self.stop)
            R_stop [self.prop_ny] = R_start[self.prop_ny]
            if self.feed_R==0:
                metal_prop.AddBox(R_start, R_stop)
            else:
                lumped_R = CSX.AddLumpedElement(self.lbl_temp.format('resist'), ny=self.exc_ny, caps=True, R=self.feed_R)
                lumped_R.AddBox(R_start, R_stop)
                self.port_props.append(lumped_R)

    def ReadUIData(self, sim_path: 'PathLike', freq: 'Frequencies',
                   signal_type: 'SignalType'='pulse') -> None:
        """
        As :meth:`Port.ReadUIData`, but the total voltage and current are taken
        from the probe at the measurement plane rather than summed over all
        probes; the other probes are used to separate the traveling waves.
        """
        self.u_data = UI_data(self.U_filenames, sim_path, freq, signal_type )
        self.uf_tot = self.u_data.ui_f_val[1]
        self.ut_tot = self.u_data.ui_val[1]
        self.u_time = self.u_data.ui_time[0]

        self.i_data = UI_data(self.I_filenames, sim_path, freq, signal_type )
        self.if_tot = 0.5*(self.i_data.ui_f_val[0]+self.i_data.ui_f_val[1])
        self.it_tot = 0.5*(self.i_data.ui_val[0]+self.i_data.ui_val[1])
        self.i_time = self.i_data.ui_time[0]

        unit = self.CSX.GetGrid().GetDeltaUnit()
        Et = self.u_data.ui_f_val[1]
        dEt = (self.u_data.ui_f_val[2] - self.u_data.ui_f_val[0]) / (np.sum(np.abs(self.U_delta)) * unit)
        Ht = self.if_tot # space averaging: Ht is now defined at the same pos as Et
        dHt = (self.i_data.ui_f_val[1] - self.i_data.ui_f_val[0]) / (np.abs(self.I_delta[0]) * unit)

        beta = np.sqrt( - dEt * dHt / (Ht * Et) )
        beta[np.real(beta) < 0] *= -1 # determine correct sign (unlike the paper)
        self.beta = beta

        # determine ZL
        self.Z_ref = np.sqrt(Et * dEt / (Ht * dHt))

class WaveguidePort(Port):
    """
    A waveguide port with a mode given by formulas or by files: a source plane at
    `start`, mode matching probes at `stop`.

    Create it with :meth:`openEMS.openEMS.openEMS.AddWaveGuidePort`, which also passes the
    structure; the parameters are described there. There the direction is `p_dir` and the mode
    `E_func`, `H_func`, `E_file`, `H_file`; here they are `exc_dir`, `E_WG_func`,
    `H_WG_func`, `E_WG_file` and `H_WG_file`.

    Notes
    -----
    `local_origin` is a Cartesian point for any mesh type. The mesh coordinates are
    converted to Cartesian, shifted by it, and only then are ``x``, ``y``, ``z``,
    ``rho``, ``a``, ``r`` and ``t`` of the mode formulas or files derived from
    them, so ``rho`` and ``a`` are measured from that point. The source and both
    probes get the same origin, which keeps the excited and the probed mode the
    same. ``'corner'`` is the smaller of `start` and `stop` per axis, ``'center'``
    the middle. Both derive from mesh coordinates and therefore work on a Cartesian
    mesh only; on a cylindrical mesh give the point, ``[0, 0, z]`` to stay on the
    axis.

    Attributes
    ----------
    kc : float
        Cutoff wavenumber in 1/m.
    beta : array
        Propagation constant in 1/m, set by CalcPort, imaginary below cutoff only if
        `freq` is complex.
    ZL : array or float
        Wave impedance in ohm, set by CalcPort.
    u_mode_purity, i_mode_purity : list
        Per probe, over time: how much of the field is in the mode, 1 for a pure
        mode, or None.

    See Also
    --------
    RectWGPort, CircWGPort
    """
    beta: 'FloatArray'          # 1/m, propagation constant, set by CalcPort()
    measplane_shift: float    # drawing units, from start
    ZL: 'Impedance'             # Ohm, wave impedance, set by CalcPort()
    u_mode_purity: 'list[Optional[FloatArray]]'    # per voltage probe, set by CalcPort()
    i_mode_purity: 'list[Optional[FloatArray]]'    # per current probe, set by CalcPort()

    def _ReprArgs(self):
        return [('p_dir', 'xyz'[self.exc_ny]), ('kc', self.kc)]

    def __init__(self, CSX: ContinuousStructure, port_nr: int, start: 'Vec3', stop: 'Vec3',
                 exc_dir: 'Direction', E_WG_func: 'ModeFunction | None',
                 H_WG_func: 'ModeFunction | None', kc: float, excite: float=0,
                 excite_type: int=0, E_WG_file: Optional[str]=None, H_WG_file: Optional[str]=None,
                 local_origin: 'Vec3 | str | None'=None, *, priority: int=0,
                 PortNamePrefix: str='', delay: float=0) -> None:
        super(WaveguidePort, self).__init__(CSX, port_nr=port_nr, start=start, stop=stop, excite=excite,
                                            priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)
        self.exc_ny  = CheckNyDir(exc_dir)
        self.ny_P  = (self.exc_ny+1)%3
        self.ny_PP = (self.exc_ny+2)%3
        self.direction = np.sign(stop[self.exc_ny]-start[self.exc_ny])
        self.ref_index = 1

        if (self.excite!=0 and stop[self.exc_ny]==start[self.exc_ny]):
            raise ValueError('port {}: start and stop of an excited waveguide port must differ in the '
                             'propagation direction'.format(port_nr))

        self.kc = kc
        self.E_func = E_WG_func
        self.H_func = H_WG_func
        self.E_file = E_WG_file
        self.H_file = H_WG_file

        # Resolve local_origin shorthand into a Cartesian coordinate array (or
        # keep None). start/stop are in mesh coordinates, so on a cylindrical
        # mesh their corner/midpoint is a (rho,a,z) triple rather than the
        # Cartesian point the origin has to be -- reject the shorthands there
        # instead of silently handing cylindrical components to the solver.
        if isinstance(local_origin, str):
            if CSX.GetGrid().GetMeshType() == CoordinateSystem.CYLINDRICAL:
                raise ValueError("local_origin '{}' is not supported on a cylindrical mesh; "
                                'pass an explicit Cartesian [x,y,z] vector '
                                '(use [0,0,z] to stay on the mesh axis)'.format(local_origin))
            if local_origin == 'corner':
                local_origin = np.minimum(start, stop)
            elif local_origin == 'center':
                local_origin = 0.5 * (np.array(start) + np.array(stop))
            else:
                raise ValueError("unknown local_origin value '{}'; use 'corner', "
                                "'center' or an [x,y,z] vector".format(local_origin))
        elif local_origin is not None:
            local_origin = np.array(local_origin, dtype=float)

        use_function_expr = (self.E_func is not None) and (self.H_func is not None)
        if use_function_expr:
            if not isinstance(self.E_func, (list, tuple, np.ndarray)):
                raise TypeError('port {}: E_func and H_func must be 3 formulas each, got {!r}'.format(port_nr, self.E_func))
        elif not ((type(self.E_file) is str) and (type(self.H_file) is str)):
            raise TypeError('port {}: without E_func and H_func both E_file and H_file must be given, HDF5 file '
                            'names, got {!r} and {!r}'.format(port_nr, self.E_file, self.H_file))

        if excite != 0:
            e_start = np.array(start)
            e_stop  = np.array(stop)
            e_stop[self.exc_ny] = e_start[self.exc_ny]
            e_vec = excite*np.ones(3)
            e_vec[self.exc_ny] = 0
            exc = CSX.AddExcitation(self.lbl_temp.format('excite'), exc_type=excite_type, exc_val=e_vec, delay=self.delay)


            if not use_function_expr:
                # E-field (TE case)
                if excite_type in [0,1]:
                    exc.SetWeightFile(self.E_file)
                # H-field (TM case)
                elif excite_type in [2,3]:
                    exc.SetWeightFile(self.H_file)
                else:
                    raise ValueError('port {}: excite_type must be 0..3, got {!r}'.format(port_nr, excite_type))
            else:
                if excite_type in [0,1]:
                    exc.SetWeightFunction([str(x) for x in self.E_func])
                elif excite_type in [2,3]:
                    exc.SetWeightFunction([str(x) for x in self.H_func])
                else:
                    raise ValueError('port {}: excite_type must be 0..3, got {!r}'.format(port_nr, excite_type))

            # For the mode file to be used correctly, the direction of
            # propagation has to be explicitly set.
            if not use_function_expr:
                dirVect = [0,0,0]
                dirVect[self.exc_ny] = 1
                exc.SetPropagationDir(dirVect)

            if local_origin is not None:
                exc.SetWeightOrigin(local_origin)

            # Finally, add the box
            exc.AddBox(e_start, e_stop, priority=self.priority)
            self.port_props.append(exc)


        # voltage/current planes
        m_start = np.array(start)
        m_stop  = np.array(stop)
        m_start[self.exc_ny] = m_stop[self.exc_ny]
        self.measplane_shift = np.abs(stop[self.exc_ny] - start[self.exc_ny])

        self.U_filenames = [self.lbl_temp.format('ut'), ]
        u_probe_kw = {'mode_function': self.E_func} if use_function_expr else {}
        u_probe = self._AddProbe(CSX, self.U_filenames[0], p_type=10, **u_probe_kw)
        if not use_function_expr:
            u_probe.SetModeFile(self.E_file)
        if local_origin is not None:
            u_probe.SetModeOrigin(local_origin)
        u_probe.AddBox(m_start, m_stop)
        self.port_props.append(u_probe)

        self.I_filenames = [self.lbl_temp.format('it'), ]
        i_probe_kw = {'mode_function': self.H_func} if use_function_expr else {}
        i_probe = self._AddProbe(CSX, self.I_filenames[0], p_type=11, weight=self.direction, **i_probe_kw)
        if not use_function_expr:
            i_probe.SetModeFile(self.H_file)
        if local_origin is not None:
            i_probe.SetModeOrigin(local_origin)
        i_probe.AddBox(m_start, m_stop)
        self.port_props.append(i_probe)

    def CalcPort(self, sim_path: 'PathLike', freq: 'Frequencies',
                 ref_impedance: 'Impedance | None'=None, ref_plane_shift: Optional[float]=None,
                 signal_type: 'SignalType'='pulse', ZL: float=-1) -> None:
        """
        As :meth:`Port.CalcPort`; the propagation constant `beta` and the wave
        impedance `ZL` follow from the cutoff wavenumber `kc`, and the waves are
        referred to `ZL` unless `ref_impedance` is given. Only above the cutoff
        frequency.

        Parameters
        ----------
        ZL : float, optional
            Wave impedance in ohm to use instead of the analytic one.
        """
        k = 2.0*np.pi*np.asarray(freq)/C0*self.ref_index
        self.beta = np.sqrt(k**2 - self.kc**2)
        if ZL <= 0:
            self.ZL = k * Z0 / self.beta    #analytic waveguide impedance
        else:
            self.ZL = ZL
        self.Z_ref = self.ZL
        super(WaveguidePort, self).CalcPort(sim_path, freq, ref_impedance, ref_plane_shift, signal_type)

class RectWGPort(WaveguidePort):
    """
    A port for a TE mode of a rectangular waveguide, with the mode formulas of
    Pozar, Microwave Engineering.

    Create it with :meth:`openEMS.openEMS.openEMS.AddRectWaveGuidePort`, which also passes the
    structure; the parameters are described there. There the direction is `p_dir`, here
    `exc_dir`.

    See Also
    --------
    WaveguidePort
    """
    def _ReprArgs(self):
        return [('p_dir', 'xyz'[self.exc_ny]), ('a', self.WG_size[0]), ('b', self.WG_size[1]),
                ('mode_name', self.WG_mode)]

    def __init__(self, CSX: ContinuousStructure, port_nr: int, start: 'Vec3', stop: 'Vec3',
                 exc_dir: 'Direction', a: float, b: float, mode_name: str, excite: float=0,
                 local_origin: 'Vec3 | str | None'='corner', *, excite_type: int=0,
                 priority: int=0, PortNamePrefix: str='', delay: float=0) -> None:
        self.exc_ny  = CheckNyDir(exc_dir)
        self.ny_P  = (self.exc_ny+1)%3
        self.ny_PP = (self.exc_ny+2)%3
        self.WG_size = [a, b]

        self.WG_mode = mode_name
        if not (len(self.WG_mode)==4 and self.WG_mode[2:].isdigit()):
            raise ValueError("RectWGPort {}: mode_name must be like 'TE10', got {!r}".format(port_nr, mode_name))
        self.unit = CSX.GetGrid().GetDeltaUnit()
        if self.WG_mode.startswith('TE'):
            self.TE = True
            self.TM = False
        else:
            self.TE = False
            self.TM = True
        self.M = float(self.WG_mode[2])
        self.N = float(self.WG_mode[3])

        if not self.TE:
            raise ValueError('RectWGPort {}: only TE modes are supported, got mode_name={!r}'.format(port_nr, mode_name))

        # values by David M. Pozar, Microwave Engineering, third edition
        a = self.WG_size[0]
        b = self.WG_size[1]

        xyz = 'xyz'
        name_P  = xyz[self.ny_P]
        name_PP = xyz[self.ny_PP]

        kc = np.sqrt((self.M*np.pi/a)**2 + (self.N*np.pi/b)**2)

        a /= self.unit
        b /= self.unit
        E_func = [0,0,0]
        H_func = [0,0,0]
        if self.N>0:
            E_func[self.ny_P]  = '{}*cos({}*{})*sin({}*{})'.format(self.N/b   , self.M*np.pi/a, name_P, self.N*np.pi/b, name_PP)
        if self.M>0:
            E_func[self.ny_PP] = '{}*sin({}*{})*cos({}*{})'.format(-1*self.M/a, self.M*np.pi/a, name_P, self.N*np.pi/b, name_PP)

        if self.M>0:
            H_func[self.ny_P]  = '{}*sin({}*{})*cos({}*{})'.format(self.M/a, self.M*np.pi/a, name_P, self.N*np.pi/b, name_PP)
        if self.N>0:
            H_func[self.ny_PP] = '{}*cos({}*{})*sin({}*{})'.format(self.N/b, self.M*np.pi/a, name_P, self.N*np.pi/b, name_PP)

        super(RectWGPort, self).__init__(CSX, port_nr=port_nr, start=start, stop=stop, exc_dir=exc_dir, E_WG_func=E_func, H_WG_func=H_func, kc=kc, excite=excite, excite_type=excite_type, local_origin=local_origin,
                                         priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

class CircWGPort(WaveguidePort):
    """
    A port for a TE mode of a circular waveguide, with the mode formulas of Pozar,
    Microwave Engineering.

    Create it with :meth:`openEMS.openEMS.openEMS.AddCircWaveGuidePort`, which also passes the
    structure; the parameters are described there.

    Notes
    -----
    The modes are named 'TEnm', with the zeros p'_nm of J_n':

    ====  ======  ====  =====  ====  =====
    TE01   3.832  TE11  1.841  TE21  3.054
    TE02   7.016  TE12  5.331  TE22  6.706
    TE03  10.174  TE13  8.536  TE23  9.970
    ====  ======  ====  =====  ====  =====

    On a cylindrical mesh the guide runs along z, around the mesh axis. On a
    Cartesian mesh it can run along any axis, centered at `local_origin`, and the
    mode is zero outside of `radius`.

    See Also
    --------
    WaveguidePort
    """

    _pnm = {
        (0, 1): 3.832,  (1, 1): 1.841,  (2, 1): 3.054,
        (0, 2): 7.016,  (1, 2): 5.331,  (2, 2): 6.706,
        (0, 3): 10.174, (1, 3): 8.536,  (2, 3): 9.970,
    }

    def _ReprArgs(self):
        args = [('exc_dir', 'xyz'[self.exc_ny]), ('radius', self.radius), ('mode_name', self.WG_mode)]
        if self.pol_ang:
            args.append(('pol_ang', self.pol_ang))
        return args

    def __init__(self, CSX: ContinuousStructure, port_nr: int, start: 'Vec3', stop: 'Vec3',
                 exc_dir: 'Direction', radius: float, mode_name: str, pol_ang: float=0,
                 excite: float=0, local_origin: 'Vec3 | str | None'='center', *,
                 excite_type: int=0, priority: int=0, PortNamePrefix: str='',
                 delay: float=0) -> None:

        modes = ['TE{}{}'.format(*nm) for nm in self._pnm]
        if mode_name.upper() not in modes:
            raise ValueError('CircWGPort {}: mode_name must be one of {}, got {!r}'.format(port_nr, ', '.join(modes), mode_name))
        n = int(mode_name[2])
        m = int(mode_name[3])
        pnm = self._pnm[(n, m)]

        unit    = CSX.GetGrid().GetDeltaUnit()
        kc      = pnm / radius       # cut-off wavenumber, 1/m
        kc_draw = kc * unit          # 1/drawing-unit (for fparser)

        exc_ny = CheckNyDir(exc_dir)
        ny_P   = (exc_ny + 1) % 3
        ny_PP  = (exc_ny + 2) % 3

        cyl_mesh = CSX.GetGrid().GetMeshType() == CoordinateSystem.CYLINDRICAL

        if cyl_mesh:
            # Cylindrical mesh: rho/a are the mesh coordinates themselves and are
            # already measured from the mesh axis, which is the waveguide axis.
            if exc_ny != 2:
                raise ValueError('CircWGPort: on a cylindrical mesh the propagation '
                                'direction must be z')
            rho_t = 'rho'
            a_t   = 'a'
        else:
            # Transverse cylindrical coordinates as fparser expressions for any propagation axis
            coords = 'xyz'
            u     = coords[ny_P]
            v     = coords[ny_PP]
            rho_t = 'sqrt({0}*{0}+{1}*{1})'.format(u, v)
            a_t   = 'atan2({},{})'.format(v, u)
        ang   = '({})-{:.15g}'.format(a_t, pol_ang)

        # Cylindrical E and H components (Pozar 3rd ed., TE_nm pattern n=1)
        c_r = -1.0 / kc_draw**2
        c_a =  1.0 / kc_draw
        Er = '{C:.15g}/({r})*cos({a})*j1({k:.15g}*({r}))'.format(C=c_r,  r=rho_t, a=ang, k=kc_draw)
        Ea = '{C:.15g}*sin({a})*0.5*(j0({k:.15g}*({r}))-jn(2,{k:.15g}*({r})))'.format(C=c_a,  r=rho_t, a=ang, k=kc_draw)
        Hr = '{C:.15g}*sin({a})*0.5*(j0({k:.15g}*({r}))-jn(2,{k:.15g}*({r})))'.format(C=-c_a, r=rho_t, a=ang, k=kc_draw)
        Ha = '{C:.15g}/({r})*cos({a})*j1({k:.15g}*({r}))'.format(C=c_r,  r=rho_t, a=ang, k=kc_draw)

        if cyl_mesh:
            # The mesh components already are (rho, a, z), so the mode profile is
            # used as-is. The port box spans the full 0..2*pi in a, so its
            # "center" is not a point on the axis and must not be used as local
            # origin --> no shift at all.
            E_func = [Er, Ea, '0']
            H_func = [Hr, Ha, '0']
            if isinstance(local_origin, str) and local_origin in ('center', 'corner'):
                local_origin = None
        else:
            # Cartesian conversion: cos(a_t)=u/rho_t, sin(a_t)=v/rho_t; map to transverse axes
            r_draw = radius / unit
            mask  = '(({r})<{d:.15g})'.format(r=rho_t, d=r_draw)
            cos_a = '{}/({})'.format(u, rho_t)
            sin_a = '{}/({})'.format(v, rho_t)
            E_func = ['0', '0', '0']
            H_func = ['0', '0', '0']
            E_func[ny_P]  = '(({Er})*({ca})-({Ea})*({sa}))*{m}'.format(Er=Er, Ea=Ea, ca=cos_a, sa=sin_a, m=mask)
            E_func[ny_PP] = '(({Er})*({sa})+({Ea})*({ca}))*{m}'.format(Er=Er, Ea=Ea, ca=cos_a, sa=sin_a, m=mask)
            H_func[ny_P]  = '(({Hr})*({ca})-({Ha})*({sa}))*{m}'.format(Hr=Hr, Ha=Ha, ca=cos_a, sa=sin_a, m=mask)
            H_func[ny_PP] = '(({Hr})*({sa})+({Ha})*({ca}))*{m}'.format(Hr=Hr, Ha=Ha, ca=cos_a, sa=sin_a, m=mask)

        self.radius  = radius
        self.pol_ang = pol_ang
        self.WG_mode = mode_name

        super(CircWGPort, self).__init__(
            CSX, port_nr=port_nr, start=start, stop=stop,
            exc_dir=exc_dir, E_WG_func=E_func, H_WG_func=H_func,
            kc=kc, excite=excite, excite_type=excite_type, local_origin=local_origin,
            priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)


class CoaxialPort(Port):
    """
    A coaxial line with three voltage and two current probes, from which the line
    impedance and `beta`, the propagation constant in 1/m, are measured.

    Create it with :meth:`openEMS.openEMS.openEMS.AddCoaxialPort`, which also passes the
    structure; the parameters are described there.
    """
    beta: 'ComplexArray'        # 1/m, propagation constant, set by CalcPort()
    measplane_shift: float    # drawing units, from start


    def _ReprArgs(self):
        return [('prop_dir', 'xyz'[self.prop_ny]), ('r_i', self.r_i), ('r_o', self.r_o),
                ('measplane_shift', self.measplane_shift)]

    def __init__(self, CSX: ContinuousStructure, port_nr: int, pec_prop: CSProperties,
                 mat_prop: Optional[CSProperties], start: 'Vec3', stop: 'Vec3',
                 prop_dir: 'Direction', r_i: float, r_o: float, r_os: float,
                 excite: float=0, *, FeedShift: float=0, MeasPlaneShift: Optional[float]=None,
                 Feed_R: float=np.inf, priority: int=0, PortNamePrefix: str='',
                 delay: float=0) -> None:
        super(CoaxialPort, self).__init__(CSX, port_nr=port_nr, start=start, stop=stop, excite=excite,
                                       priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

        self.prop_ny = CheckNyDir(prop_dir)
        self.ny_P    = (self.prop_ny + 1) % 3
        self.ny_PP   = (self.prop_ny + 2) % 3
        self.direction = np.sign(stop[self.prop_ny] - start[self.prop_ny])
        if self.direction == 0:
            raise ValueError('CoaxialPort {}: start and stop must differ in prop_dir={!r}'.format(port_nr, prop_dir))

        self.r_i = r_i
        self.r_o = r_o

        # Default measurement plane at midpoint
        measplane_pos = 0.5 * (start[self.prop_ny] + stop[self.prop_ny])
        if MeasPlaneShift is not None:
            measplane_pos = start[self.prop_ny] + self.direction * MeasPlaneShift

        # Coaxial geometry
        pec_prop.AddCylinder(start, stop, r_i, priority=self.priority)
        pec_prop.AddCylindricalShell(start, stop, 0.5*(r_o+r_os), r_os-r_o, priority=self.priority)
        if mat_prop is not None:
            mat_prop.AddCylindricalShell(start, stop, 0.5*(r_i+r_o), r_o-r_i, priority=self.priority-1)
        self.port_props.append(pec_prop)

        # Snap measurement plane to mesh and extract 3 adjacent lines
        mesh       = CSX.GetGrid()
        prop_lines = self._MeshLines(mesh, self.prop_ny)
        idx = np.argmin(np.abs(prop_lines - measplane_pos))
        idx = max(1, min(idx, len(prop_lines) - 2))
        meshlines = prop_lines[idx-1:idx+2]
        if self.direction < 0:
            meshlines = meshlines[::-1]

        self.measplane_shift = abs(meshlines[1] - start[self.prop_ny])
        self.U_delta = np.diff(meshlines)
        i_pos = meshlines[:2] + np.diff(meshlines) / 2.0
        self.I_delta = np.diff(i_pos)

        # Voltage probes: radial line from r_i to r_o at three prop positions
        suffix = ['A', 'B', 'C']
        self.U_filenames = []
        for n in range(3):
            v_start = np.array(start, dtype=float)
            v_start[self.prop_ny] = meshlines[n]
            v_start[self.ny_P]    = start[self.ny_P] + r_i
            v_start[self.ny_PP]   = start[self.ny_PP]
            v_stop = v_start.copy()
            v_stop[self.ny_P]     = start[self.ny_P] + r_o

            u_name = self.lbl_temp.format('ut') + suffix[n]
            self.U_filenames.append(u_name)
            u_probe = self._AddProbe(CSX, u_name, p_type=0, weight=1)
            u_probe.AddBox(v_start, v_stop)
            self.port_props.append(u_probe)

        # Current probes: square loop encircling the inner conductor
        margin = 0.1 * (r_o - r_i)
        self.I_filenames = []
        for n in range(2):
            i_start = np.zeros(3)
            i_start[self.prop_ny] = 0.5 * (meshlines[n] + meshlines[n+1])
            i_start[self.ny_P]    = start[self.ny_P]  - r_i - margin
            i_start[self.ny_PP]   = start[self.ny_PP] - r_i - margin
            i_stop = i_start.copy()
            i_stop[self.ny_P]     = start[self.ny_P]  + r_i + margin
            i_stop[self.ny_PP]    = start[self.ny_PP] + r_i + margin

            i_name = self.lbl_temp.format('it') + suffix[n]
            self.I_filenames.append(i_name)
            i_probe = self._AddProbe(CSX, i_name, p_type=1, weight=self.direction, norm_dir=self.prop_ny)
            i_probe.AddBox(i_start, i_stop)
            self.port_props.append(i_probe)

        # Excitation: thin cylindrical shell with radial E-field weighting
        if excite != 0:
            prop_feed_idx = np.argmin(np.abs(prop_lines - (start[self.prop_ny] + FeedShift*self.direction)))
            min_cell = np.min(np.diff(prop_lines))
            ex_start = np.array(start, dtype=float)
            ex_start[self.prop_ny] = prop_lines[prop_feed_idx] - 0.01*min_cell
            ex_stop = ex_start.copy()
            ex_stop[self.prop_ny]  = prop_lines[prop_feed_idx] + 0.01*min_cell

            xyz = 'xyz'
            nP_name  = xyz[self.ny_P]
            nPP_name = xyz[self.ny_PP]
            cx = start[self.ny_P]
            cy = start[self.ny_PP]
            dX  = '({}-{:.15g})'.format(nP_name,  cx)
            dY  = '({}-{:.15g})'.format(nPP_name, cy)
            r2  = '({}*{}+{}*{})'.format(dX, dX, dY, dY)
            mask = '*(sqrt({r2})<{r_o:.15g})*(sqrt({r2})>{r_i:.15g})'.format(r2=r2, r_o=r_o, r_i=r_i)
            func_E = ['0', '0', '0']
            func_E[self.ny_P]  = '{}/{}{}' .format(dX, r2, mask)
            func_E[self.ny_PP] = '{}/{}{}' .format(dY, r2, mask)

            exc_val = excite*np.ones(3)
            exc_val[self.prop_ny] = 0
            exc = CSX.AddExcitation(self.lbl_temp.format('excite'), exc_type=0,
                                    exc_val=exc_val, delay=self.delay)
            exc.SetWeightFunction(func_E)
            exc.AddCylindricalShell(ex_start, ex_stop, 0.5*(r_i+r_o), r_o-r_i, priority=0)
            self.port_props.append(exc)

        # Termination at start of line
        term_start = np.array(start, dtype=float)
        term_stop  = np.array(stop,  dtype=float)
        term_stop[self.prop_ny] = term_start[self.prop_ny]
        if Feed_R == 0:
            pec_prop.AddBox(term_start, term_stop, priority=self.priority)
            pec_prop.AddCylindricalShell(term_start, term_stop, 0.5*(r_i+r_o), r_o-r_i, priority=self.priority)
        elif np.isinf(Feed_R):
            pass  # open termination
        elif Feed_R > 0:
            raise NotImplementedError('CoaxialPort: finite Feed_R > 0 is not yet supported; use Feed_R=0 or Feed_R=inf')
        else:
            raise ValueError('CoaxialPort {}: Feed_R must be 0 (a short) or inf (none), got {!r}'.format(port_nr, Feed_R))

    def ReadUIData(self, sim_path: 'PathLike', freq: 'Frequencies',
                   signal_type: 'SignalType'='pulse') -> None:
        """
        As :meth:`Port.ReadUIData`, taking the total voltage and current from
        the probe at the measurement plane.
        """
        self.u_data = UI_data(self.U_filenames, sim_path, freq, signal_type)
        self.uf_tot = self.u_data.ui_f_val[1]
        self.ut_tot = self.u_data.ui_val[1]

        self.i_data = UI_data(self.I_filenames, sim_path, freq, signal_type)
        self.u_time = self.u_data.ui_time[0]
        self.i_time = self.i_data.ui_time[0]
        self.if_tot = 0.5 * (self.i_data.ui_f_val[0] + self.i_data.ui_f_val[1])
        self.it_tot = 0.5 * (self.i_data.ui_val[0]   + self.i_data.ui_val[1])

        unit = self.CSX.GetGrid().GetDeltaUnit()
        Et   = self.u_data.ui_f_val[1]
        dEt  = (self.u_data.ui_f_val[2] - self.u_data.ui_f_val[0]) / (np.sum(np.abs(self.U_delta)) * unit)
        Ht   = self.if_tot
        dHt  = (self.i_data.ui_f_val[1] - self.i_data.ui_f_val[0]) / (np.abs(self.I_delta[0]) * unit)

        beta = np.sqrt(-dEt * dHt / (Ht * Et))
        beta[np.real(beta) < 0] *= -1
        self.beta  = beta
        self.Z_ref = np.sqrt(Et * dEt / (Ht * dHt))


class StripLinePort(Port):
    """
    A stripline with voltage probes to both ground planes and current probes around
    the strip, from which the line impedance and `beta`, the propagation constant
    in 1/m, are measured.

    Create it with :meth:`openEMS.openEMS.openEMS.AddStripLinePort`, which also passes the
    structure; the parameters are described there.
    """
    beta: 'ComplexArray'        # 1/m, propagation constant, set by CalcPort()
    measplane_shift: float    # drawing units, from start


    def _ReprArgs(self):
        return [('prop_dir', 'xyz'[self.prop_ny]), ('exc_dir', 'xyz'[self.height_ny]),
                ('measplane_shift', self.measplane_shift)]

    def __init__(self, CSX: ContinuousStructure, port_nr: int, metal_prop: CSProperties,
                 start: 'Vec3', stop: 'Vec3', prop_dir: 'Direction', exc_dir: 'Direction',
                 height: float, excite: float=0, *, FeedShift: float=0,
                 MeasPlaneShift: Optional[float]=None, Feed_R: float=np.inf, priority: int=0,
                 PortNamePrefix: str='', delay: float=0) -> None:
        super(StripLinePort, self).__init__(CSX, port_nr=port_nr, start=start, stop=stop, excite=excite,
                                         priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

        self.prop_ny = CheckNyDir(prop_dir)

        # Determine height (E-field) and width directions from exc_dir
        exc_vec = np.zeros(3)
        exc_vec[CheckNyDir(exc_dir)] = 1.0
        self.height_ny = int(np.argmax(np.abs(exc_vec)))

        prop_vec = np.zeros(3)
        prop_vec[self.prop_ny] = 1.0
        self.width_ny = int(np.argmax(np.abs(np.cross(prop_vec, exc_vec))))

        if start[self.height_ny] != stop[self.height_ny]:
            raise ValueError('StripLinePort {}: the strip is flat, start and stop must be equal in its normal direction, '
                             'got start={} stop={}'.format(port_nr, _format(self.start), _format(self.stop)))

        self.direction = np.sign(stop[self.prop_ny] - start[self.prop_ny])
        if self.direction == 0:
            raise ValueError('StripLinePort {}: start and stop must differ in prop_dir={!r}'.format(port_nr, prop_dir))

        nstart = np.minimum(start, stop)
        nstop  = np.maximum(start, stop)

        # Stripline metal layer
        metal_prop.AddBox(np.array(start), np.array(stop), priority=self.priority)
        self.port_props.append(metal_prop)

        # Measurement plane position
        measplane_pos = 0.5 * (nstart[self.prop_ny] + nstop[self.prop_ny])
        if MeasPlaneShift is not None:
            measplane_pos = start[self.prop_ny] + self.direction * MeasPlaneShift

        mesh       = CSX.GetGrid()
        prop_lines = self._MeshLines(mesh, self.prop_ny)
        idx = np.argmin(np.abs(prop_lines - measplane_pos))
        idx = max(1, min(idx, len(prop_lines) - 2))
        meshlines = prop_lines[idx-1:idx+2]
        if self.direction < 0:
            meshlines = meshlines[::-1]

        self.measplane_shift = abs(meshlines[1] - start[self.prop_ny])
        self.U_delta = np.diff(meshlines)
        i_pos = meshlines[:2] + np.diff(meshlines) / 2.0
        self.I_delta = np.diff(i_pos)

        # Width center (nearest mesh line to strip center)
        width_lines = self._MeshLines(mesh, self.width_ny)
        w_center = 0.5 * (nstart[self.width_ny] + nstop[self.width_ny])
        w_center_idx = np.argmin(np.abs(width_lines - w_center))
        SL_w2 = width_lines[w_center_idx]

        # Height direction vector
        height_vec = np.zeros(3)
        height_vec[self.height_ny] = height

        # Voltage probes: pairs (upper + lower) at three prop positions
        suffix_pairs = [('A1', 'A2'), ('B1', 'B2'), ('C1', 'C2')]
        self.U_filenames = []
        for n, (s1, s2) in enumerate(suffix_pairs):
            v_pt = np.zeros(3)
            v_pt[self.prop_ny]   = meshlines[n]
            v_pt[self.width_ny]  = SL_w2
            v_pt[self.height_ny] = start[self.height_ny]

            for s, sign in [(s1, +1), (s2, -1)]:
                u_name = self.lbl_temp.format('ut') + s
                self.U_filenames.append(u_name)
                u_probe = self._AddProbe(CSX, u_name, p_type=0, weight=0.5)
                u_probe.AddBox(v_pt, v_pt + sign * height_vec, priority=self.priority)
                self.port_props.append(u_probe)

        # Current probe boundaries: span full strip width, one cell above/below
        height_lines = self._MeshLines(mesh, self.height_ny)
        h_idx = np.argmin(np.abs(height_lines - start[self.height_ny]))
        h_idx = max(2, min(h_idx, len(height_lines) - 3))

        w_idx_start = np.argmin(np.abs(width_lines - nstart[self.width_ny]))
        w_idx_start = max(1, min(w_idx_start, len(width_lines) - 1))
        w_idx_stop  = np.argmin(np.abs(width_lines - nstop[self.width_ny]))
        w_idx_stop  = max(0, min(w_idx_stop,  len(width_lines) - 2))

        i_base_start = np.zeros(3)
        i_base_start[self.width_ny]  = 0.5 * (width_lines[w_idx_start-1] + width_lines[w_idx_start])
        i_base_start[self.height_ny] = 0.5 * (height_lines[h_idx-2] + height_lines[h_idx-1])
        i_base_stop = np.zeros(3)
        i_base_stop[self.width_ny]   = 0.5 * (width_lines[w_idx_stop]   + width_lines[w_idx_stop+1])
        i_base_stop[self.height_ny]  = 0.5 * (height_lines[h_idx+1] + height_lines[h_idx+2])

        self.I_filenames = []
        for n, s in enumerate(['A', 'B']):
            i_start = i_base_start.copy()
            i_stop  = i_base_stop.copy()
            i_start[self.prop_ny] = 0.5 * (meshlines[n]   + meshlines[n+1])
            i_stop[self.prop_ny]  = i_start[self.prop_ny]

            i_name = self.lbl_temp.format('it') + s
            self.I_filenames.append(i_name)
            i_probe = self._AddProbe(CSX, i_name, p_type=1, weight=self.direction, norm_dir=self.prop_ny)
            i_probe.AddBox(i_start, i_stop)
            self.port_props.append(i_probe)

        # Excitation: two symmetric boxes (above/below strip) at feed position
        if excite != 0:
            feed_idx = np.argmin(np.abs(prop_lines - (start[self.prop_ny] + FeedShift * self.direction)))
            ex_start = np.zeros(3)
            ex_start[self.prop_ny]   = prop_lines[feed_idx]
            ex_start[self.width_ny]  = nstart[self.width_ny]
            ex_start[self.height_ny] = nstart[self.height_ny]
            ex_stop = ex_start.copy()
            ex_stop[self.prop_ny]    = prop_lines[feed_idx]
            ex_stop[self.width_ny]   = nstop[self.width_ny]
            ex_stop[self.height_ny]  = nstop[self.height_ny]

            exc_val = np.zeros(3)
            exc_val[self.height_ny] = excite
            for lbl_s, sign in [('excite_1', +1), ('excite_2', -1)]:
                exc = CSX.AddExcitation(self.lbl_temp.format(lbl_s), exc_type=0,
                                        exc_val=sign * exc_val, delay=self.delay)
                exc.AddBox(ex_start, ex_stop + sign * height_vec, priority=self.priority)
                self.port_props.append(exc)

        # Termination resistance at start
        r_start = np.array(start, dtype=float)
        r_stop  = np.array(stop,  dtype=float)
        r_stop[self.prop_ny] = r_start[self.prop_ny]
        if Feed_R > 0 and not np.isinf(Feed_R):
            lumped = CSX.AddLumpedElement(self.lbl_temp.format('resist'),
                                          ny=self.height_ny, R=2*Feed_R)
            lumped.AddBox(r_start, r_stop + height_vec,  priority=self.priority)
            lumped.AddBox(r_start, r_stop - height_vec,  priority=self.priority)
            self.port_props.append(lumped)
        elif np.isinf(Feed_R):
            pass
        elif Feed_R == 0:
            metal_prop.AddBox(r_start, r_stop + height_vec, priority=self.priority)
            metal_prop.AddBox(r_start, r_stop - height_vec, priority=self.priority)
        else:
            raise ValueError('StripLinePort {}: Feed_R must be 0 (a short), positive or inf (none), got {!r}'.format(port_nr, Feed_R))

    def ReadUIData(self, sim_path: 'PathLike', freq: 'Frequencies',
                   signal_type: 'SignalType'='pulse') -> None:
        """
        As :meth:`Port.ReadUIData`, taking the total voltage and current from
        the probe at the measurement plane.
        """
        all_u = self.u_data = UI_data(self.U_filenames, sim_path, freq, signal_type)

        # Sum paired (upper+lower) probes at each of the three positions
        uf_A = all_u.ui_f_val[0] + all_u.ui_f_val[1]
        uf_B = all_u.ui_f_val[2] + all_u.ui_f_val[3]
        uf_C = all_u.ui_f_val[4] + all_u.ui_f_val[5]
        ut_B = all_u.ui_val[2]   + all_u.ui_val[3]

        self.uf_tot = uf_B
        self.ut_tot = ut_B

        self.i_data = UI_data(self.I_filenames, sim_path, freq, signal_type)
        self.u_time = self.u_data.ui_time[0]
        self.i_time = self.i_data.ui_time[0]
        self.if_tot = 0.5 * (self.i_data.ui_f_val[0] + self.i_data.ui_f_val[1])
        self.it_tot = 0.5 * (self.i_data.ui_val[0]   + self.i_data.ui_val[1])

        unit = self.CSX.GetGrid().GetDeltaUnit()
        Et   = uf_B
        dEt  = (uf_C - uf_A) / (np.sum(np.abs(self.U_delta)) * unit)
        Ht   = self.if_tot
        dHt  = (self.i_data.ui_f_val[1] - self.i_data.ui_f_val[0]) / (np.abs(self.I_delta[0]) * unit)

        beta = np.sqrt(-dEt * dHt / (Ht * Et))
        beta[np.real(beta) < 0] *= -1
        self.beta  = beta
        self.Z_ref = np.sqrt(Et * dEt / (Ht * dHt))


class CPWPort(Port):
    """
    A coplanar waveguide with voltage probes across both gaps and current probes,
    from which the line impedance and `beta`, the propagation constant in 1/m, are
    measured. The CPW lies in the plane normal to ``prop_dir x exc_dir``.

    Create it with :meth:`openEMS.openEMS.openEMS.AddCPWPort`, which also passes the
    structure; the parameters are described there.
    """
    beta: 'ComplexArray'        # 1/m, propagation constant, set by CalcPort()
    measplane_shift: float    # drawing units, from start


    def _ReprArgs(self):
        return [('prop_dir', 'xyz'[self.prop_ny]), ('exc_dir', 'xyz'[self.width_ny]),
                ('measplane_shift', self.measplane_shift)]

    def __init__(self, CSX: ContinuousStructure, port_nr: int, metal_prop: CSProperties,
                 start: 'Vec3', stop: 'Vec3', prop_dir: 'Direction', exc_dir: 'Direction',
                 gap_width: float, excite: float=0, *, FeedShift: float=0,
                 MeasPlaneShift: Optional[float]=None, Feed_R: float=np.inf, priority: int=0,
                 PortNamePrefix: str='', delay: float=0) -> None:
        super(CPWPort, self).__init__(CSX, port_nr=port_nr, start=start, stop=stop, excite=excite,
                                   priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

        self.prop_ny = CheckNyDir(prop_dir)

        # Width direction = E-field direction across the gaps; height direction
        # (normal of the CPW plane) = cross product, as in AddCPWPort.m
        self.width_ny = CheckNyDir(exc_dir)
        if self.width_ny == self.prop_ny:
            raise ValueError('CPWPort {}: exc_dir={!r} must differ from prop_dir={!r}'.format(port_nr, exc_dir, prop_dir))
        self.height_ny = 3 - self.prop_ny - self.width_ny

        if start[self.height_ny] != stop[self.height_ny]:
            raise ValueError('CPWPort {}: the strip is flat, start and stop must be equal in its normal direction, '
                             'got start={} stop={}'.format(port_nr, _format(self.start), _format(self.stop)))

        self.direction = np.sign(stop[self.prop_ny] - start[self.prop_ny])
        if self.direction == 0:
            raise ValueError('CPWPort {}: start and stop must differ in prop_dir={!r}'.format(port_nr, prop_dir))

        nstart = np.minimum(start, stop)
        nstop  = np.maximum(start, stop)

        # CPW metal layer
        metal_prop.AddBox(np.array(start), np.array(stop), priority=self.priority)
        self.port_props.append(metal_prop)

        # Measurement plane
        measplane_pos = 0.5 * (nstart[self.prop_ny] + nstop[self.prop_ny])
        if MeasPlaneShift is not None:
            measplane_pos = start[self.prop_ny] + self.direction * MeasPlaneShift

        mesh       = CSX.GetGrid()
        prop_lines = self._MeshLines(mesh, self.prop_ny)
        idx = np.argmin(np.abs(prop_lines - measplane_pos))
        idx = max(1, min(idx, len(prop_lines) - 2))
        meshlines = prop_lines[idx-1:idx+2]
        if self.direction < 0:
            meshlines = meshlines[::-1]

        self.measplane_shift = abs(meshlines[1] - start[self.prop_ny])
        self.U_delta = np.diff(meshlines)
        i_pos = meshlines[:2] + np.diff(meshlines) / 2.0
        self.I_delta = np.diff(i_pos)

        # Half-width and gap offsets in width direction
        w_center = 0.5 * (nstart[self.width_ny] + nstop[self.width_ny])
        half_w   = 0.5 * (nstop[self.width_ny] - nstart[self.width_ny])

        w_add_start = np.zeros(3)
        w_add_stop  = np.zeros(3)
        w_add_start[self.width_ny] = half_w
        w_add_stop[self.width_ny]  = half_w + gap_width

        # Voltage probes: pairs (left/right gap) at three prop positions
        suffix_pairs = [('A1', 'A2'), ('B1', 'B2'), ('C1', 'C2')]
        self.U_filenames = []
        for n, (s1, s2) in enumerate(suffix_pairs):
            v_pt = np.zeros(3)
            v_pt[self.prop_ny]   = meshlines[n]
            v_pt[self.width_ny]  = w_center
            v_pt[self.height_ny] = start[self.height_ny]

            for s, sign in [(s1, -1), (s2, +1)]:
                u_name = self.lbl_temp.format('ut') + s
                self.U_filenames.append(u_name)
                u_probe = self._AddProbe(CSX, u_name, p_type=0, weight=0.5)
                u_probe.AddBox(v_pt + sign*w_add_start, v_pt + sign*w_add_stop,
                               priority=self.priority)
                self.port_props.append(u_probe)

        # Current probes: span CPW + gaps width, one cell in height
        height_lines = self._MeshLines(mesh, self.height_ny)
        width_lines  = self._MeshLines(mesh, self.width_ny)
        h_idx = np.argmin(np.abs(height_lines - start[self.height_ny]))
        h_idx = max(2, min(h_idx, len(height_lines) - 3))

        w_idx_start = np.argmin(np.abs(width_lines - nstart[self.width_ny]))
        w_idx_start = max(1, min(w_idx_start, len(width_lines) - 1))
        w_idx_stop  = np.argmin(np.abs(width_lines - nstop[self.width_ny]))
        w_idx_stop  = max(0, min(w_idx_stop,  len(width_lines) - 2))

        i_base_start = np.zeros(3)
        i_base_start[self.width_ny]  = 0.5 * (width_lines[w_idx_start-1] + width_lines[w_idx_start])
        i_base_start[self.height_ny] = 0.5 * (height_lines[h_idx-2] + height_lines[h_idx-1])
        i_base_stop = np.zeros(3)
        i_base_stop[self.width_ny]   = 0.5 * (width_lines[w_idx_stop]   + width_lines[w_idx_stop+1])
        i_base_stop[self.height_ny]  = 0.5 * (height_lines[h_idx+1] + height_lines[h_idx+2])

        self.I_filenames = []
        for n, s in enumerate(['A', 'B']):
            i_start = i_base_start.copy()
            i_stop  = i_base_stop.copy()
            i_start[self.prop_ny] = 0.5 * (meshlines[n]   + meshlines[n+1])
            i_stop[self.prop_ny]  = i_start[self.prop_ny]

            i_name = self.lbl_temp.format('it') + s
            self.I_filenames.append(i_name)
            i_probe = self._AddProbe(CSX, i_name, p_type=1, weight=self.direction, norm_dir=self.prop_ny)
            i_probe.AddBox(i_start, i_stop)
            self.port_props.append(i_probe)

        # Excitation: two gap boxes, E-field in the width (gap) direction
        if excite != 0:
            feed_idx = np.argmin(np.abs(prop_lines - (start[self.prop_ny] + FeedShift * self.direction)))
            ex_pt = np.zeros(3)
            ex_pt[self.prop_ny]   = prop_lines[feed_idx]
            ex_pt[self.width_ny]  = w_center
            ex_pt[self.height_ny] = start[self.height_ny]

            for lbl_s, sign in [('excite_1', -1), ('excite_2', +1)]:
                exc_val = np.zeros(3)
                exc_val[self.width_ny] = sign*excite
                exc = CSX.AddExcitation(self.lbl_temp.format(lbl_s), exc_type=0,
                                        exc_val=exc_val, delay=self.delay)
                exc.AddBox(ex_pt + sign*w_add_start, ex_pt + sign*w_add_stop,
                           priority=self.priority)
                self.port_props.append(exc)

        # Termination resistance at start — centred on w_center, one box per gap
        r_pt = np.zeros(3)
        r_pt[self.prop_ny]   = start[self.prop_ny]
        r_pt[self.width_ny]  = w_center
        r_pt[self.height_ny] = start[self.height_ny]
        if Feed_R > 0 and not np.isinf(Feed_R):
            lumped = CSX.AddLumpedElement(self.lbl_temp.format('resist'),
                                          ny=self.width_ny, R=2*Feed_R)
            for sign in [-1, +1]:
                lumped.AddBox(r_pt + sign*w_add_start, r_pt + sign*w_add_stop, priority=self.priority)
            self.port_props.append(lumped)
        elif np.isinf(Feed_R):
            pass
        elif Feed_R == 0:
            for sign in [-1, +1]:
                metal_prop.AddBox(r_pt + sign*w_add_start, r_pt + sign*w_add_stop, priority=self.priority)
        else:
            raise ValueError('CPWPort {}: Feed_R must be 0 (a short), positive or inf (none), got {!r}'.format(port_nr, Feed_R))

    def ReadUIData(self, sim_path: 'PathLike', freq: 'Frequencies',
                   signal_type: 'SignalType'='pulse') -> None:
        """
        As :meth:`Port.ReadUIData`, taking the total voltage and current from
        the probe at the measurement plane.
        """
        all_u = self.u_data = UI_data(self.U_filenames, sim_path, freq, signal_type)

        # Sum paired (left+right gap) probes at each of the three positions
        uf_A = all_u.ui_f_val[0] + all_u.ui_f_val[1]
        uf_B = all_u.ui_f_val[2] + all_u.ui_f_val[3]
        uf_C = all_u.ui_f_val[4] + all_u.ui_f_val[5]
        ut_B = all_u.ui_val[2]   + all_u.ui_val[3]

        self.uf_tot = uf_B
        self.ut_tot = ut_B

        self.i_data = UI_data(self.I_filenames, sim_path, freq, signal_type)
        self.u_time = self.u_data.ui_time[0]
        self.i_time = self.i_data.ui_time[0]
        self.if_tot = 0.5 * (self.i_data.ui_f_val[0] + self.i_data.ui_f_val[1])
        self.it_tot = 0.5 * (self.i_data.ui_val[0]   + self.i_data.ui_val[1])

        unit = self.CSX.GetGrid().GetDeltaUnit()
        Et   = uf_B
        dEt  = (uf_C - uf_A) / (np.sum(np.abs(self.U_delta)) * unit)
        Ht   = self.if_tot
        dHt  = (self.i_data.ui_f_val[1] - self.i_data.ui_f_val[0]) / (np.abs(self.I_delta[0]) * unit)

        beta = np.sqrt(-dEt * dHt / (Ht * Et))
        beta[np.real(beta) < 0] *= -1
        self.beta  = beta
        self.Z_ref = np.sqrt(Et * dEt / (Ht * dHt))


class CurvePort(Port):
    """
    A lumped port on a single mesh edge, connected to two points by thin metal
    wires.

    Create it with :meth:`openEMS.openEMS.openEMS.AddCurvePort`, which also passes the
    structure; the parameters are described there.
    """

    def _ReprArgs(self):
        return [('R', self.R)]

    def __init__(self, CSX: ContinuousStructure, port_nr: int, R: float, start: 'Vec3',
                 stop: 'Vec3', excite: float=0, *, priority: int=0, PortNamePrefix: str='',
                 delay: float=0) -> None:
        super(CurvePort, self).__init__(CSX, port_nr=port_nr, start=start, stop=stop, excite=excite,
                                        priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)
        if not R >= 0:
            raise ValueError('CurvePort {}: R must be 0 (a short) or positive, in ohm, got {!r}'.format(port_nr, R))
        self.R     = R
        self.Z_ref = R

        mesh  = CSX.GetGrid()
        unit  = mesh.GetDeltaUnit()
        lines = [self._MeshLines(mesh, n) for n in range(3)]

        # Find dominant direction
        delta = np.abs(self.stop - self.start)
        self.port_dir = int(np.argmax(delta))
        dir1 = (self.port_dir + 1) % 3
        dir2 = (self.port_dir + 2) % 3

        # Normalise so start < stop in port direction
        if self.start[self.port_dir] <= self.stop[self.port_dir]:
            nstart, nstop = np.array(self.start), np.array(self.stop)
        else:
            nstart, nstop = np.array(self.stop),  np.array(self.start)

        # Snap all coordinates to nearest mesh lines
        snap = lambda v, ln: (np.argmin(np.abs(ln - v)), ln[np.argmin(np.abs(ln - v))])
        s_idx = [snap(nstart[d], lines[d])[0] for d in range(3)]
        e_idx = [snap(nstop[d],  lines[d])[0] for d in range(3)]

        if abs(s_idx[self.port_dir] - e_idx[self.port_dir]) != 1:
            # Port spans more than one cell; find one-cell edge at midpoint
            mid = 0.5 * (nstart[self.port_dir] + nstop[self.port_dir])
            p_idx  = np.argmin(np.abs(lines[self.port_dir] - mid))
            p1_idx = np.argmin(np.abs(lines[dir1] - 0.5*(nstart[dir1]+nstop[dir1])))
            p2_idx = np.argmin(np.abs(lines[dir2] - 0.5*(nstart[dir2]+nstop[dir2])))

            port_start_idx = [0, 0, 0]
            port_start_idx[self.port_dir] = p_idx
            port_start_idx[dir1]          = p1_idx
            port_start_idx[dir2]          = p2_idx
            port_stop_idx = port_start_idx[:]
            port_stop_idx[self.port_dir]  = p_idx + 1

            # PEC curves connecting user coordinates to port edge
            edge_start = np.array([lines[d][port_start_idx[d]] for d in range(3)])
            edge_stop  = np.array([lines[d][port_stop_idx[d]]  for d in range(3)])

            metal_name = self.lbl_temp.format('PEC')
            metal_prop = CSX.AddMetal(metal_name)
            self.port_props.append(metal_prop)
            for user_pt in [nstart, nstop]:
                near = edge_start if np.linalg.norm(user_pt - edge_start) <= np.linalg.norm(user_pt - edge_stop) else edge_stop
                metal_prop.AddCurve(
                    [[user_pt[0], near[0]], [user_pt[1], near[1]], [user_pt[2], near[2]]],
                    priority=self.priority)
        else:
            port_start_idx = s_idx
            port_stop_idx  = e_idx
            edge_start = np.array([lines[d][port_start_idx[d]] for d in range(3)])
            edge_stop  = np.array([lines[d][port_stop_idx[d]]  for d in range(3)])

        # Cell-size margins for the current probe box in the transverse plane
        delta1_n = lines[dir1][port_start_idx[dir1]] - lines[dir1][port_start_idx[dir1]-1]
        delta1_p = lines[dir1][port_start_idx[dir1]+1] - lines[dir1][port_start_idx[dir1]]
        delta2_n = lines[dir2][port_start_idx[dir2]] - lines[dir2][port_start_idx[dir2]-1]
        delta2_p = lines[dir2][port_start_idx[dir2]+1] - lines[dir2][port_start_idx[dir2]]

        i_start = edge_start.copy()
        i_stop  = edge_stop.copy()
        i_start[dir1] -= delta1_n / 2
        i_stop[dir1]  += delta1_p / 2
        i_start[dir2] -= delta2_n / 2
        i_stop[dir2]  += delta2_p / 2
        # Current probe is in transverse plane; set prop coordinate to midpoint
        mid_prop = 0.5 * (edge_start[self.port_dir] + edge_stop[self.port_dir])
        i_start[self.port_dir] = mid_prop
        i_stop[self.port_dir]  = mid_prop

        # Voltage probe (with weight=-1 to get correct sign) and current probe
        self.U_filenames = [self.lbl_temp.format('ut')]
        u_probe = self._AddProbe(CSX, self.U_filenames[0], p_type=0, weight=-1)
        u_probe.AddBox(edge_start, edge_stop)
        self.port_props.append(u_probe)

        self.I_filenames = [self.lbl_temp.format('it')]
        i_probe = self._AddProbe(CSX, self.I_filenames[0], p_type=1, weight=1)
        i_probe.AddBox(i_start, i_stop)
        self.port_props.append(i_probe)

        # Lumped resistance or short
        if R > 0 and not np.isinf(R):
            lumped = CSX.AddLumpedElement(self.lbl_temp.format('resist'),
                                          ny=self.port_dir, R=R)
            lumped.AddBox(edge_start, edge_stop, priority=self.priority)
            self.port_props.append(lumped)
        elif R == 0:
            metal_name2 = self.lbl_temp.format('short')
            short_prop  = CSX.AddMetal(metal_name2)
            short_prop.AddBox(edge_start, edge_stop, priority=self.priority)
            self.port_props.append(short_prop)

        # Excitation
        if excite:
            exc_dir_vec = excite*(np.array(port_stop_idx) != np.array(port_start_idx)).astype(float)
            exc = CSX.AddExcitation(self.lbl_temp.format('excite'), exc_type=0,
                                    exc_val=exc_dir_vec, delay=self.delay)
            exc.AddBox(edge_start, edge_stop, priority=self.priority)
            self.port_props.append(exc)

    def CalcPort(self, sim_path: 'PathLike', freq: 'Frequencies',
                 ref_impedance: 'Impedance | None'=None, ref_plane_shift: Optional[float]=None,
                 signal_type: 'SignalType'='pulse') -> None:
        """
        As :meth:`Port.CalcPort`, the reference impedance being the port resistance `R`
        by default. A curve port has no reference plane to move, `ref_plane_shift` is
        ignored.
        """
        if ref_impedance is None:
            self.Z_ref = self.R
        if ref_plane_shift is not None:
            warnings.warn('CurvePort does not support a reference plane shift, ignoring it', stacklevel=2)
        super(CurvePort, self).CalcPort(sim_path, freq, ref_impedance, None, signal_type)

