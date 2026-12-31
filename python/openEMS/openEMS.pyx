# -*- coding: utf-8 -*-
# cython: language_level=3, embedsignature=True, embedsignature.format=python, annotation_typing=False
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

import os, sys, glob
import numpy as np
import h5py
cimport openEMS
from openEMS import ports, nf2ff, automesh
from pathlib import Path

from openEMS.utilities import _format

# the arguments of openEMS()
_SETTINGS = ('NrTS', 'EndCriteria', 'MaxTime', 'OverSampling', 'CoordSystem', 'MultiGrid',
             'TimeStep', 'TimeStepFactor', 'TimeStepMethod', 'CellConstantMaterial',
             'SeamlessMetal')

def _side_values(name, val, bc, used, sides):
    # an option of SetBoundaryCond() that only the boundary condition bc has: its values for the six sides, 0 is the default
    if val is None or np.ndim(val)==0:
        if val is not None and not any(used):
            raise ValueError("SetBoundaryCond: {} is given, but no side is '{}'".format(name, bc))
        val = [val if u else None for u in used]
    if not len(val)==6:
        raise ValueError('SetBoundaryCond: {} needs one value or 6, got {}'.format(name, len(val)))
    for n in range(6):
        if val[n] is not None and not used[n]:
            raise ValueError("SetBoundaryCond: {} is given for {}, which is not '{}'".format(name, sides[n], bc))
        if val[n] is not None and not (val[n]>0 and np.isfinite(val[n])):
            raise ValueError('SetBoundaryCond: {} is {!r} for {}, needs a positive value'.format(name, val[n], sides[n]))
    return [0 if v is None else v for v in val]

cdef class openEMS:
    """
    The FDTD solver: its settings, the excitation, the boundary conditions, the
    ports, and the simulation run.

    The order in a script: create it, set the excitation and the boundary
    conditions, link a CSXCAD structure with :meth:`SetCSX`, add the materials and
    the mesh with CSXCAD, add the ports, :meth:`Run`, evaluate the ports and the
    far field. ``help(openEMS)`` for the package says more.

    Parameters
    ----------
    NrTS : float, optional
        Maximum number of timesteps, default 1e9.
    EndCriteria : float, optional
        Stop once the field energy has fallen to this fraction of its maximum,
        default 1e-6 (-60 dB). 0 runs all timesteps.
    MaxTime : float, optional
        Maximum simulated time in s (not the run time of the computer). No limit
        by default.
    OverSampling : int, optional
        Sampling of the time domain probes and dumps as a multiple of the Nyquist
        rate, default 4, see :meth:`SetOverSampling`.
    CoordSystem : {0, 1}, optional
        0 Cartesian (default), 1 cylindrical.
    MultiGrid : sequence of float, optional
        Radii of the cylindrical sub-grids, in drawing units, see
        :meth:`SetMultiGrid`.
    TimeStep : float, optional
        Force this timestep, in s. If it is too large, the largest stable one is used.
    TimeStepFactor : float, optional
        Reduce the computed timestep by this factor, ``0 < factor <= 1``.
    TimeStepMethod : {1, 3}, optional
        How the timestep is computed: 1 CFL, 3 Rennings (default).
    CellConstantMaterial : bool, optional
        One material per mesh cell, needed for SAR, default False, see
        :meth:`SetCellConstantMaterial`.
    SeamlessMetal : bool, optional
        Mesh metal without gaps, default False, see :meth:`SetSeamlessMetal`.

    Examples
    --------
    A dipole feed in free space, all in mm, and its reflection coefficient:

    >>> import os
    >>> import numpy as np
    >>> from CSXCAD import ContinuousStructure
    >>> from openEMS import openEMS
    >>> FDTD = openEMS(NrTS=100, EndCriteria=1e-4)
    >>> FDTD.SetGaussExcite(2e9, 1e9)
    >>> FDTD.SetBoundaryCond(['MUR']*6)
    >>> CSX = ContinuousStructure()
    >>> FDTD.SetCSX(CSX)
    >>> mesh = CSX.GetGrid()
    >>> mesh.SetDeltaUnit(1e-3)
    >>> for direction in 'xyz':
    ...     mesh.SetLines(direction, np.arange(-20, 21, 2))
    >>> port = FDTD.AddLumpedPort(1, 50, [0, 0, -2], [0, 0, 2], 'z', excite=1)
    >>> sim_path = os.path.abspath('dipole')     # Run() changes into it
    >>> FDTD.Run(sim_path)
    >>> port.CalcPort(sim_path, np.linspace(1e9, 3e9, 11))
    >>> s11 = port.uf_ref / port.uf_inc
    >>> s11.shape
    (11,)

    What is set shows when printed:

    >>> FDTD
    openEMS(NrTS=100, EndCriteria=0.0001, BC=['MUR', 'MUR', 'MUR', 'MUR', 'MUR', 'MUR'], excite=Gauss(f0=2e+09, fc=1e+09))
    >>> port
    LumpedPort(1, R=50, p_dir='z', start=[0, 0, -2], stop=[0, 0, 2], excite=1, results for 11 frequencies 1e+09 ... 3e+09 Hz)
    """
    @staticmethod
    def WelcomeScreen() -> None:
        """
        Print the openEMS welcome screen.
        """
        _openEMS.WelcomeScreen()

    def __cinit__(self, *args, **kw):
        self.thisptr = new _openEMS()
        self.__CSX = None
        self.SetNumberOfTimeSteps(1e9)
        # the arguments of a subclass count even if it does not pass them on to
        # __init__(), which checks them
        openEMS.__init__(self, **{name: kw[name] for name in _SETTINGS if name in kw})

    def __init__(self, *, NrTS: float | None=None, EndCriteria: float | None=None,
                 MaxTime: float | None=None, OverSampling: int | None=None,
                 CoordSystem: CoordSystemType | None=None, MultiGrid: Lines | None=None,
                 TimeStep: float | None=None, TimeStepFactor: float | None=None,
                 TimeStepMethod: int | None=None, CellConstantMaterial: bool | int | None=None,
                 SeamlessMetal: bool | int | None=None) -> None:
        """
        Create a simulation; the arguments are described at :class:`openEMS`.
        """
        if NrTS is not None:
            self.SetNumberOfTimeSteps(NrTS)
        if EndCriteria is not None:
            self.SetEndCriteria(EndCriteria)
        if MaxTime is not None:
            self.SetMaxTime(MaxTime)
        if OverSampling is not None:
            self.SetOverSampling(OverSampling)
        if CoordSystem is not None:
            self.SetCoordSystem(CoordSystem)
        if TimeStep is not None:
            self.SetTimeStep(TimeStep)
        if TimeStepFactor is not None:
            self.SetTimeStepFactor(TimeStepFactor)
        if TimeStepMethod is not None:
            self.SetTimeStepMethod(TimeStepMethod)
        if CellConstantMaterial is not None:
            self.SetCellConstantMaterial(CellConstantMaterial)
        if SeamlessMetal is not None:
            self.SetSeamlessMetal(SeamlessMetal)
        if MultiGrid is not None:
            self.SetMultiGrid(MultiGrid)

    def __repr__(self) -> str:
        args = []
        def add(name, value, default):
            if value != default:
                args.append('{}={}'.format(name, _format(value)))
        add('NrTS', self.thisptr.GetNumberOfTimeSteps(), 1000000000)
        add('EndCriteria', self.thisptr.GetEndCriteria(), 1e-6)
        add('MaxTime', self.thisptr.GetMaxTime(), 0)
        add('OverSampling', self.thisptr.GetOverSampling(), 4)
        add('CoordSystem', int(self.thisptr.GetCylinderCoords()), 0)
        add('MultiGrid', list(self.thisptr.GetCylinderMultiGrid()), [])
        add('TimeStep', self.thisptr.GetTimeStep(), 0)
        add('TimeStepFactor', self.thisptr.GetTimeStepFactor(), 1)
        add('TimeStepMethod', self.thisptr.GetTimeStepMethod(), 3)
        add('CellConstantMaterial', self.thisptr.GetCellConstantMaterial(), False)
        add('SeamlessMetal', self.thisptr.GetSeamlessMetal(), False)

        BC = []
        for n in range(6):
            bc = self.thisptr.Get_BC_Type(n)
            BC.append('PML_{}'.format(self.thisptr.Get_PML_Size(n)) if bc == 3 else ('PEC', 'PMC', 'MUR', None, 'IMP')[bc])
        add('BC', BC, ['PEC']*6)
        add('IMP_Impedance', [self.thisptr.Get_IMP_Impedance(n) or None if bc == 'IMP' else None for n, bc in enumerate(BC)], [None]*6)
        add('MUR_PhaseVelocity', [self.thisptr.Get_Mur_PhaseVel(n) or None if bc == 'MUR' else None for n, bc in enumerate(BC)], [None]*6)

        # Excitation::ExciteTypes, -1 is none
        kind = self.thisptr.GetExciteType()
        f0 = 'f0={}'.format(_format(self.thisptr.GetExciteCenterFreq()))
        if kind == 0:
            dc = ', dc_free=True' if self.thisptr.GetExciteDCFree() else ''
            args.append('excite=Gauss({}, fc={}{})'.format(f0, _format(self.thisptr.GetExciteCutOffFreq()), dc))
        elif kind == 1:
            args.append('excite=Sine({})'.format(f0))
        elif kind == 2:
            args.append('excite=Dirac()')
        elif kind == 3:
            args.append('excite=Step()')
        elif kind == 10:
            args.append('excite=Custom({})'.format(f0))
        return 'openEMS({})'.format(', '.join(args))

    def __dealloc__(self):
        # deletes the C++ structure too, which invalidates its wrapper for us
        del self.thisptr

    def Reset(self) -> None:
        """
        Delete the structure and the excitation, and set the settings back to
        their defaults, except the maximum number of timesteps (`NrTS`).
        """
        # Reset destroys the structure, which invalidates its wrapper
        self.__CSX = None
        self.thisptr.Reset()

    def SetNumberOfTimeSteps(self, val: float) -> None:
        """
        Set the maximum number of timesteps.

        Parameters
        ----------
        val : float
            Number of timesteps, default 1e9. The simulation stops earlier if the end
            criteria (:meth:`SetEndCriteria`) or :meth:`SetMaxTime` is reached.
        """
        self.thisptr.SetNumberOfTimeSteps(val)

    def SetEndCriteria(self, val: float) -> None:
        """
        Stop the simulation once the energy of the fields has decayed, or with a
        sine excitation once the steady state is reached.

        Parameters
        ----------
        val : float
            Fraction of the maximum energy (sine: of the change from one period to
            the next), default 1e-6 (-60 dB). 1e-4 or less is recommended, 0 runs
            all timesteps.
        """
        if not val >= 0:
            raise ValueError('SetEndCriteria: must be a fraction of the energy, 0 or positive, got {!r}'.format(val))
        self.thisptr.SetEndCriteria(val)

    def SetOverSampling(self, val: int) -> None:
        """
        Set the sampling of the time domain dumps and probes.

        Frequency domain dumps and probes at a frequency f are sampled at the rate
        ``f + 2*f_max`` or more, ``f_max`` being the highest excited frequency. A box
        with its own ``over_sampling`` (CSXCAD ``AddDump`` or ``AddProbe``) uses that
        instead of this value, which can also be less.

        Parameters
        ----------
        val : int
            Multiple of the Nyquist rate, default 4.
        """
        if not val >= 1:
            raise ValueError('SetOverSampling: must be at least 1, got {!r}'.format(val))
        self.thisptr.SetOverSampling(val)

    def SetCellConstantMaterial(self, val: bool | int) -> None:
        """
        Assume that the material is constant inside each mesh cell. (Advanced option)

        By default the material of a Yee cell is probed at four quarter-cell
        positions per field component, so a cell crossing a material boundary gets a
        blended effective permittivity and conductivity. With this option it is probed
        at the cell center, which makes every cell materially homogeneous.

        SAR simulations need this: the SAR calculation uses one conductivity and
        density per cell, which only matches what the simulation stepped with if the
        cells are homogeneous. IEC/IEEE 62704-1 also requires one material per voxel.

        Parameters
        ----------
        val : bool
            True to enable, default False.
        """
        self.thisptr.SetCellConstantMaterial(val)

    def SetSeamlessMetal(self, val: bool | int) -> None:
        """
        Mesh metal without gaps. (Advanced option)

        Each surface goes to the nearest mesh planes, and what is connected stays
        connected. A sheet stays open at its rim, a solid is closed. By default an
        edge of the mesh is metal if its midpoint is inside, which leaves stray edges
        on curved, rotated or imported bodies and can lose metal thinner than a cell.

        This is the default for every metal that does not say so itself;
        ``CSX.AddMetal(name, seamless=...)`` decides for one of them. Conducting sheets
        are not affected.

        It is meant for thin, tilted or imported metal. A well resolved round line,
        e.g. a coax, has no gaps to close; ``seamless=False`` gives the better
        impedance there. The surface may move by up to half a cell, over the edges of a
        source next to it. The metal takes these edges from a soft E-field source,
        unless the source has the higher priority.

        Parameters
        ----------
        val : bool
            True to enable, default False.
        """
        self.thisptr.SetSeamlessMetal(val)

    def SetCoordSystem(self, val: CoordSystemType) -> None:
        """
        Set the coordinate system of the mesh.

        Parameters
        ----------
        val : {0, 1}
            0 Cartesian (default), 1 cylindrical, with the directions r, a (angle in
            radians) and z.
        """
        if not (val==0 or val==1):
            raise ValueError('SetCoordSystem: must be 0 (Cartesian) or 1 (cylindrical), got {!r}'.format(val))
        if val==0:
            self.thisptr.SetCylinderCoords(False)
        elif val==1:
            self.thisptr.SetCylinderCoords(True)

    def SetMultiGrid(self, radii: Lines) -> None:
        """
        Coarser sub-grids in the angle direction inside of the given radii, for a
        cylindrical mesh.

        Parameters
        ----------
        radii : sequence of float
            Radii in drawing units, one sub-grid each.

        See Also
        --------
        SetCylinderCoords
        """
        if not len(radii)>0:
            raise ValueError('SetMultiGrid: radii is empty')

        grid_str = ','.join(['{}'.format(x) for x in radii])
        self.thisptr.SetupCylinderMultiGrid(grid_str.encode('UTF-8'))

    def SetCylinderCoords(self) -> None:
        """
        Use cylindrical coordinates, the same as ``SetCoordSystem(1)``.

        See Also
        --------
        SetMultiGrid
        """
        self.thisptr.SetCylinderCoords(True)

    def SetTimeStepMethod(self, val: int) -> None:
        """
        Set how the timestep is computed. (Advanced option)

        Parameters
        ----------
        val : {1, 3}
            1 the CFL criterion, 3 the criterion of Rennings (default), which allows a
            larger timestep.
        """
        if not val in (1, 3):
            raise ValueError('SetTimeStepMethod: must be 1 or 3, got {!r}'.format(val))
        self.thisptr.SetTimeStepMethod(val)

    def SetTimeStep(self, val: float) -> None:
        """
        Force a timestep. (Advanced option)

        One that is too large is reduced to the largest stable one, with a warning.
        :meth:`SetTimeStepFactor` reduces the computed one.

        Parameters
        ----------
        val : float
            Timestep in s.
        """
        if not val >= 0:
            raise ValueError('SetTimeStep: must be 0 or positive, in s, got {!r}'.format(val))
        self.thisptr.SetTimeStep(val)

    def SetTimeStepFactor(self, val: float) -> None:
        """
        Reduce the computed timestep, e.g. if a simulation is unstable.

        Parameters
        ----------
        val : float
            Factor, ``0 < val <= 1``.
        """
        if not 0 < val <= 1:
            raise ValueError('SetTimeStepFactor: must be 0 < val <= 1, got {!r}'.format(val))
        self.thisptr.SetTimeStepFactor(val)

    def SetMaxTime(self, val: float) -> None:
        """
        Set the maximum simulated time, i.e. the physical time the fields are
        propagated for. This is not a limit on the run time: openEMS divides it by the
        timestep and uses the result as a limit on the number of timesteps.

        The simulated time also sets the frequency resolution of the result,
        ``df = 1/val``, which is the usual way to choose it. RF simulations need some
        nanoseconds.

        Parameters
        ----------
        val : float
            Simulated time in s.
        """
        if not val >= 0:
            raise ValueError('SetMaxTime: must be 0 or positive, in s, got {!r}'.format(val))
        self.thisptr.SetMaxTime(val)

    def SetGaussExcite(self, f0: float, fc: float, dc_free: bool | int=False) -> None:
        """
        Excite with a Gaussian pulse, the usual signal for S-parameters and broadband
        results.

        Parameters
        ----------
        f0 : float
            Center frequency in Hz.
        fc : float
            -20 dB cutoff in Hz: the pulse covers ``f0-fc`` to ``f0+fc``.
        dc_free : bool, optional
            Use a sine instead of a cosine carrier, so the pulse has no DC part and
            leaves no static charge behind, default False. The spectrum falls to zero at
            DC below about ``f0-fc``. With ``f0=0`` the pulse is the derivative of the
            Gaussian, with its peak at about ``0.47*fc``.

        Examples
        --------
        >>> from openEMS import openEMS
        >>> FDTD = openEMS()
        >>> FDTD.SetGaussExcite(2.4e9, 1e9)      # 1.4 GHz to 3.4 GHz
        """
        self.thisptr.SetGaussExcite(f0, fc, dc_free)

    def SetSinusExcite(self, f0: float) -> None:
        """
        Excite with a sine of one frequency. The run ends once the fields do not
        change from one period to the next any more (:meth:`SetEndCriteria`), or at
        `NrTS` or `MaxTime`.

        Parameters
        ----------
        f0 : float
            Frequency in Hz.
        """
        if not f0 > 0:
            raise ValueError('SetSinusExcite: f0 must be positive, in Hz, got {!r}'.format(f0))
        self.thisptr.SetSinusExcite(f0)

    def SetDiracExcite(self, f_max: float) -> None:
        """
        Excite with a Dirac pulse, one timestep long. It is not band limited: dumps
        and probes record every timestep, which writes large files, so limit `NrTS`.

        Parameters
        ----------
        f_max : float
            Highest frequency of interest in Hz, only used to fit conducting sheets
            and lossy metal.
        """
        self.thisptr.SetDiracExcite(f_max)

    def SetStepExcite(self, f_max: float) -> None:
        """
        Excite with a step, a signal that stays on. The end criteria is never
        reached: limit the run with `NrTS` or `MaxTime`. Dumps and probes record
        every timestep.

        Parameters
        ----------
        f_max : float
            Highest frequency of interest in Hz, only used to fit conducting sheets
            and lossy metal.
        """
        self.thisptr.SetStepExcite(f_max)

    def SetCustomExcite(self, _str: str, f0: float, fmax: float) -> None:
        """
        Excite with a signal given as a formula.

        Parameters
        ----------
        _str : str
            The signal as a function of the time ``t`` in s, in the syntax of the
            `Function Parser for C++ <http://warp.povusers.org/FunctionParser/fparser.html>`_,
            with the constants ``pi`` and ``e``.
        f0 : float
            Frequency of the signal in Hz.
        fmax : float
            Highest frequency in Hz. The larger of the two sets how often probes
            and dumps are sampled.

        Notes
        -----
        The signal is tabulated for all timesteps during the setup: limit them
        with `NrTS` or :meth:`SetMaxTime`, the default of 1e9 takes minutes and
        gigabytes.

        Examples
        --------
        A sine that is ramped up:

        >>> from openEMS import openEMS
        >>> FDTD = openEMS(NrTS=1e4)
        >>> FDTD.SetCustomExcite('(1-exp(-(t/1e-9)^2))*sin(2*pi*1e9*t)', 1e9, 1e9)
        """
        self.thisptr.SetCustomExcite(_str.encode('UTF-8'), f0, fmax)

    def SetBoundaryCond(self, BC: BoundaryConds, IMP_Impedance: float | Sequence[float | None] | None = None,
                        MUR_PhaseVelocity: float | Sequence[float | None] | None = None) -> None:
        """
        Set the boundary conditions at the six sides of the mesh.

        Parameters
        ----------
        BC : sequence of 6
            For xmin, xmax, ymin, ymax, zmin, zmax, each one of:

            * 0 or ``'PEC'``: perfect electric conductor, the default
            * 1 or ``'PMC'``: perfect magnetic conductor, e.g. for a symmetry plane
            * 2 or ``'MUR'``: a simple absorbing boundary
            * 3 or ``'PML_8'``: absorbing layers (PML). ``'PML_<cells>'`` sets the
              depth, 3 keeps the depth set before, 8 cells by default
            * 4 or ``'IMP'``: an impedance matching absorbing boundary, as simple as
              ``'MUR'``, but it does not make the fields grow if a structure ends close to it

            Antennas need an absorbing boundary on all open sides. A PML takes cells of
            the mesh, so leave at least a quarter wavelength to the structure.
        IMP_Impedance : float or sequence of 6, optional
            Wave impedance in Ohm of the ``'IMP'`` boundaries, one for all or one per
            side, e.g. that of a waveguide mode. Default (None, also for a single
            side): that of the material at the boundary.
        MUR_PhaseVelocity : float or sequence of 6, optional
            Phase velocity in m/s of the ``'MUR'`` boundaries, in the same way: that of the
            wave that arrives there, e.g. of a waveguide mode.

        Examples
        --------
        >>> from openEMS import openEMS
        >>> FDTD = openEMS()
        >>> FDTD.SetBoundaryCond(['PML_8', 'PML_8', 'MUR', 'MUR', 'PEC', 'MUR'])

        A waveguide along z, matched to a mode of 500 Ohm at both ends:

        >>> FDTD.SetBoundaryCond(['PEC', 'PEC', 'PEC', 'PEC', 'IMP', 'IMP'], IMP_Impedance=500)
        """
        sides = ('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax')
        if not len(BC)==6:
            raise ValueError('SetBoundaryCond: needs 6 entries (xmin, xmax, ymin, ymax, zmin, zmax), got {}'.format(len(BC)))
        for n, bc in enumerate(BC):
            if isinstance(bc, (int, np.integer)) and 0<=bc<=4:
                self.thisptr.Set_BC_Type(n, bc)
            elif bc in ('PEC', 'PMC', 'MUR'):
                self.thisptr.Set_BC_Type(n, ('PEC', 'PMC', 'MUR').index(bc))
            elif bc == 'IMP':
                self.thisptr.Set_BC_Type(n, 4)
            elif isinstance(bc, str) and bc.startswith('PML_') and bc[4:].isdigit():
                self.thisptr.Set_BC_PML(n, int(bc[4:]))
            else:
                raise ValueError("SetBoundaryCond: {} is {!r}, needs 'PEC', 'PMC', 'MUR', 'IMP', 'PML_8' (or another number of "
                                 "cells) or 0..4".format(sides[n], bc))

        Z = _side_values('IMP_Impedance', IMP_Impedance, 'IMP', [self.thisptr.Get_BC_Type(n)==4 for n in range(6)], sides)
        v = _side_values('MUR_PhaseVelocity', MUR_PhaseVelocity, 'MUR', [self.thisptr.Get_BC_Type(n)==2 for n in range(6)], sides)
        for n in range(6):
            self.thisptr.Set_IMP_Impedance(n, Z[n])
            self.thisptr.Set_Mur_PhaseVel(n, v[n])

    def AddLumpedPort(self, port_nr: int, R: float, start: Vec3, stop: Vec3, p_dir: Direction,
                      excite: float=0, *, priority: int=0, PortNamePrefix: str='', delay: float=0,
                      edges2grid: str | None=None) -> LumpedPort:
        """
        Add a lumped port: a resistance between two points, probes for its voltage
        and current, and a source if it is excited.

        The port is evaluated with ``port.CalcPort(sim_path, freq)``, which refers the
        results to `R`.

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        R : float
            Resistance in ohm, also the reference impedance. 0 is a short.
        start, stop : sequence of 3 floats
            Two corners of the port box, in drawing units. They have to differ in
            direction `p_dir`, and the mesh needs lines there.
        p_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of the port's electric field (in cylindrical coordinates also
            'r' and 'a').
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.
        edges2grid : str, optional
            Add mesh lines at `start` and `stop` in these directions, e.g. 'xy' or
            'all'.

        Returns
        -------
        openEMS.ports.LumpedPort
            The port.

        Examples
        --------
        A 50 ohm feed through a 1.6 mm substrate:

        >>> import numpy as np
        >>> from CSXCAD import ContinuousStructure
        >>> from openEMS import openEMS
        >>> FDTD = openEMS()
        >>> CSX = ContinuousStructure()
        >>> FDTD.SetCSX(CSX)
        >>> mesh = CSX.GetGrid()
        >>> mesh.SetDeltaUnit(1e-3)                  # mm
        >>> port = FDTD.AddLumpedPort(1, 50, [5, 0, 0], [5, 0, 1.6], 'z', excite=1,
        ...                           priority=5, edges2grid='xy')
        >>> mesh.GetLines('x').tolist()
        [5.0]
        """
        if self.__CSX is None:
            raise RuntimeError('AddLumpedPort: no structure, call SetCSX() first')
        port = ports.LumpedPort(self.__CSX, port_nr, R, start, stop, p_dir, excite, priority=priority,
                                PortNamePrefix=PortNamePrefix, delay=delay)
        if edges2grid is not None:
            grid = self.__CSX.GetGrid()
            for n in automesh._MultiDirs(edges2grid):
                grid.AddLine(n, start[n])
                if start[n] != stop[n]:
                    grid.AddLine(n, stop[n])
        return port

    def AddCurvePort(self, port_nr: int, R: float, start: Vec3, stop: Vec3, excite: float=0, *,
                     priority: int=0, PortNamePrefix: str='', delay: float=0) -> CurvePort:
        """
        Add a port on a single mesh edge, connected to two points by thin metal wires.

        The edge is the one in the middle between the points, along the direction in
        which they are furthest apart. The mesh has to be complete before.

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        R : float
            Resistance in ohm, also the reference impedance. 0 is a short.
        start, stop : sequence of 3 floats
            The two points, in drawing units.
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.

        Returns
        -------
        openEMS.ports.CurvePort
            The port.
        """
        if self.__CSX is None:
            raise RuntimeError('AddCurvePort: no structure, call SetCSX() first')
        return ports.CurvePort(self.__CSX, port_nr, R, start, stop, excite, priority=priority,
                               PortNamePrefix=PortNamePrefix, delay=delay)

    def AddWaveGuidePort(self, port_nr: int, start: Vec3, stop: Vec3, p_dir: Direction,
                         E_func: ModeFunction | None=None, H_func: ModeFunction | None=None,
                         kc: float=0.0, excite: float=0, excite_type: int=0,
                         E_file: str | None=None, H_file: str | None=None, *,
                         local_origin: Vec3 | str | None=None, priority: int=0,
                         PortNamePrefix: str='', delay: float=0) -> WaveguidePort:
        """
        Add a waveguide port with a mode profile of your own.

        The source is in the plane at `start`, the probes are in the plane at `stop`,
        which the results refer to. For rectangular and circular guides there are
        :meth:`AddRectWaveGuidePort` and :meth:`AddCircWaveGuidePort`.

        Give the mode either as formulas (`E_func`, `H_func`) or as files (`E_file`,
        `H_file`).

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        start, stop : sequence of 3 floats
            Corners of the port box, in drawing units.
        p_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of propagation, from `start` to `stop`.
        E_func, H_func : list of 3 str, optional
            The mode's E and H fields, one formula per component, or 0, as for the
            function parser of CSXCAD, in drawing units.
        kc : float, optional
            Cutoff wavenumber of the mode in 1/m, e.g. ``pi/a`` for TE10 with `a` in m.
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        excite_type : int, optional
            Type of the source: 0 (default) soft E-field, 1 hard E-field, 2 soft
            H-field, 3 hard H-field.
        E_file, H_file : str, optional
            HDF5 files with the mode's fields.
        local_origin : sequence of 3 floats, 'corner' or 'center', optional
            Origin of the coordinates of the mode fields, see
            :class:`openEMS.ports.WaveguidePort`. Default: no shift.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.

        Returns
        -------
        openEMS.ports.WaveguidePort
            The port.
        """
        if self.__CSX is None:
            raise RuntimeError('AddWaveGuidePort: no structure, call SetCSX() first')
        return ports.WaveguidePort(self.__CSX, port_nr, start, stop, p_dir, E_func, H_func, kc, excite,
                                   excite_type, E_file, H_file, local_origin=local_origin, priority=priority,
                                   PortNamePrefix=PortNamePrefix, delay=delay)

    def AddRectWaveGuidePort(self, port_nr: int, start: Vec3, stop: Vec3, p_dir: Direction,
                             a: float, b: float, mode_name: str, excite: float=0, *,
                             local_origin: Vec3 | str | None='corner', excite_type: int=0,
                             priority: int=0, PortNamePrefix: str='', delay: float=0) -> RectWGPort:
        """
        Add a port for a TE mode of a rectangular waveguide.

        The source is in the plane at `start`, the probes are in the plane at `stop`,
        which the results refer to. The walls of the guide are not created. Set the
        drawing unit (``SetDeltaUnit``) before: the mode profile is built with it.

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        start, stop : sequence of 3 floats
            Corners of the port box, in drawing units, spanning the cross section.
        p_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of propagation, from `start` to `stop`.
        a, b : float
            Width and height of the guide in m (not drawing units), along the two
            directions that follow `p_dir` (x: y and z, y: z and x, z: x and y).
        mode_name : str
            Mode, e.g. 'TE10'. Only TE modes.
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        local_origin : sequence of 3 floats, 'corner' or 'center', optional
            Origin of the mode formulas, default the corner of the port box.
        excite_type : int, optional
            Type of the source: 0 (default) soft E-field, 1 hard E-field, 2 soft
            H-field, 3 hard H-field.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.

        Returns
        -------
        openEMS.ports.RectWGPort
            The port.

        Examples
        --------
        The two ports of a WR90 guide:

        >>> import numpy as np
        >>> from CSXCAD import ContinuousStructure
        >>> from openEMS import openEMS
        >>> FDTD = openEMS()
        >>> CSX = ContinuousStructure()
        >>> FDTD.SetCSX(CSX)
        >>> mesh = CSX.GetGrid()
        >>> mesh.SetDeltaUnit(1e-3)                  # mm
        >>> mesh.SetLines('x', np.linspace(0, 22.86, 24))
        >>> mesh.SetLines('y', np.linspace(0, 10.16, 11))
        >>> mesh.SetLines('z', np.linspace(0, 100, 101))
        >>> a, b = 22.86e-3, 10.16e-3                 # m
        >>> port1 = FDTD.AddRectWaveGuidePort(1, [0, 0, 10], [22.86, 10.16, 15], 'z',
        ...                                   a, b, 'TE10', excite=1)
        >>> port2 = FDTD.AddRectWaveGuidePort(2, [0, 0, 90], [22.86, 10.16, 85], 'z',
        ...                                   a, b, 'TE10')
        >>> round(float(port1.kc), 1)                 # 1/m
        137.4
        """
        if self.__CSX is None:
            raise RuntimeError('AddRectWaveGuidePort: no structure, call SetCSX() first')
        return ports.RectWGPort(self.__CSX, port_nr, start, stop, p_dir, a, b, mode_name, excite,
                                local_origin=local_origin, excite_type=excite_type, priority=priority,
                                PortNamePrefix=PortNamePrefix, delay=delay)

    def AddCircWaveGuidePort(self, port_nr: int, start: Vec3, stop: Vec3, exc_dir: Direction,
                             radius: float, mode_name: str, pol_ang: float=0, excite: float=0, *,
                             local_origin: Vec3 | str | None='center', excite_type: int=0,
                             priority: int=0, PortNamePrefix: str='', delay: float=0) -> CircWGPort:
        """
        Add a port for a TE mode of a circular waveguide.

        The source is in the plane at `start`, the probes are in the plane at `stop`,
        which the results refer to. The wall of the guide is not created. Set the
        drawing unit (``SetDeltaUnit``) before: the mode profile is built with it.

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        start, stop : sequence of 3 floats
            Corners of the port box, in drawing units.
        exc_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of propagation, from `start` to `stop`; 'z' on a cylindrical
            mesh.
        radius : float
            Radius of the guide in m (not drawing units).
        mode_name : str
            Mode: 'TE01', 'TE11', 'TE21', 'TE02', 'TE12', 'TE22', 'TE03', 'TE13' or
            'TE23'.
        pol_ang : float, optional
            Polarization angle in radians, default 0.
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        local_origin : sequence of 3 floats, 'corner' or 'center', optional
            Origin of the mode formulas, default the center of the port box;
            'center' and 'corner' are ignored on a cylindrical mesh.
        excite_type : int, optional
            Type of the source: 0 (default) soft E-field, 1 hard E-field, 2 soft
            H-field, 3 hard H-field.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.

        Returns
        -------
        openEMS.ports.CircWGPort
            The port.
        """
        if self.__CSX is None:
            raise RuntimeError('AddCircWaveGuidePort: no structure, call SetCSX() first')
        return ports.CircWGPort(self.__CSX, port_nr, start, stop, exc_dir, radius, mode_name, pol_ang, excite,
                                local_origin=local_origin, excite_type=excite_type, priority=priority,
                                PortNamePrefix=PortNamePrefix, delay=delay)

    def AddCoaxialPort(self, port_nr: int, pec_prop: CSProperties, mat_prop: CSProperties | None,
                       start: Vec3, stop: Vec3, prop_dir: Direction, r_i: float, r_o: float,
                       r_os: float, excite: float=0, *, FeedShift: float=0,
                       MeasPlaneShift: float | None=None, Feed_R: float=np.inf, priority: int=0,
                       PortNamePrefix: str='', delay: float=0) -> CoaxialPort:
        """
        Add a coaxial line as a port. The port creates the inner conductor, the outer
        shell and the filling, a source and the probes.

        The line impedance is measured, and the results refer to it unless
        ``CalcPort`` is given `ref_impedance`.

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        pec_prop : CSXCAD property
            Metal for the two conductors, e.g. from ``CSX.AddMetal``.
        mat_prop : CSXCAD property or None
            Material between the conductors, None for air.
        start, stop : sequence of 3 floats
            The two ends of the axis, in drawing units.
        prop_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of the line, from `start` to `stop`.
        r_i, r_o, r_os : float
            Radius of the inner conductor, inner and outer radius of the shell, in
            drawing units.
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        FeedShift : float, optional
            Distance of the source from `start` along the line, in drawing units,
            default 0.
        MeasPlaneShift : float, optional
            Distance of the measurement plane from `start` along the line, in drawing
            units, default half of the port. The port's results refer to this plane.
        Feed_R : float, optional
            Termination at `start`: ``inf`` (default) none, 0 a short. Other values are
            not supported.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.

        Returns
        -------
        openEMS.ports.CoaxialPort
            The port.
        """
        if self.__CSX is None:
            raise RuntimeError('AddCoaxialPort: no structure, call SetCSX() first')
        return ports.CoaxialPort(self.__CSX, port_nr, pec_prop, mat_prop, start, stop, prop_dir, r_i, r_o,
                                 r_os, excite, FeedShift=FeedShift, MeasPlaneShift=MeasPlaneShift,
                                 Feed_R=Feed_R, priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

    def AddMSLPort(self, port_nr: int, metal_prop: CSProperties, start: Vec3, stop: Vec3,
                   prop_dir: Direction, exc_dir: Direction, excite: float=0, *, FeedShift: float=0,
                   MeasPlaneShift: float | None=None, Feed_R: float=np.inf, priority: int=0,
                   PortNamePrefix: str='', delay: float=0) -> MSLPort:
        """
        Add a microstrip line as a port. The port creates the strip, a source, the
        probes and, if asked, a termination; the ground plane is yours.

        The line impedance and propagation constant are measured, and the results refer
        to that impedance unless ``CalcPort`` is given `ref_impedance`. The mesh has to
        be complete before, with at least 6 lines in the direction of the line.

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        metal_prop : CSXCAD property
            Metal of the strip, e.g. from ``CSX.AddMetal``.
        start, stop : sequence of 3 floats
            Corners of the port, in drawing units. The strip lies at the coordinate of
            `start` in direction `exc_dir`, the ground plane at that of `stop`.
        prop_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of the line, from `start` to `stop`.
        exc_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction from the strip to the ground plane, normal to the substrate.
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        FeedShift : float, optional
            Distance of the source from `start` along the line, in drawing units,
            default 0.
        MeasPlaneShift : float, optional
            Distance of the measurement plane from `start` along the line, in drawing
            units, default half of the port. The port's results refer to this plane.
        Feed_R : float, optional
            Resistance at `start`, in ohm: ``inf`` (default) none, 0 a short.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.

        Returns
        -------
        openEMS.ports.MSLPort
            The port.

        Examples
        --------
        A 3 mm wide strip on a 1.6 mm substrate, fed from -x:

        >>> import numpy as np
        >>> from CSXCAD import ContinuousStructure
        >>> from openEMS import openEMS
        >>> FDTD = openEMS()
        >>> CSX = ContinuousStructure()
        >>> FDTD.SetCSX(CSX)
        >>> mesh = CSX.GetGrid()
        >>> mesh.SetDeltaUnit(1e-3)                  # mm
        >>> mesh.SetLines('x', np.arange(-50, 51, 1))
        >>> mesh.SetLines('y', np.arange(-10, 10.5, 0.5))
        >>> mesh.SetLines('z', [0, 0.4, 0.8, 1.2, 1.6, 3, 5])
        >>> strip = CSX.AddMetal('strip')
        >>> port = FDTD.AddMSLPort(1, strip, [-50, -1.5, 1.6], [0, 1.5, 0], 'x', 'z',
        ...                        excite=-1, FeedShift=10, MeasPlaneShift=20, priority=10)
        >>> float(port.measplane_shift)              # snapped to a mesh line
        20.0
        """
        if self.__CSX is None:
            raise RuntimeError('AddMSLPort: no structure, call SetCSX() first')
        return ports.MSLPort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, excite,
                             FeedShift=FeedShift, MeasPlaneShift=MeasPlaneShift, Feed_R=Feed_R,
                             priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

    def AddStripLinePort(self, port_nr: int, metal_prop: CSProperties, start: Vec3, stop: Vec3,
                         prop_dir: Direction, exc_dir: Direction, height: float, excite: float=0, *,
                         FeedShift: float=0, MeasPlaneShift: float | None=None,
                         Feed_R: float=np.inf, priority: int=0, PortNamePrefix: str='',
                         delay: float=0) -> StripLinePort:
        """
        Add a stripline as a port. The port creates the strip, a source and the
        probes; the two ground planes are yours.

        The line impedance is measured, and the results refer to it unless
        ``CalcPort`` is given `ref_impedance`. The mesh has to be complete before.

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        metal_prop : CSXCAD property
            Metal of the strip.
        start, stop : sequence of 3 floats
            Corners of the strip, in drawing units: a flat box, equal in direction
            `exc_dir`.
        prop_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of the line, from `start` to `stop`.
        exc_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of the electric field, normal to the strip.
        height : float
            Distance from the strip to each of the two ground planes, in drawing
            units.
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        FeedShift : float, optional
            Distance of the source from `start` along the line, in drawing units,
            default 0.
        MeasPlaneShift : float, optional
            Distance of the measurement plane from `start` along the line, in drawing
            units, default half of the port. The port's results refer to this plane.
        Feed_R : float, optional
            Resistance at `start`, in ohm: ``inf`` (default) none, 0 a short.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.

        Returns
        -------
        openEMS.ports.StripLinePort
            The port.
        """
        if self.__CSX is None:
            raise RuntimeError('AddStripLinePort: no structure, call SetCSX() first')
        return ports.StripLinePort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, height,
                                   excite, FeedShift=FeedShift, MeasPlaneShift=MeasPlaneShift, Feed_R=Feed_R,
                                   priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

    def AddCPWPort(self, port_nr: int, metal_prop: CSProperties, start: Vec3, stop: Vec3,
                   prop_dir: Direction, exc_dir: Direction, gap_width: float, excite: float=0, *,
                   FeedShift: float=0, MeasPlaneShift: float | None=None, Feed_R: float=np.inf,
                   priority: int=0, PortNamePrefix: str='', delay: float=0) -> CPWPort:
        """
        Add a coplanar waveguide as a port. The port creates the center strip, a
        source across the two gaps and the probes; the ground metal beside the gaps is
        yours.

        The line impedance is measured, and the results refer to it unless
        ``CalcPort`` is given `ref_impedance`. The mesh has to be complete before.

        Parameters
        ----------
        port_nr : int
            Number of the port. It names the probe files, so it has to be unique among
            the ports with the same `PortNamePrefix`.
        metal_prop : CSXCAD property
            Metal of the center strip.
        start, stop : sequence of 3 floats
            Corners of the center strip, in drawing units: a flat box.
        prop_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction of the line, from `start` to `stop`.
        exc_dir : {0, 1, 2, 'x', 'y', 'z'}
            Direction across the gaps, in the plane of the strip.
        gap_width : float
            Width of each gap, in drawing units.
        excite : float, optional
            Scale of the source's electric field, not a voltage. 0 (default) makes a
            passive port, which only measures. S-parameters need one excited port
            per run.
        FeedShift : float, optional
            Distance of the source from `start` along the line, in drawing units,
            default 0.
        MeasPlaneShift : float, optional
            Distance of the measurement plane from `start` along the line, in drawing
            units, default half of the port. The port's results refer to this plane.
        Feed_R : float, optional
            Termination at `start`, in ohm: ``inf`` (default) none, 0 a short.
        priority : int, optional
            Priority of the primitives of the port, default 0. Where primitives
            overlap, the higher one wins.
        PortNamePrefix : str, optional
            Put in front of the names of the port's properties and probe files.
        delay : float, optional
            Delay of the source signal in s, default 0.

        Returns
        -------
        openEMS.ports.CPWPort
            The port.
        """
        if self.__CSX is None:
            raise RuntimeError('AddCPWPort: no structure, call SetCSX() first')
        return ports.CPWPort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, gap_width,
                             excite, FeedShift=FeedShift, MeasPlaneShift=MeasPlaneShift, Feed_R=Feed_R,
                             priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

    def CreateNF2FFBox(self, name: str='nf2ff', start: Vec3 | None=None, stop: Vec3 | None=None, *,
                       directions: FaceSwitches | None=None, mirror: FaceMirror | None=None,
                       frequency: Frequencies | None=None, sub_sampling: Sequence[int] | None=None,
                       opt_resolution: Vec3 | None=None, over_sampling: int | None=None) -> nf2ff:
        """
        Add a box that records the fields from which the far field is calculated after
        the run.

        By default the box lies just inside the absorbing boundaries, and the faces at
        PEC and PMC boundaries are left out and mirrored. So the mesh and the boundary
        conditions have to be complete before.

        Parameters
        ----------
        name : str, optional
            Name of the recording and of its files, default 'nf2ff'.
        start, stop : sequence of 3 floats, optional
            Corners of the box in drawing units, around the whole structure.
        directions : sequence of 6 bool, optional
            Record the faces xmin, xmax, ymin, ymax, zmin, zmax, e.g. without the one a
            feed line passes through.
        mirror : sequence of 6 int, optional
            Mirroring at these faces: 0 none, 1 PEC, 2 PMC.
        frequency : float or sequence of float, optional
            Record at these frequencies in Hz only. By default the time signals are
            recorded, from which any frequency can be calculated, in larger files.
        sub_sampling : sequence of 3 int, optional
            Record every n-th mesh line per direction, and always the last one.
        opt_resolution : sequence of 3 floats, optional
            Resolution of the recording per direction, in drawing units.
        over_sampling : int, optional
            Multiple of the Nyquist rate for this recording. In time domain it
            replaces the `OverSampling` of the solver (default 4), also with less;
            with `frequency` it can only raise the rate.

        Returns
        -------
        openEMS.nf2ff.nf2ff
            The recording; its :meth:`~openEMS.nf2ff.nf2ff.CalcNF2FF` calculates the
            far field.

        Examples
        --------
        >>> import os
        >>> import numpy as np
        >>> from CSXCAD import ContinuousStructure
        >>> from openEMS import openEMS
        >>> FDTD = openEMS(NrTS=100)
        >>> FDTD.SetGaussExcite(2e9, 1e9)
        >>> FDTD.SetBoundaryCond(['MUR']*6)
        >>> CSX = ContinuousStructure()
        >>> FDTD.SetCSX(CSX)
        >>> mesh = CSX.GetGrid()
        >>> mesh.SetDeltaUnit(1e-3)
        >>> for direction in 'xyz':
        ...     mesh.SetLines(direction, np.arange(-20, 21, 2))
        >>> port = FDTD.AddLumpedPort(1, 50, [0, 0, -2], [0, 0, 2], 'z', excite=1)
        >>> nf2ff = FDTD.CreateNF2FFBox()
        >>> sim_path = os.path.abspath('far_field')
        >>> FDTD.Run(sim_path)
        >>> theta = np.arange(0, 181, 45)                    # degrees
        >>> result = nf2ff.CalcNF2FF(sim_path, 2e9, theta, phi=[0, 90])
        >>> result.E_norm[0].shape                           # theta, phi
        (5, 2)
        """
        if self.__CSX is None:
            raise RuntimeError('CreateNF2FFBox: no structure, call SetCSX() first')
        auto_directions = [True]*6
        auto_mirror     = [0]*6
        BC_size = [0]*6
        BC_type = [0]*6
        for n in range(6):
            BC_type[n] = self.thisptr.Get_BC_Type(n)
            if BC_type[n]==0:
                auto_directions[n]= False
                auto_mirror[n] = 1  # PEC mirror
            elif BC_type[n]==1:
                auto_directions[n]= False
                auto_mirror[n] = 2  # PMC mirror
            elif BC_type[n] in (2, 4):
                BC_size[n] = 2
            elif BC_type[n]==3:
                BC_size[n] = self.thisptr.Get_PML_Size(n)+1

        if start is None or stop is None:
            grid = self.__CSX.GetGrid()
            if not grid.IsValid():
                raise RuntimeError('CreateNF2FFBox: the mesh is incomplete, set it before, or give start and stop')
            start = np.zeros(3)
            stop  = np.zeros(3)
            for n in range(3):
                l = grid.GetLines(n)
                BC_type = self.thisptr.Get_BC_Type(2*n)
                if not len(l)>(BC_size[2*n]+BC_size[2*n+1]):
                    raise RuntimeError('CreateNF2FFBox: not enough mesh lines in {} for the boundaries, got {}'.format('xyz'[n], len(l)))
                start[n] = l[BC_size[2*n]]
                stop[n]  = l[-1*BC_size[2*n+1]-1]
        # an explicitly given directions/mirror wins over the derived one
        if directions is None:
            directions = auto_directions
        if mirror is None:
            mirror = auto_mirror
        return nf2ff.nf2ff(self.__CSX, name, start, stop, directions=directions, mirror=mirror,
                           frequency=frequency, sub_sampling=sub_sampling,
                           opt_resolution=opt_resolution, over_sampling=over_sampling)

    def SetCSX(self, ContinuousStructure CSX) -> None:
        """
        Set the structure to simulate, with its materials, primitives and mesh.

        The solver owns the structure from here on: the C++ structure is destroyed with
        the solver, as is a structure set before. The Python object stays usable and is
        invalidated once the structure is destroyed.

        Parameters
        ----------
        CSX : CSXCAD.ContinuousStructure
            The structure. It can be filled before or after this call, but before
            ports are added it has to be set.
        """
        self.__CSX = CSX
        # SetCSX claims ownership C++ side, which stops CSX from destroying it too
        self.thisptr.SetCSX(CSX.thisptr)

    def GetCSX(self) -> ContinuousStructure | None:
        """
        The structure to simulate.

        Returns
        -------
        CSXCAD.ContinuousStructure or None
            None if none was set.
        """
        cdef _ContinuousStructure* ptr = self.thisptr.GetCSX()

        if ptr == NULL:
            self.__CSX = None
            return None

        # fromPtr gives a wrapper that does not own the structure and that is
        # invalidated when we destroy it, and reuses the wrapper we were given
        # in SetCSX if that is the same structure
        if self.__CSX is None or self.__CSX.thisptr != ptr:
            self.__CSX = ContinuousStructure.fromPtr(ptr)
        return self.__CSX

    def AddEdges2Grid(self, dirs: str,
                      primitives: CSPrimitives | Sequence[CSPrimitives] | None=None,
                      properties: CSProperties | Sequence[CSProperties] | None=None, *,
                      metal_edge_res: float | None=None, up_dir: bool=True, down_dir: bool=True,
                      mesh: Sequence[Lines | None] | None=None) -> None:
        """
        Add mesh lines at the edges of boxes and polygons, and at points.

        Parameters
        ----------
        dirs : str
            Directions to add lines in: 'x', 'y', 'z', a combination like 'xy', or
            'all'.
        primitives : CSXCAD primitive or list of them, optional
            Primitives to take the edges of.
        properties : CSXCAD property or list of them, optional
            Take the edges of all their primitives.
        metal_edge_res : float, optional
            Resolution at the edge of flat metal, in drawing units: two lines per edge,
            a third of it inside and two thirds outside, instead of one line on the
            edge. For boxes wider than it.
        up_dir, down_dir : bool, optional
            Lines at the upper and at the lower edges, both by default.
        mesh : list of 3, optional
            Further lines per direction, or None, added together with those of the
            primitives (not without them).

        Notes
        -----
        A polygon or linear polygon gets lines at its edges parallel to an axis and
        around its bounding box, slanted and curved edges get none. `metal_edge_res`
        is for boxes only, for a polygon it gives a warning.

        Other primitives, ones with a transformation, and polygons on a cylindrical
        mesh are skipped with a warning.

        Examples
        --------
        >>> import numpy as np
        >>> from CSXCAD import ContinuousStructure
        >>> from openEMS import openEMS
        >>> FDTD = openEMS()
        >>> CSX = ContinuousStructure()
        >>> FDTD.SetCSX(CSX)
        >>> patch = CSX.AddMetal('patch')
        >>> box = patch.AddBox([-16, -20, 1.6], [16, 20, 1.6])
        >>> FDTD.AddEdges2Grid('xy', properties=patch, metal_edge_res=1)
        >>> np.round(CSX.GetGrid().GetLines('x'), 2).tolist()
        [-16.67, -15.67, 15.67, 16.67]
        """
        csx = self.GetCSX()
        if csx is None:
            raise RuntimeError('AddEdges2Grid: no structure, call SetCSX() first')
        automesh._MultiDirs(dirs)   # also without a primitive to take the edges of
        prim_list = []
        if primitives is not None and not isinstance(primitives, (list, tuple)):
            prim_list.append(primitives)
        elif primitives is not None:
            prim_list += primitives

        if properties is not None and not isinstance(properties, (list, tuple)):
            prim_list += properties.GetAllPrimitives()
        elif properties is not None:
            for prop in properties:
                prim_list += prop.GetAllPrimitives()

        grid = csx.GetGrid()
        for prim in prim_list:
            hint = automesh.mesh_hint_from_primitive(prim, dirs, metal_edge_res=metal_edge_res,
                                                     up_dir=up_dir, down_dir=down_dir, mesh=mesh)
            if hint is None:
                continue
            for n in range(3):
                if hint[n] is None:
                    continue
                grid.AddLine(n, hint[n])

    def _SetLibraryArguments(self, arguments):
        allOptions = []
        integerOptions = ["verbose", "numthreads", "gpu-device"]

        for key, val in arguments.items():
            key = key.replace("_", "-")
            key = key.replace("setup-only", "no-simulation")

            # Using 1/0 instead of True/False is tolerated, but only
            # if the option is not an integer (which is ambiguous)
            if key.lower() not in integerOptions:
                if val == 1:
                    val = True
                elif val == 0:
                    val = False

            if val is True:
                # "True" boolean options are implicit
                opt = "%s" % key
            elif val is False:
                # "False" boolean options are left out. Not as an empty
                # argument: that ends the options, the ones after it would
                # be ignored
                continue
            elif (val is not True) and (val is not False):
                # integer and string options are explicit
                opt = "%s=%s" % (key, val)

            allOptions.append(opt.encode("UTF-8"))

        cdef vector[string] allOptionsBuffer = allOptions
        self.thisptr.SetLibraryArguments(allOptionsBuffer)

    def _cleanup_sim_path(self, sim_path, verbose=False):
        # Whitelist of plain glob patterns — always deleted when matched.
        # Extend this list as new output file types are added to openEMS.
        _ALWAYS_DELETE = [
            'et', 'ht',                      # excitation time-series (ASCII)
            'port_ut*', 'port_it*',          # port voltage/current (ASCII)
            'nf2ff*.h5',                     # NF2FF HDF5 results
            '*.vtp', '*.vtk', '*.vtr', '*.pvd',  # VTK visualisation files
            'openEMS_run_stats.txt',
            'openEMS_stats.txt',
            'debugCSX.xml',
        ]
        for pattern in _ALWAYS_DELETE:
            for f in glob.glob(os.path.join(sim_path, pattern)):
                if os.path.isfile(f):
                    if verbose:
                        print('cleanup: removing {}'.format(f))
                    os.remove(f)
        # *.h5 files are deleted when they carry the openEMS field-dump
        # fingerprint attribute or contain the /nf2ff group (covers nf2ff
        # output files regardless of their filename).
        for f in glob.glob(os.path.join(sim_path, '*.h5')):
            if not os.path.isfile(f):
                continue
            try:
                with h5py.File(f, 'r') as h:
                    if 'openEMS_HDF5_version' in h.attrs or '/nf2ff' in h:
                        if verbose:
                            print('cleanup: removing {}'.format(f))
                        os.remove(f)
            except Exception:
                pass

    def Run(self, sim_path: PathLike, cleanup: bool | int=False, setup_only: bool | int=False, *,
            verbose: int | None=None, numThreads: int | None=None, engine: str | None=None,
            gpu_device: int | None=None, disable_dumps: bool | int | None=None,
            no_memory_check: bool | int | None=None, debug_material: bool | int | None=None,
            debug_PEC: bool | int | None=None, debug_operator: bool | int | None=None,
            debug_boxes: bool | int | None=None, debug_CSX: bool | int | None=None,
            dump_statistics: bool | int | None=None,
            showProbeDiscretization: bool | int | None=None,
            nativeFieldDumps: bool | int | None=None, **options: Any) -> int | None:
        """
        Set up and run the simulation.

        The working directory changes to `sim_path` and stays there, so give absolute
        paths afterwards.

        Parameters
        ----------
        sim_path : str
            Directory for the simulation and its results, created if needed.
        cleanup : bool, optional
            Delete the result files of earlier runs in `sim_path` first (only the ones
            openEMS writes), default False.
        setup_only : bool, optional
            Only set up the simulation, do not run it, default False.
        verbose : int, optional
            Verbosity 0 to 3.
        numThreads : int, optional
            Number of threads, default 0 for as many as useful.
        engine : str, optional
            FDTD engine: 'fastest' (default), 'basic', 'sse', 'sse-compressed',
            'multithreaded', 'cpu', 'gpu' or 'gpu-reference'. Without it the
            environment variable ``OPENEMS_ENGINE`` is used, if set.
        gpu_device : int, optional
            Device of the GPU engine, the number in the list printed with `verbose`.
        disable_dumps : bool, optional
            No field dumps, for a faster run.
        no_memory_check : bool, optional
            Set up even if the free memory looks too small.
        debug_material, debug_PEC, debug_operator, debug_boxes : bool, optional
            Write the material, the metal, the operator or the probe boxes to VTK
            files.
        debug_CSX : bool, optional
            Write the structure to ``debugCSX.xml``.
        dump_statistics : bool, optional
            Write run statistics to ``openEMS_run_stats.txt`` and
            ``openEMS_stats.txt``.
        showProbeDiscretization : bool, optional
            Print where the probes are on the mesh.
        nativeFieldDumps : bool, optional
            Dump the fields in the components of the engine.
        **options
            Other options of ``openEMS --help``, without the leading dashes and
            with ``_`` for ``-``, e.g. ``exact_endcriteria=True``. An unknown one
            raises.

        Returns
        -------
        int or None
            0 after a setup only, None after a run.

        Raises
        ------
        RuntimeError
            If the setup fails, with the reason, e.g. without an excitation.

        Examples
        --------
        >>> import os
        >>> import numpy as np
        >>> from CSXCAD import ContinuousStructure
        >>> from openEMS import openEMS
        >>> FDTD = openEMS()
        >>> FDTD.SetGaussExcite(2e9, 1e9)
        >>> CSX = ContinuousStructure()
        >>> FDTD.SetCSX(CSX)
        >>> for direction in 'xyz':
        ...     CSX.GetGrid().SetLines(direction, np.arange(0, 0.05, 0.005))
        >>> FDTD.Run(os.path.abspath('check'), setup_only=True)    # check the model
        0
        """
        # a relative sim_path would be resolved against itself after the chdir below
        sim_path = os.path.abspath(sim_path)
        if cleanup and os.path.exists(sim_path):
            self._cleanup_sim_path(sim_path, verbose=verbose)
        os.makedirs(sim_path, exist_ok=True)
        os.chdir(sim_path)

        named = dict(verbose=verbose, numThreads=numThreads, engine=engine,
                     gpu_device=gpu_device, disable_dumps=disable_dumps,
                     no_memory_check=no_memory_check, debug_material=debug_material,
                     debug_PEC=debug_PEC, debug_operator=debug_operator,
                     debug_boxes=debug_boxes, debug_CSX=debug_CSX,
                     dump_statistics=dump_statistics,
                     showProbeDiscretization=showProbeDiscretization,
                     nativeFieldDumps=nativeFieldDumps)
        options.update((key, val) for key, val in named.items() if val is not None)
        if 'engine' not in options and os.environ.get('OPENEMS_ENGINE'):
            options['engine'] = os.environ['OPENEMS_ENGINE']
        self._SetLibraryArguments(options)

        if Path(os.getcwd()).resolve() != Path(sim_path).resolve():
            raise RuntimeError('Current working directory is different from `sim_path`. If you encounter this error, please report it to the developers, because it should never happen in normal conditions, it is not your fault. ')

        _openEMS.WelcomeScreen()
        cdef int EC
        with nogil:
            EC = self.thisptr.SetupFDTD()   # raises if the setup fails
        if setup_only or EC!=0:             # 1: the option no_simulation
            return 0
        with nogil:
            self.thisptr.RunFDTD()

    def SetAbort(self, val: bool | int) -> None:
        """
        Ask a running simulation to stop at its next check, e.g. from another thread.

        Parameters
        ----------
        val : bool
            True to stop. It stays set: later runs stop at once until
            ``SetAbort(False)``.
        """
        self.thisptr.SetAbort(val)

    def RequestFDDump(self) -> None:
        """
        Write the frequency domain field dumps with the results so far, at the next
        timestep a running simulation reaches, e.g. from another thread while
        :meth:`Run` runs. They are written again, to the same files, at the end.

        Creating the file ``DUMP_FD`` in `sim_path` does the same, and openEMS removes
        it once the dumps are written. Read them, e.g. for an NF2FF, in another
        process: HDF5 is not thread-safe, and openEMS may still write its time domain
        dumps.

        See Also
        --------
        FDDumpPending
        """
        self.thisptr.RequestFDDump()

    def FDDumpPending(self) -> bool:
        """
        Whether a dump asked for by :meth:`RequestFDDump` is not written yet.

        Returns
        -------
        bool
        """
        return self.thisptr.FDDumpPending()

    def Write2XML(self, file: str) -> bool:
        """
        Write the setup and the structure to an XML file, which the ``openEMS``
        program can run.

        Parameters
        ----------
        file : str
            Name of the XML file.

        Returns
        -------
        bool
            True on success.
        """
        return self.thisptr.Write2XML(file.encode('UTF-8'))

    def ReadFromXML(self, file: str) -> bool:
        """
        Read the setup and the structure from an XML file. Everything set before is
        reset first.

        Parameters
        ----------
        file : str
            Name of the XML file.

        Returns
        -------
        bool
            True on success.
        """
        # resets first, which destroys the structure and invalidates its wrapper
        self.__CSX = None
        return self.thisptr.ReadFromXML(file.encode('UTF-8'))
