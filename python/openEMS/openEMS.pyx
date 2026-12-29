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

from CSXCAD.Utilities import GetMultiDirs

# the arguments of openEMS()
_SETTINGS = ('NrTS', 'EndCriteria', 'MaxTime', 'OverSampling', 'CoordSystem', 'MultiGrid',
             'TimeStep', 'TimeStepFactor', 'TimeStepMethod', 'CellConstantMaterial',
             'SeamlessMetal')

cdef class openEMS:
    """ openEMS

    This class is the main control class for the FDTD options and setup and
    to run the final simulation.

    Examples
    --------

    >>> CSX = CSXCAD.ContinuousStructure()
    >>>
    >>> grid = CSX.GetGrid()
    >>> grid.SetLines('x', np.arange(-50,50,1))
    >>> grid.SetLines('y', np.arange(-50,50,1))
    >>> grid.SetLines('z', np.arange(-2,2.1,1))
    >>> grid.SetDeltaUnit(1e-3)
    >>>
    >>> FDTD = openEMS(NrTS=1e4, EndCriteria=1e-4)
    >>>
    >>> FDTD.SetCSX(CSX)
    >>> FDTD.SetBoundaryCond(['PML_8', 'PML_8', 'PML_8', 'PML_8', 'PEC', 'PEC'])
    >>> FDTD.SetGaussExcite(0, 10e9)
    >>>
    >>> FDTD.AddLumpedPort(port_nr=1, R=50, start=[10, 0, -2], stop=[10, 0, 2], p_dir='z', excite=1)
    >>>
    >>> FDTD.Run(sim_path='/tmp/test')

    :param NrTS:           max. number of timesteps to simulate (e.g. default=1e9)
    :param EndCriteria:    end criteria, e.g. 1e-5, simulations stops if energy has decayed by this value (<1e-4 is recommended, default=1e-6), 0: none, run all timesteps
    :param MaxTime:        max. real time in seconds to simulate
    :param OverSampling:   nyquist oversampling of the time domain dumps and probes (default 4).
                            Frequency-domain dumps/probes at a frequency f are sampled at the rate
                            f + 2*f_max or more, f_max being the highest excited frequency. A box can
                            ask for more with its own ``over_sampling`` (CSXCAD AddDump/AddProbe).
    :param CoordSystem:    choose coordinate system (0 Cartesian, 1 Cylindrical)
    :param MultiGrid:      define a cylindrical sub-grid radius
    :param TimeStep:       force to use a given timestep (dangerous!)
    :param TimeStepFactor: reduce the timestep by a given factor (>0 to <=1)
    :param TimeStepMethod: 1 or 3 chose timestep method (1=CFL, 3=Rennigs (default))
    :param CellConstantMaterial: set to 1 to assume a material is constant inside a cell (material probing in cell center). Required for SAR, see :meth:`SetCellConstantMaterial`.
    :param SeamlessMetal:  set to True to mesh metal without gaps, see :meth:`SetSeamlessMetal`.
    """
    @staticmethod
    def WelcomeScreen() -> None:
        """
        Show the openEMS welcome screen.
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

    def __dealloc__(self):
        # deletes the C++ structure too, which invalidates its wrapper for us
        del self.thisptr

    def Reset(self) -> None:
        # Reset destroys the structure, which invalidates its wrapper
        self.__CSX = None
        self.thisptr.Reset()

    def SetNumberOfTimeSteps(self, val: float) -> None:
        """
        Set the number of timesteps. E.g. 5e4 (default is 1e9)
        """
        self.thisptr.SetNumberOfTimeSteps(val)

    def SetEndCriteria(self, val: float) -> None:
        """
        Set the end criteria value. E.g. 1e-6 for -60dB, 0 for none (run all timesteps)
        """
        self.thisptr.SetEndCriteria(val)

    def SetOverSampling(self, val: int) -> None:
        """
        Set the sampling of the time domain dumps and probes as a multiple of
        the Nyquist rate (default 4). Frequency-domain dumps/probes at a
        frequency f are sampled at the rate f + 2*f_max or more, f_max being the
        highest excited frequency. A box can ask for more with its own
        ``over_sampling`` via CSXCAD's AddDump/AddProbe.
        """
        self.thisptr.SetOverSampling(val)

    def SetCellConstantMaterial(self, val: bool | int) -> None:
        """
        Set cell material averaging to assume constant material inside each primary cell. (Advanced option)

        By default the material of a Yee cell is probed at four quarter-cell
        positions per field component, so a cell crossing a material boundary
        gets a blended effective permittivity and conductivity. Enabling this
        option probes at the cell center instead, making every cell materially
        homogeneous.

        This must be enabled for SAR simulations. The SAR calculation uses a
        single cell-center conductivity and density per cell, which only
        matches what the FDTD run actually stepped with when the cells are
        homogeneous. IEC/IEEE 62704-1 additionally requires a voxel model with
        one material per voxel.

        :param val: bool -- Enable or Disable (default disabled)
        """
        self.thisptr.SetCellConstantMaterial(val)

    def SetSeamlessMetal(self, val: bool | int) -> None:
        """
        Mesh metal without gaps: each surface goes to the nearest mesh
        planes, and what is connected stays connected. A sheet stays open at
        its rim, a solid is closed. By default an edge of the mesh is metal if
        its midpoint is inside, which leaves stray edges on curved, rotated or
        imported bodies and can lose metal thinner than a cell.

        This is the default for every metal that does not say so itself;
        ``CSX.AddMetal(name, seamless=...)`` decides for one of them. Conducting
        sheets are not affected.

        It is meant for thin, tilted or imported metal. A well resolved round
        line, e.g. a coax, has no gaps to close; ``seamless=False`` gives the
        better impedance there.

        The surface may move by up to half a cell, over the edges of a source
        next to it. The metal takes these edges from a soft E-field source,
        unless the source has the higher priority.

        :param val: bool -- Enable or Disable (default disabled)
        """
        self.thisptr.SetSeamlessMetal(val)

    def SetCoordSystem(self, val: CoordSystemType) -> None:
        """
        Set the coordinate system. 0 --> Cartesian (default), 1 --> cylindrical
        """
        if not (val==0 or val==1):
            raise Exception('SetCoordSystem: Invalid coordinate system')
        if val==0:
            self.thisptr.SetCylinderCoords(False)
        elif val==1:
            self.thisptr.SetCylinderCoords(True)

    def SetMultiGrid(self, radii: Lines) -> None:
        """
        Define radii at which a cylindrical multi grid should be defined.

        :param radii: array like, multigrid radii

        See Also
        --------
        openEMS.SetCylinderCoords
        """
        if not len(radii)>0:
            raise Exception('SetMultiGrid: invalid multi grid definition')

        grid_str = ','.join(['{}'.format(x) for x in radii])
        self.thisptr.SetupCylinderMultiGrid(grid_str.encode('UTF-8'))

    def SetCylinderCoords(self) -> None:
        """
        Enable use of cylindircal coordinates.

        See Also
        --------
        openEMS.SetMultiGrid
        """
        self.thisptr.SetCylinderCoords(True)

    def SetTimeStepMethod(self, val: int) -> None:
        """
        Set the time step calculation method. (Advanced option)

        Options:

        * 1: CFL criteria
        * 3: Advanced Rennings criteria (default)

        :param val: int -- 1 or 3 (See above)
        """
        self.thisptr.SetTimeStepMethod(val)

    def SetTimeStep(self, val: float) -> None:
        """
        Set/force the timestep. (Advanced option)

        It is highly recommended to not use this method! You may use the
        SetTimeStepFactor instead to reduce the time step if necessary!
        """
        self.thisptr.SetTimeStep(val)

    def SetTimeStepFactor(self, val: float) -> None:
        """
        Set a time step factor (>0..1) to increase FDTD stability.

        :param val: float -- >0..1
        """
        self.thisptr.SetTimeStepFactor(val)

    def SetMaxTime(self, val: float) -> None:
        """
        Set the maximum simulated time, i.e. the physical time the fields are
        propagated for. This is not a wall-clock limit: openEMS divides it by
        the timestep and uses the result as a cap on the number of timesteps.

        Typical values for RF simulations are in the nanosecond range. The
        simulated duration also sets the frequency resolution of the result,
        `df = 1/val`, which is the usual way to choose it.

        :param val: float -- max. simulated time in seconds
        """
        self.thisptr.SetMaxTime(val)

    def SetGaussExcite(self, f0: float, fc: float, dc_free: bool | int=False) -> None:
        """
        Set a Gaussian pulse as excitation signal.

        :param f0: float -- Center frequency in Hz.
        :param fc: float -- -20dB bandwidth in Hz.
        :param dc_free: bool -- Use a sine instead of a cosine carrier, so the
            pulse has no DC part and leaves no static charge behind. The
            spectrum falls to zero at DC below about f0-fc. With f0=0 the pulse
            is the derivative of the Gaussian, with its peak at about 0.47*fc.
        """
        self.thisptr.SetGaussExcite(f0, fc, dc_free)

    def SetSinusExcite(self, f0: float) -> None:
        """
        Set a sinusoidal signal as excitation signal.

        :param f0: float -- frequency in Hz.
        """
        self.thisptr.SetSinusExcite(f0)

    def SetDiracExcite(self, f_max: float) -> None:
        """
        Set a dirac pulse as excitation signal.

        :param f_max: float -- maximum simulated frequency in Hz.
        """
        self.thisptr.SetDiracExcite(f_max)

    def SetStepExcite(self, f_max: float) -> None:
        """
        Set a step function as excitation signal.

        :param f_max: float -- maximum simulated frequency in Hz.
        """
        self.thisptr.SetStepExcite(f_max)

    def SetCustomExcite(self, _str: str, f0: float, fmax: float) -> None:
        """
        Set a custom function as excitation signal. The custom function is supplied as a string which gets
        parsed using `Function Parser for C++ <http://warp.povusers.org/FunctionParser/fparser.html>`_.

        :param _str: str -- Custom function as string literal
        :param f0: -- Base frequency.
        :param fmax: -- Maximum frequency.
        """
        self.thisptr.SetCustomExcite(_str.encode('UTF-8'), f0, fmax)

    def SetBoundaryCond(self, BC: BoundaryConds) -> None:
        """
        Set the boundary conditions for all six FDTD directions.

        Options:

        * 0 or 'PEC' : perfect electric conductor (default)
        * 1 or 'PMC' : perfect magnetic conductor, useful for symmetries
        * 2 or 'MUR' : simple MUR absorbing boundary conditions
        * 3 or 'PML_8' : PML absorbing boundary conditions, 8 cells deep; 'PML_<cells>' for another depth

        :param BC: (6,) array or list -- xmin, xmax, ymin, ymax, zmin, zmax, see options above
        """
        if not len(BC)==6:
            raise ValueError('SetBoundaryCond: needs 6 entries (xmin, xmax, ymin, ymax, zmin, zmax), got {}'.format(len(BC)))
        for n, bc in enumerate(BC):
            if isinstance(bc, (int, np.integer)) and 0<=bc<=3:
                self.thisptr.Set_BC_Type(n, bc)
            elif bc in ('PEC', 'PMC', 'MUR'):
                self.thisptr.Set_BC_Type(n, ('PEC', 'PMC', 'MUR').index(bc))
            elif isinstance(bc, str) and bc.startswith('PML_') and bc[4:].isdigit():
                self.thisptr.Set_BC_PML(n, int(bc[4:]))
            else:
                raise ValueError("SetBoundaryCond: {} is {!r}, needs 'PEC', 'PMC', 'MUR', 'PML_8' (or another number of "
                                 "cells) or 0..3".format(('xmin', 'xmax', 'ymin', 'ymax', 'zmin', 'zmax')[n], bc))

    def AddLumpedPort(self, port_nr: int, R: float, start: Vec3, stop: Vec3, p_dir: Direction,
                      excite: float=0, *, priority: int=0, PortNamePrefix: str='', delay: float=0,
                      edges2grid: str | None=None) -> LumpedPort:
        """
        Add a lumped port with the given values and location.

        See Also
        --------
        openEMS.ports.LumpedPort
        """
        if self.__CSX is None:
            raise Exception('AddLumpedPort: CSX is not set!')
        port = ports.LumpedPort(self.__CSX, port_nr, R, start, stop, p_dir, excite, priority=priority,
                                PortNamePrefix=PortNamePrefix, delay=delay)
        if edges2grid is not None:
            grid = self.__CSX.GetGrid()
            for n in GetMultiDirs(edges2grid):
                grid.AddLine(n, start[n])
                if start[n] != stop[n]:
                    grid.AddLine(n, stop[n])
        return port

    def AddCurvePort(self, port_nr: int, R: float, start: Vec3, stop: Vec3, excite: float=0, *,
                     priority: int=0, PortNamePrefix: str='', delay: float=0) -> CurvePort:
        """
        Add a curve (wire) port.

        See Also
        --------
        openEMS.ports.CurvePort
        """
        if self.__CSX is None:
            raise Exception('AddCurvePort: CSX is not set!')
        return ports.CurvePort(self.__CSX, port_nr, R, start, stop, excite, priority=priority,
                               PortNamePrefix=PortNamePrefix, delay=delay)

    def AddWaveGuidePort(self, port_nr: int, start: Vec3, stop: Vec3, p_dir: Direction,
                         E_func: ModeFunction | None=None, H_func: ModeFunction | None=None,
                         kc: float=0.0, excite: float=0, excite_type: int=0,
                         E_file: str | None=None, H_file: str | None=None, *,
                         local_origin: Vec3 | str | None=None, priority: int=0,
                         PortNamePrefix: str='', delay: float=0) -> WaveguidePort:
        """
        Add a arbitrary waveguide port.

        See Also
        --------
        openEMS.ports.WaveguidePort
        """
        if self.__CSX is None:
            raise Exception('AddWaveGuidePort: CSX is not set!')
        return ports.WaveguidePort(self.__CSX, port_nr, start, stop, p_dir, E_func, H_func, kc, excite,
                                   excite_type, E_file, H_file, local_origin=local_origin, priority=priority,
                                   PortNamePrefix=PortNamePrefix, delay=delay)

    def AddRectWaveGuidePort(self, port_nr: int, start: Vec3, stop: Vec3, p_dir: Direction,
                             a: float, b: float, mode_name: str, excite: float=0, *,
                             local_origin: Vec3 | str | None='corner', excite_type: int=0,
                             priority: int=0, PortNamePrefix: str='', delay: float=0) -> RectWGPort:
        """
        Add a rectilinear waveguide port.

        See Also
        --------
        openEMS.ports.RectWGPort
        """
        if self.__CSX is None:
            raise Exception('AddRectWaveGuidePort: CSX is not set!')
        return ports.RectWGPort(self.__CSX, port_nr, start, stop, p_dir, a, b, mode_name, excite,
                                local_origin=local_origin, excite_type=excite_type, priority=priority,
                                PortNamePrefix=PortNamePrefix, delay=delay)

    def AddCircWaveGuidePort(self, port_nr: int, start: Vec3, stop: Vec3, exc_dir: Direction,
                             radius: float, mode_name: str, pol_ang: float=0, excite: float=0, *,
                             local_origin: Vec3 | str | None='center', excite_type: int=0,
                             priority: int=0, PortNamePrefix: str='', delay: float=0) -> CircWGPort:
        """
        Add a circular waveguide port.

        See Also
        --------
        openEMS.ports.CircWGPort
        """
        if self.__CSX is None:
            raise Exception('AddCircWaveGuidePort: CSX is not set!')
        return ports.CircWGPort(self.__CSX, port_nr, start, stop, exc_dir, radius, mode_name, pol_ang, excite,
                                local_origin=local_origin, excite_type=excite_type, priority=priority,
                                PortNamePrefix=PortNamePrefix, delay=delay)

    def AddCoaxialPort(self, port_nr: int, pec_prop: CSProperties, mat_prop: CSProperties | None,
                       start: Vec3, stop: Vec3, prop_dir: Direction, r_i: float, r_o: float,
                       r_os: float, excite: float=0, *, FeedShift: float=0,
                       MeasPlaneShift: float | None=None, Feed_R: float=np.inf, priority: int=0,
                       PortNamePrefix: str='', delay: float=0) -> CoaxialPort:
        """
        Add a coaxial port.

        See Also
        --------
        openEMS.ports.CoaxialPort
        """
        if self.__CSX is None:
            raise Exception('AddCoaxialPort: CSX is not set!')
        return ports.CoaxialPort(self.__CSX, port_nr, pec_prop, mat_prop, start, stop, prop_dir, r_i, r_o,
                                 r_os, excite, FeedShift=FeedShift, MeasPlaneShift=MeasPlaneShift,
                                 Feed_R=Feed_R, priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

    def AddMSLPort(self, port_nr: int, metal_prop: CSProperties, start: Vec3, stop: Vec3,
                   prop_dir: Direction, exc_dir: Direction, excite: float=0, *, FeedShift: float=0,
                   MeasPlaneShift: float | None=None, Feed_R: float=np.inf, priority: int=0,
                   PortNamePrefix: str='', delay: float=0) -> MSLPort:
        """
        Add a microstrip transmission line port.

        See Also
        --------
        openEMS.ports.MSLPort
        """
        if self.__CSX is None:
            raise Exception('AddMSLPort: CSX is not set!')
        return ports.MSLPort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, excite,
                             FeedShift=FeedShift, MeasPlaneShift=MeasPlaneShift, Feed_R=Feed_R,
                             priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

    def AddStripLinePort(self, port_nr: int, metal_prop: CSProperties, start: Vec3, stop: Vec3,
                         prop_dir: Direction, exc_dir: Direction, height: float, excite: float=0, *,
                         FeedShift: float=0, MeasPlaneShift: float | None=None,
                         Feed_R: float=np.inf, priority: int=0, PortNamePrefix: str='',
                         delay: float=0) -> StripLinePort:
        """
        Add a stripline port.

        See Also
        --------
        openEMS.ports.StripLinePort
        """
        if self.__CSX is None:
            raise Exception('AddStripLinePort: CSX is not set!')
        return ports.StripLinePort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, height,
                                   excite, FeedShift=FeedShift, MeasPlaneShift=MeasPlaneShift, Feed_R=Feed_R,
                                   priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

    def AddCPWPort(self, port_nr: int, metal_prop: CSProperties, start: Vec3, stop: Vec3,
                   prop_dir: Direction, exc_dir: Direction, gap_width: float, excite: float=0, *,
                   FeedShift: float=0, MeasPlaneShift: float | None=None, Feed_R: float=np.inf,
                   priority: int=0, PortNamePrefix: str='', delay: float=0) -> CPWPort:
        """
        Add a coplanar waveguide port.

        See Also
        --------
        openEMS.ports.CPWPort
        """
        if self.__CSX is None:
            raise Exception('AddCPWPort: CSX is not set!')
        return ports.CPWPort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, gap_width,
                             excite, FeedShift=FeedShift, MeasPlaneShift=MeasPlaneShift, Feed_R=Feed_R,
                             priority=priority, PortNamePrefix=PortNamePrefix, delay=delay)

    def CreateNF2FFBox(self, name: str='nf2ff', start: Vec3 | None=None, stop: Vec3 | None=None, *,
                       directions: FaceSwitches | None=None, mirror: FaceMirror | None=None,
                       frequency: Frequencies | None=None, sub_sampling: Sequence[int] | None=None,
                       opt_resolution: Vec3 | None=None, over_sampling: int | None=None) -> nf2ff:
        """
        Create a near-field to far-field box.

        This method will automatically adept the recording box to the current
        FDTD grid and boundary conditions.

        The automatically derived `directions` and `mirror` settings can be
        overruled by passing them explicitly, e.g. to skip a face the antenna
        feed passes through:

        >>> FDTD.CreateNF2FFBox(directions=[1, 1, 1, 1, 0, 1])

        Notes
        -----
        * Make sure the mesh grid and all boundary conditions are finially defined.

        See Also
        --------
        openEMS.nf2ff.nf2ff
        """
        if self.__CSX is None:
            raise Exception('CreateNF2FFBox: CSX is not set!')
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
            elif BC_type[n]==2:
                BC_size[n] = 2
            elif BC_type[n]==3:
                BC_size[n] = self.thisptr.Get_PML_Size(n)+1

        if start is None or stop is None:
            grid = self.__CSX.GetGrid()
            if not grid.IsValid():
                raise Exception('Error::CreateNF2FFBox: Grid is invalid')
            start = np.zeros(3)
            stop  = np.zeros(3)
            for n in range(3):
                l = grid.GetLines(n)
                BC_type = self.thisptr.Get_BC_Type(2*n)
                if not len(l)>(BC_size[2*n]+BC_size[2*n+1]):
                    raise Exception('Error::CreateNF2FFBox: not enough lines in some direction')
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
        Set the CSXCAD Continuous Structure for CAD data handling.

        Notes
        -----
        Ownership is transferred: the C++ structure is destroyed by this class,
        as is any structure set before. The python object stays usable, and is
        invalidated once it is destroyed.

        See Also
        --------
        CSXCAD.ContinuousStructure
        """
        self.__CSX = CSX
        # SetCSX claims ownership C++ side, which stops CSX from destroying it too
        self.thisptr.SetCSX(CSX.thisptr)

    def GetCSX(self) -> ContinuousStructure | None:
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
        Add the edges of the given primitives to the FDTD grid.

        :param dirs: primitives -- one or more primitives
        :param dirs: str -- 'x','y','z' or 'xy', 'yz' or 'xyz' or 'all'
        """
        csx = self.GetCSX()
        if csx is None:
            raise Exception('AddEdges2Grid: Unable to access CSX!')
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
        Run the openEMS FDTD simulation.

        :param sim_path: str -- path to run in and create result data
        :param cleanup: bool -- delete known openEMS output files from sim_path before running (only whitelisted file patterns are removed)
        :param setup_only: bool -- only perform FDTD setup, do not run simulation

        Raises a RuntimeError with the reason if the setup fails, e.g. without an excitation.

        The options of the openEMS executable are keyword arguments, with
        underscores for the dashes. One that is not set keeps the default of
        openEMS. Other options of `openEMS --help` can be passed by their
        name too; an unknown one raises.

        * verbose (int) -- set the openEMS verbosity level 0..3
        * numThreads (int) -- set the number of threads (default 0 --> max)
        * engine (str) -- e.g. 'gpu' for the GPU engine; without it the
          environment variable ``OPENEMS_ENGINE``, if set (``run_testsuite.py
          --engine`` runs a whole test suite this way), else the fastest engine
        * gpu_device (int) -- GPU device of the GPU engine, a number of the
          device list printed at verbose >= 1 (default: the best device)
        * disable_dumps (bool) -- disable all field dumps for faster simulation
        * no_memory_check (bool) -- set up also if the free memory cannot hold
          what the engine needs at least for the mesh (the setup stops then),
          and run on a GPU also if its free memory cannot hold the fields and
          the cell model (the GPU engine stops then)
        * debug_material (bool) - dump material distribution to a vtk file for
          debugging.
        * debug_PEC (bool) - dump metal distribution to a vtk file for debugging
        * debug_operator (bool) - dump operator to vtk file for debugging
        * debug_boxes (bool) - Dump e.g. probe boxes to vtk file for debugging
        * debug_CSX (bool) - Write CSX geometry file to debugCSX.xml
        * dump_statistics (bool) - dump simulation statistics to
          `openEMS_run_stats.txt` and `openEMS_stats.txt`
        * showProbeDiscretization (bool) - show probe discretization information
          for debugging
        * nativeFieldDumps (bool) - dump all fields using the native field
          components
        """
        # a relative sim_path would be resolved against itself after the chdir below
        sim_path = os.path.abspath(sim_path)
        if cleanup and os.path.exists(sim_path):
            self._cleanup_sim_path(sim_path, verbose=verbose)
        if not os.path.exists(sim_path):
            os.mkdir(sim_path)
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
        self.thisptr.SetAbort(val)

    def RequestFDDump(self) -> None:
        """
        Write the frequency domain field dumps with the results so far, at the
        next timestep a running simulation reaches, e.g. from another thread
        while :func:`Run` runs. They are written again, to the same files, at
        the end. Creating the file ``DUMP_FD`` in `sim_path` does the same, and
        openEMS removes it once the dumps are written. Read them, e.g. for an
        NF2FF, in another process: HDF5 is not thread-safe, and openEMS may
        still write its time domain dumps.

        See also :func:`FDDumpPending`.
        """
        self.thisptr.RequestFDDump()

    def FDDumpPending(self) -> bool:
        """
        Whether a dump asked for by :func:`RequestFDDump` is not written yet.
        """
        return self.thisptr.FDDumpPending()

    def Write2XML(self, file: str) -> bool:
        """
        Write the openEMS FDTD setup and CSX data into an \*.xml file.
        Can be run by the standalone openEMS binary.

        :param file: xml file name
        """
        return self.thisptr.Write2XML(file.encode('UTF-8'))

    def ReadFromXML(self, file: str) -> bool:
        """
        Read the openEMS FDTD setup and CSX data from an \*.xml file.
        Warning: Will call reset before reading the file!

        :param file: xml file name
        """
        # resets first, which destroys the structure and invalidates its wrapper
        self.__CSX = None
        return self.thisptr.ReadFromXML(file.encode('UTF-8'))
