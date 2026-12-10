# -*- coding: utf-8 -*-
# cython: language_level=3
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

import os, time, warnings
import numpy as np
cimport openEMS
from openEMS import ports, nf2ff, automesh, setup_file, utilities, run
from pathlib import Path

from CSXCAD.Utilities import GetMultiDirs

def _ShowDebugFiles(viewer, sim_path, since):
    """ The metal edges of ``debug_PEC`` this run wrote, in `viewer` (if any). """
    if viewer is None:
        return
    from openEMS.Viewer.CLI import ShowDebugFiles
    ShowDebugFiles(viewer, sim_path, since=since, render=False)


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
                            Frequency-domain dumps/probes accumulate at the plain Nyquist rate
                            unless a box sets its own ``over_sampling`` (CSXCAD AddDump/AddProbe).
    :param CoordSystem:    choose coordinate system (0 Cartesian, 1 Cylindrical)
    :param MultiGrid:      define a cylindrical sub-grid radius
    :param TimeStep:       force to use a given timestep (dangerous!)
    :param TimeStepFactor: reduce the timestep by a given factor (>0 to <=1)
    :param TimeStepMethod: 1 or 3 chose timestep method (1=CFL, 3=Rennigs (default))
    :param CellConstantMaterial: set to 1 to assume a material is constant inside a cell (material probing in cell center). Required for SAR, see :meth:`SetCellConstantMaterial`.
    """
    @staticmethod
    def WelcomeScreen():
        """
        Show the openEMS welcome screen.
        """
        _openEMS.WelcomeScreen()

    def __cinit__(self, *args, **kw):
        self.thisptr = new _openEMS()
        self.__CSX = None
        self._setup = setup_file.Setup()
        self._run_control = None

        if 'NrTS' in kw:
            self.SetNumberOfTimeSteps(kw['NrTS'])
            del kw['NrTS']
        else:
            self.SetNumberOfTimeSteps(1e9)
        if 'EndCriteria' in kw:
            self.SetEndCriteria(kw['EndCriteria'])
            del kw['EndCriteria']
        if 'MaxTime' in kw:
            self.SetMaxTime(kw['MaxTime'])
            del kw['MaxTime']
        if 'OverSampling' in kw:
            self.SetOverSampling(kw['OverSampling'])
            del kw['OverSampling']
        if 'CoordSystem' in kw:
            self.SetCoordSystem(kw['CoordSystem'])
            del kw['CoordSystem']
        if 'TimeStep' in kw:
            self.SetTimeStep(kw['TimeStep'])
            del kw['TimeStep']
        if 'TimeStepFactor' in kw:
            self.SetTimeStepFactor(kw['TimeStepFactor'])
            del kw['TimeStepFactor']
        if 'TimeStepMethod' in kw:
            self.SetTimeStepMethod(kw['TimeStepMethod'])
            del kw['TimeStepMethod']
        if 'CellConstantMaterial' in kw:
            self.SetCellConstantMaterial(kw['CellConstantMaterial'])
            del kw['CellConstantMaterial']
        if 'MultiGrid' in kw:
            self.SetMultiGrid(kw['MultiGrid'])
            del kw['MultiGrid']

        assert len(kw)==0, 'Unknown keyword arguments: "{}"'.format(kw)

    def __dealloc__(self):
        # deletes the C++ structure too, which invalidates its wrapper for us
        del self.thisptr

    def Reset(self):
        # Reset destroys the structure, which invalidates its wrapper
        self.__CSX = None
        self.thisptr.Reset()

    def SetNumberOfTimeSteps(self, val):
        """ SetNumberOfTimeSteps(val)

        Set the number of timesteps. E.g. 5e4 (default is 1e9)
        """
        self.thisptr.SetNumberOfTimeSteps(val)

    def SetEndCriteria(self, val):
        """ SetEndCriteria(val)

        Set the end criteria value. E.g. 1e-6 for -60dB, 0 for none (run all timesteps)
        """
        self.thisptr.SetEndCriteria(val)

    def SetOverSampling(self, val):
        """ SetOverSampling(val)

        Set the sampling of the time domain dumps and probes as a multiple of
        the Nyquist rate (default 4). Frequency-domain dumps/probes accumulate
        at the plain Nyquist rate unless a box sets its own ``over_sampling``
        via CSXCAD's AddDump/AddProbe.
        """
        self.thisptr.SetOverSampling(val)

    def SetCellConstantMaterial(self, val):
        """ SetCellConstantMaterial(val)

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

    def SetCoordSystem(self, val):
        """ SetCoordSystem(val)

        Set the coordinate system. 0 --> Cartesian (default), 1 --> cylindrical
        """
        if not (val==0 or val==1):
            raise Exception('SetCoordSystem: Invalid coordinate system')
        if val==0:
            self.thisptr.SetCylinderCoords(False)
        elif val==1:
            self.thisptr.SetCylinderCoords(True)

    def SetMultiGrid(self, radii):
        """ SetMultiGrid(radii)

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

    def SetCylinderCoords(self):
        """ SetCylinderCoords()

        Enable use of cylindircal coordinates.

        See Also
        --------
        openEMS.SetMultiGrid
        """
        self.thisptr.SetCylinderCoords(True)

    def SetTimeStepMethod(self, val):
        """ SetTimeStepMethod(val)

        Set the time step calculation method. (Advanced option)

        Options:

        * 1: CFL criteria
        * 3: Advanced Rennings criteria (default)

        :param val: int -- 1 or 3 (See above)
        """
        self.thisptr.SetTimeStepMethod(val)

    def SetTimeStep(self, val):
        """ SetTimeStep(val)

        Set/force the timestep. (Advanced option)

        It is highly recommended to not use this method! You may use the
        SetTimeStepFactor instead to reduce the time step if necessary!
        """
        self.thisptr.SetTimeStep(val)

    def SetTimeStepFactor(self, val):
        """ SetTimeStepFactor(val)

        Set a time step factor (>0..1) to increase FDTD stability.

        :param val: float -- >0..1
        """
        self.thisptr.SetTimeStepFactor(val)

    def SetMaxTime(self, val):
        """ SetMaxTime(val)

        Set the maximum simulated time, i.e. the physical time the fields are
        propagated for. This is not a wall-clock limit: openEMS divides it by
        the timestep and uses the result as a cap on the number of timesteps.

        Typical values for RF simulations are in the nanosecond range. The
        simulated duration also sets the frequency resolution of the result,
        `df = 1/val`, which is the usual way to choose it.

        :param val: float -- max. simulated time in seconds
        """
        self.thisptr.SetMaxTime(val)

    def SetGaussExcite(self, f0, fc, dc_free=False):
        """ SetGaussExcite(f0, fc, dc_free=False)

        Set a Gaussian pulse as excitation signal.

        :param f0: float -- Center frequency in Hz.
        :param fc: float -- -20dB bandwidth in Hz.
        :param dc_free: bool -- Use a sine instead of a cosine carrier, so the
            pulse has no DC part and leaves no static charge behind. The
            spectrum falls to zero at DC below about f0-fc. With f0=0 the pulse
            is the derivative of the Gaussian, with its peak at about 0.47*fc.
        """
        self.thisptr.SetGaussExcite(f0, fc, dc_free)

    def SetSinusExcite(self, f0):
        """ SetSinusExcite(f0)

        Set a sinusoidal signal as excitation signal.

        :param f0: float -- frequency in Hz.
        """
        self.thisptr.SetSinusExcite(f0)

    def SetDiracExcite(self, f_max):
        """ SetDiracExcite(f_max)

        Set a dirac pulse as excitation signal.

        :param f_max: float -- maximum simulated frequency in Hz.
        """
        self.thisptr.SetDiracExcite(f_max)

    def SetStepExcite(self, f_max):
        """ SetStepExcite(f_max)

        Set a step function as excitation signal.

        :param f_max: float -- maximum simulated frequency in Hz.
        """
        self.thisptr.SetStepExcite(f_max)

    def SetCustomExcite(self, _str, f0, fmax):
        """ SetCustomExcite(_str, f0, fmax)

        Set a custom function as excitation signal. The custom function is supplied as a string which gets
        parsed using `Function Parser for C++ <http://warp.povusers.org/FunctionParser/fparser.html>`_.

        :param _str: str -- Custom function as string literal
        :param f0: -- Base frequency.
        :param fmax: -- Maximum frequency.
        """
        self.thisptr.SetCustomExcite(_str.encode('UTF-8'), f0, fmax)

    def GetExcitation(self):
        """ GetExcitation()

        The excitation set with one of the `Set*Excite` methods or read
        from an XML file.

        :returns: dict with `type` (``'gauss'``, ``'sinus'``, ``'dirac'``,
            ``'step'`` or ``'custom'``), `f0`, `fc` and `f_max` in Hz, or
            None if no excitation is set
        """
        types = {0: 'gauss', 1: 'sinus', 2: 'dirac', 3: 'step', 10: 'custom'}
        t = self.thisptr.GetExciteType()
        if t not in types:
            return None
        return dict(type=types[t], f0=self.thisptr.GetExciteCenterFreq(),
                    fc=self.thisptr.GetExciteCutOffFreq(), f_max=self.thisptr.GetExciteMaxFreq())

    def SetBoundaryCond(self, BC):
        """ SetBoundaryCond(BC)

        Set the boundary conditions for all six FDTD directions.

        Options:

        * 0 or 'PEC' : perfect electric conductor (default)
        * 1 or 'PMC' : perfect magnetic conductor, useful for symmetries
        * 2 or 'MUR' : simple MUR absorbing boundary conditions
        * 3 or 'PML_8' : PML absorbing boundary conditions

        :param BC: (8,) array or list -- see options above
        """
        if not len(BC)==6:
            raise Exception('Invalid boundary condition size!')
        for n in range(len(BC)):
            if type(BC[n])==int:
                self.thisptr.Set_BC_Type(n, BC[n])
                continue
            if BC[n] in ['PEC', 'PMC', 'MUR']:
                self.thisptr.Set_BC_Type(n, ['PEC', 'PMC', 'MUR'].index(BC[n]))
                continue
            if BC[n].startswith('PML_'):
                size = int(BC[n].strip('PML_'))
                self.thisptr.Set_BC_PML(n, size)
                continue
            raise Exception('Unknown boundary condition')

    def AddLumpedPort(self, port_nr, R, start, stop, p_dir, excite=0, **kw):
        """ AddLumpedPort(port_nr, R, start, stop, p_dir, excite=0, **kw)

        Add a lumped port with the given values and location.

        See Also
        --------
        openEMS.ports.LumpedPort
        """
        if self.__CSX is None:
            raise Exception('AddLumpedPort: CSX is not set!')
        port = ports.LumpedPort(self.__CSX, port_nr, R, start, stop, p_dir, excite, **kw)
        self._setup.AddPort(port)
        edges2grid = kw.get('edges2grid', None)
        if edges2grid is not None:
            grid = self.__CSX.GetGrid()
            for n in GetMultiDirs(edges2grid):
                grid.AddLine(n, start[n])
                if start[n] != stop[n]:
                    grid.AddLine(n, stop[n])
        return port

    def AddCurvePort(self, port_nr, R, start, stop, excite=0, **kw):
        """ AddCurvePort(port_nr, R, start, stop, excite=0, **kw)

        Add a curve (wire) port.

        See Also
        --------
        openEMS.ports.CurvePort
        """
        if self.__CSX is None:
            raise Exception('AddCurvePort: CSX is not set!')
        port = ports.CurvePort(self.__CSX, port_nr, R, start, stop, excite, **kw)
        return self._setup.AddPort(port)

    def AddWaveGuidePort(self, port_nr, start, stop, p_dir, E_func = None, H_func = None, kc = 0.0, excite = 0, excite_type = 0, E_file = None, H_file = None, **kw):
        """ AddWaveGuidePort(self, port_nr, start, stop, p_dir, E_func = None, H_func = None, kc = 0.0, excite = 0, excite_type = 0, E_file = None, H_file = None, **kw)

        Add a arbitrary waveguide port.

        See Also
        --------
        openEMS.ports.WaveguidePort
        """
        if self.__CSX is None:
            raise Exception('AddWaveGuidePort: CSX is not set!')
        port = ports.WaveguidePort(self.__CSX, port_nr, start, stop, p_dir, E_func, H_func, kc, excite, excite_type, E_file, H_file, **kw)
        return self._setup.AddPort(port)

    def AddRectWaveGuidePort(self, port_nr, start, stop, p_dir, a, b, mode_name, excite=0, **kw):
        """ AddRectWaveGuidePort(port_nr, start, stop, p_dir, a, b, mode_name, excite=0, **kw)

        Add a rectilinear waveguide port.

        See Also
        --------
        openEMS.ports.RectWGPort
        """
        if self.__CSX is None:
            raise Exception('AddRectWaveGuidePort: CSX is not set!')
        port = ports.RectWGPort(self.__CSX, port_nr, start, stop, p_dir, a, b, mode_name, excite, **kw)
        return self._setup.AddPort(port)

    def AddCircWaveGuidePort(self, port_nr, start, stop, exc_dir, radius, mode_name, pol_ang=0, excite=0, **kw):
        """ AddCircWaveGuidePort(port_nr, start, stop, exc_dir, radius, mode_name, pol_ang=0, excite=0, **kw)

        Add a circular waveguide port.

        See Also
        --------
        openEMS.ports.CircWGPort
        """
        if self.__CSX is None:
            raise Exception('AddCircWaveGuidePort: CSX is not set!')
        port = ports.CircWGPort(self.__CSX, port_nr, start, stop, exc_dir, radius, mode_name, pol_ang, excite, **kw)
        return self._setup.AddPort(port)

    def AddCoaxialPort(self, port_nr, pec_prop, mat_prop, start, stop, prop_dir, r_i, r_o, r_os, excite=0, **kw):
        """ AddCoaxialPort(port_nr, pec_prop, mat_prop, start, stop, prop_dir, r_i, r_o, r_os, excite=0, **kw)

        Add a coaxial port.

        See Also
        --------
        openEMS.ports.CoaxialPort
        """
        if self.__CSX is None:
            raise Exception('AddCoaxialPort: CSX is not set!')
        port = ports.CoaxialPort(self.__CSX, port_nr, pec_prop, mat_prop, start, stop, prop_dir, r_i, r_o, r_os, excite, **kw)
        return self._setup.AddPort(port)

    def AddMSLPort(self, port_nr, metal_prop, start, stop, prop_dir, exc_dir, excite=0, **kw):
        """ AddMSLPort(port_nr, metal_prop, start, stop, prop_dir, exc_dir, excite=0, **kw)

        Add a microstrip transmission line port.

        See Also
        --------
        openEMS.ports.MSLPort
        """
        if self.__CSX is None:
            raise Exception('AddMSLPort: CSX is not set!')
        port = ports.MSLPort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, excite, **kw)
        return self._setup.AddPort(port)

    def AddStripLinePort(self, port_nr, metal_prop, start, stop, prop_dir, exc_dir, height, excite=0, **kw):
        """ AddStripLinePort(port_nr, metal_prop, start, stop, prop_dir, exc_dir, height, excite=0, **kw)

        Add a stripline port.

        See Also
        --------
        openEMS.ports.StripLinePort
        """
        if self.__CSX is None:
            raise Exception('AddStripLinePort: CSX is not set!')
        port = ports.StripLinePort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, height, excite, **kw)
        return self._setup.AddPort(port)

    def AddCPWPort(self, port_nr, metal_prop, start, stop, prop_dir, exc_dir, gap_width, excite=0, **kw):
        """ AddCPWPort(port_nr, metal_prop, start, stop, prop_dir, exc_dir, gap_width, excite=0, **kw)

        Add a coplanar waveguide port.

        See Also
        --------
        openEMS.ports.CPWPort
        """
        if self.__CSX is None:
            raise Exception('AddCPWPort: CSX is not set!')
        port = ports.CPWPort(self.__CSX, port_nr, metal_prop, start, stop, prop_dir, exc_dir, gap_width, excite, **kw)
        return self._setup.AddPort(port)

    def CreateNF2FFBox(self, name='nf2ff', start=None, stop=None, **kw):
        """ CreateNF2FFBox(name='nf2ff', start=None, stop=None, **kw)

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
        directions = [True]*6
        mirror     = [0]*6
        BC_size = [0]*6
        BC_type = [0]*6
        for n in range(6):
            BC_type[n] = self.thisptr.Get_BC_Type(n)
            if BC_type[n]==0:
                directions[n]= False
                mirror[n]    = 1  # PEC mirror
            elif BC_type[n]==1:
                directions[n]= False
                mirror[n]    = 2  # PMC mirror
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
        directions = kw.pop('directions', directions)
        mirror     = kw.pop('mirror',     mirror)
        box = nf2ff.nf2ff(self.__CSX, name, start, stop, directions=directions, mirror=mirror, **kw)
        return self._setup.AddNF2FF(box)

    def SetCSX(self, ContinuousStructure CSX):
        """ SetCSX(CSX)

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

    def GetCSX(self):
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

    def AddEdges2Grid(self, dirs, primitives=None, properties=None, **kw):
        """ AddEdges2Grid(primitives, dirs, **kw)

        Add the edges of the given primitives to the FDTD grid.

        :param dirs: primitives -- one or more primitives
        :param dirs: str -- 'x','y','z' or 'xy', 'yz' or 'xyz' or 'all'
        """
        csx = self.GetCSX()
        if csx is None:
            raise Exception('AddEdges2Grid: Unable to access CSX!')
        prim_list = []
        if primitives is not None and  type(primitives) is not list:
            prim_list.append(primitives)
        elif primitives is not None:
            prim_list += primitives

        if properties is not None and  type(properties) is not list:
            prim_list += properties.GetAllPrimitives()
        elif properties is not None:
            for prop in properties:
                prim_list += prop.GetAllPrimitives()

        grid = csx.GetGrid()
        for prim in prim_list:
            hint = automesh.mesh_hint_from_primitive(prim, dirs, **kw)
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
        utilities.CleanupSimPath(sim_path, verbose=verbose)

    def Run(self, sim_path, cleanup=False, setup_only=False, control=None, viewer=None, verbose=None,
            **options):
        """ Run(sim_path, cleanup=False, setup_only=False, control=None, viewer=None, verbose=None, **options)

        Run the openEMS FDTD simulation.

        :param sim_path: str -- path to run in and create result data
        :param cleanup: bool -- delete known openEMS output files from sim_path before running (only whitelisted file patterns are removed)
        :param setup_only: bool -- only perform FDTD setup, do not run simulation
        :param control: str -- run in a child process that can be watched and
            controlled (see :mod:`openEMS.run`): ``'viewer'`` shows it in a dock
            of the window of `viewer` (below), ``'window'`` shows the console
            output, the progress and the energy decay in a window with Stop,
            Kill and new end criteria or max. timesteps, and closes it when the
            run ends; ``'process'`` passes the output through to the console,
            where Ctrl-C stops the run with its results written and a second
            Ctrl-C kills it. The setup goes to the child as ``openEMS_setup.xml``
            in `sim_path`. Default None: the environment variable
            ``OPENEMS_RUN_CONTROL``, else in this process; ``'none'`` or False:
            in this process. A killed run raises :class:`RuntimeError`. Without
            a display, or with ``CSXCAD_VIEWER_OUTPUT`` set, ``'window'`` runs
            as ``'process'``.
        :param viewer: :class:`CSXCAD.Viewer.Viewer` -- with ``control='viewer'``
            the run is shown in a dock of this viewer's window (opened if it
            is not open), next to the structure; the window stays open when
            the run ends, the script adds its results to the viewer and shows
            them there with ``viewer.Show()`` (or ``Results.Show(viewer=)``).
            With a viewer the default control is ``'viewer'`` (unless
            ``OPENEMS_RUN_CONTROL`` says otherwise); ``'viewer'`` without a
            viewer, or without its GUI (PySide6 and a display), runs as
            ``'window'``. The metal edges of ``debug_PEC`` (``PEC_dump.vtp``)
            are added to the viewer as the item ``results/debug/PEC_dump.vtp``
            to hide or remove (in the dock as soon as they are written; they
            need a view of their own, see ``Horn_Antenna.py``). A run in the
            dock that is killed or fails keeps the window open until it is
            closed; then ``Run()`` raises (or returns the setup error code) as
            without a viewer.
        :param verbose: int -- the openEMS verbosity level 0..3
        :param options: the openEMS options, see below

        Once the setup succeeded, the structure, ports and NF2FF boxes are
        written to `sim_path` (``openEMS_setup.xml`` and ``.json``, see
        :meth:`Write2XML`), so that ``openems-view sim_path`` shows the
        simulation without the script.

        `options` are almost all command-line options supported by the main
        openEMS executable, as keyword parameters (replace dashes with
        underscores). Supported options may vary from versions to versions,
        see `./openEMS --help`). Examples are:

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
        * debug_PEC (bool) - dump the metal edges of the mesh to `PEC_dump.vtp`
          for debugging; ``openems-view sim_path`` shows them (item
          ``results/debug/PEC_dump.vtp``), as does ParaView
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
        kw = dict(options)
        if verbose is not None:
            kw['verbose'] = verbose
        # an unknown value fails before anything is removed
        mode = run.ControlMode(control)
        if viewer is not None and control is None and not os.environ.get(run.CONTROL_ENV):
            mode = 'viewer'
        # a relative sim_path would be resolved against itself after the chdir below
        sim_path = os.path.abspath(sim_path)
        # e.g. a script started again while its run goes on in the background
        run.CheckNoLiveRun(sim_path)
        if cleanup and os.path.exists(sim_path):
            self._cleanup_sim_path(sim_path, verbose=kw.get('verbose'))
        if not os.path.exists(sim_path):
            os.mkdir(sim_path)
        os.chdir(sim_path)
        if mode is not None:
            return self._RunChild(sim_path, setup_only, mode, kw, viewer)
        started = time.time()
        try:
            return self._RunHere(sim_path, setup_only, kw)
        finally:
            _ShowDebugFiles(viewer, sim_path, started)

    def _RunHere(self, sim_path, setup_only, kw, write_setup=True):
        """ Set up and run in this process, in `sim_path`, the working
        directory. `write_setup` False: no ``openEMS_setup.xml`` (the child
        process of :meth:`Run` runs it, with the ports and results the
        script stored next to it). """
        if 'engine' not in kw and os.environ.get('OPENEMS_ENGINE'):
            kw['engine'] = os.environ['OPENEMS_ENGINE']
        self._SetLibraryArguments(kw)

        if Path(os.getcwd()).resolve() != Path(sim_path).resolve():
            raise RuntimeError('Current working directory is different from `sim_path`. If you encounter this error, please report it to the developers, because it should never happen in normal conditions, it is not your fault. ')

        _openEMS.WelcomeScreen()
        cdef int EC
        with nogil:
            EC = self.thisptr.SetupFDTD()
        if EC!=0:
            print('Run: Setup failed, error code: {}'.format(EC))
        elif write_setup:
            # for openems-view: after the setup, which checked the excitation
            # and boundaries Write2XML needs
            try:
                self.Write2XML(os.path.join(sim_path, setup_file.RUN_SETUP))
            except Exception as err:
                warnings.warn('Run: setup not written to {}: {}'.format(sim_path, err))
        if setup_only or EC!=0:
            return EC
        with nogil:
            self.thisptr.RunFDTD()

    def _RunChild(self, sim_path, setup_only, mode, kw, viewer=None):
        """ Run in a child process with run control, see :meth:`Run`. """
        xml = os.path.join(sim_path, setup_file.RUN_SETUP)
        if not self.Write2XML(xml):
            raise RuntimeError('Run: the setup could not be written to {}, see the error above'.format(xml))
        rc = run.RunControl(xml, sim_path, run.OptionsToArgs(kw), setup_only=setup_only)
        self._run_control = rc
        try:
            mode = run.ShownMode(mode, viewer)
            if mode == 'viewer':
                from openEMS.Viewer.RunPanel import RunInViewer
                RunInViewer(rc, viewer, name='Run')   # shows the debug files when written
            elif mode == 'window':
                from openEMS.Viewer.RunPanel import RunWindowed
                RunWindowed(rc, close=True, name='Run')
            else:
                run.RunConsole(rc, name='Run')
        finally:
            self._run_control = None
        if mode != 'viewer':
            _ShowDebugFiles(viewer, sim_path, rc.state.started)
        state = rc.state
        outcome = state.Outcome()
        if outcome == 'killed':
            raise RuntimeError('Run: the simulation was killed, its results are incomplete')
        if outcome == 'error':
            err = state.RunError()
            if err is not None and err.get('kind') == 'setup':
                print('Run: Setup failed, error code: {}'.format(err.get('code')))
                return err.get('code')
            raise RuntimeError('Run: ' + state.ErrorMessage())
        if setup_only:
            return 0

    def SetAbort(self, val):
        """ SetAbort(val)

        Stop a running simulation, e.g. from another thread while :meth:`Run`
        runs; the results so far are written. Also with ``Run(control=...)``.
        """
        if val and self._run_control is not None:
            self._run_control.Send('stop')
        self.thisptr.SetAbort(val)

    def RequestFDDump(self):
        """ RequestFDDump()

        Write the frequency domain field dumps with the results so far, at the
        next timestep a running simulation reaches, e.g. from another thread
        while :func:`Run` runs. They are written again, to the same files, at
        the end. Creating the file ``DUMP_FD`` in `sim_path` does the same, and
        openEMS removes it once the dumps are written. Read them, e.g. for an
        NF2FF, in another process: HDF5 is not thread-safe, and openEMS may
        still write its time domain dumps.

        See also :func:`FDDumpPending`.
        """
        if self._run_control is not None:
            self._run_control.DumpFD()
            return
        self.thisptr.RequestFDDump()

    def FDDumpPending(self):
        """ FDDumpPending()

        Whether a dump asked for by :func:`RequestFDDump` is not written yet.
        """
        if self._run_control is not None:
            return self._run_control.FDDumpPending()
        return self.thisptr.FDDumpPending()

    def Write2XML(self, file):
        """ Write2XML(file)

        Write the openEMS FDTD setup and CSX data into an \*.xml file.
        Can be run by the standalone openEMS binary.

        The ports and NF2FF boxes are written next to it, see
        :meth:`WriteSetup`.

        :param file: xml file name
        """
        ok = self.thisptr.Write2XML(file.encode('UTF-8'))
        if ok:
            try:
                self.WriteSetup(setup_file.SetupFileName(file))
            except (TypeError, OSError) as err:
                warnings.warn('Write2XML: setup file not written: {}'.format(err))
        return ok

    def ReadFromXML(self, file):
        """ ReadFromXML(file)

        Read the openEMS FDTD setup and CSX data from an \*.xml file.
        Warning: Will call reset before reading the file!

        :param file: xml file name
        """
        # resets first, which destroys the structure and invalidates its wrapper
        self.__CSX = None
        self._setup.Clear()
        return self.thisptr.ReadFromXML(file.encode('UTF-8'))

    def GetPorts(self):
        """ GetPorts()

        The ports added with the `Add*Port` methods, or recreated by
        :meth:`ReadSetup`, in the order they were added.

        :returns: list of :class:`openEMS.ports.Port`
        """
        return self._setup.GetPorts()

    def GetPort(self, port_nr, prefix=''):
        """ GetPort(port_nr, prefix='')

        The port with the number `port_nr` and the `PortNamePrefix` `prefix`,
        see :meth:`GetPorts`.
        """
        return self._setup.GetPort(port_nr, prefix)

    def AddPort(self, port):
        """ AddPort(port)

        Add a port created directly from :mod:`openEMS.ports` (with the
        structure, not through an `Add*Port` method), so that
        :meth:`WriteSetup` stores it too. Adding a port twice has no effect.

        :param port: :class:`openEMS.ports.Port`
        :returns: the port
        """
        return self._setup.AddPort(port)

    def AddNF2FFBox(self, box):
        """ AddNF2FFBox(box)

        As :meth:`AddPort`, for an :class:`openEMS.nf2ff.nf2ff` box created
        directly instead of by :meth:`CreateNF2FFBox`.
        """
        return self._setup.AddNF2FF(box)

    def GetNF2FFBoxes(self):
        """ GetNF2FFBoxes()

        The boxes created with :meth:`CreateNF2FFBox`, or recreated by
        :meth:`ReadSetup`.

        :returns: list of :class:`openEMS.nf2ff.nf2ff`
        """
        return self._setup.GetNF2FFBoxes()

    def WriteSetup(self, file):
        """ WriteSetup(file)

        Write the ports and NF2FF boxes, as JSON, so that :meth:`ReadSetup`
        can recreate them for post-processing after :meth:`ReadFromXML`.
        :meth:`Write2XML` writes this file next to the XML, with the same
        name ending in `.json`.

        Stored are the ports of the `Add*Port` methods and the boxes of
        :meth:`CreateNF2FFBox`; add ports and boxes created directly with
        :meth:`AddPort` and :meth:`AddNF2FFBox`. Without an openEMS object,
        :class:`openEMS.setup_file.Setup` does the same.

        :param file: str -- JSON file name
        """
        self._setup.Write(file)

    def ReadSetup(self, file):
        """ ReadSetup(file)

        Recreate the ports and NF2FF boxes written by :meth:`WriteSetup`,
        for the structure read by :meth:`ReadFromXML`. Nothing is added to
        the structure: every property a port would create has to exist in it
        already, unchanged (look aside), and the port then uses it.

        >>> FDTD = openEMS()
        >>> FDTD.ReadFromXML('sim/model.xml')
        >>> FDTD.ReadSetup('sim/model.json')
        >>> port = FDTD.GetPort(1)
        >>> port.CalcPort('sim', f)

        :param file: str -- JSON file name
        :raises ValueError: if a property is missing, ambiguous or differs
        """
        CSX = self.GetCSX()
        if CSX is None:
            raise Exception('ReadSetup: no structure, call ReadFromXML first')
        self._setup.Read(file, CSX)
