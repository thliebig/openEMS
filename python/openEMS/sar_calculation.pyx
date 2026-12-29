# -*- coding: utf-8 -*-
# cython: language_level=3, embedsignature=True, embedsignature.format=python, annotation_typing=False
#
# Copyright (C) 2025 Thorsten Liebig (Thorsten.Liebig@gmx.de)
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

cimport openEMS.sar_calculation
import os

cdef class SAR_Calculation:
    """
    The specific absorption rate (SAR), local or averaged over a mass, from a raw
    SAR dump of a simulation (CSXCAD ``AddDump`` with `dump_type` 29, and
    ``openEMS(CellConstantMaterial=True)``).

    Parameters
    ----------
    mass : float, optional
        Averaging mass in grams, default 0: local SAR.
    method : {'SIMPLE', 'IEEE_C95_3', 'IEEE_62704'}, optional
        Spatial averaging method, default 'SIMPLE', see
        :meth:`SetAveragingMethod`. No effect with `mass` 0.
    verbose : int, optional
        Verbosity, default 0; `debug` is another name for it.
    autoRange : float, optional
        Only the cells within this many dB of the peak local SAR.
    EnableCubeStats : bool, optional
        Store how each averaging cube was found in the result file.

    Examples
    --------
    .. code-block:: python

        sar = SAR_Calculation(mass=1, method='IEEE_62704')
        sar.CalcFromHDF5(os.path.join(sim_path, 'SAR_raw.h5'),
                         os.path.join(sim_path, 'SAR_1g.h5'))
        values, mesh, data = readSAR(os.path.join(sim_path, 'SAR_1g.h5'))   # W/kg
    """
    def __cinit__(self, *args, **kw):
        self.thisptr = new _SAR_Calculation()
        # the arguments of a subclass count even if it does not pass them on to
        # __init__(), which checks them
        SAR_Calculation.__init__(self, **{name: kw[name] for name in (
            'mass', 'method', 'verbose', 'debug', 'autoRange', 'EnableCubeStats') if name in kw})

    def __init__(self, *, mass: float | None=None, method: str | None=None,
                 verbose: int | None=None, debug: int | None=None, autoRange: float | None=None,
                 EnableCubeStats: bool | int=False) -> None:
        """
        Create a SAR calculation; the arguments are described at :class:`SAR_Calculation`.
        """
        if mass is not None:
            self.SetAveragingMass(mass)
        if method is not None and not self.SetAveragingMethod(method):
            raise ValueError("SAR_Calculation: method must be 'SIMPLE', 'IEEE_C95_3' or 'IEEE_62704', "
                             "got {!r}".format(method))
        for level in (verbose, debug):   # two names for the same
            if level is not None:
                self.SetDebugLevel(int(level))
        if autoRange is not None:
            self.EnableAutoRange(float(autoRange))
        if EnableCubeStats:
            self.EnableCubeStats()

    def __dealloc__(self):
        del self.thisptr

    def SetDebugLevel(self, level: int) -> None:
        """Set the verbosity of the calculation.

        Parameters
        ----------
        level : int
            0 is silent, higher values print progressively more detail about
            the averaging (e.g. the auto range and per frequency summaries).
        """
        self.thisptr.SetDebugLevel(level)

    def EnableProgress(self, enable: bool | int) -> None:
        """Enable or disable the progress indicator during averaging.

        Parameters
        ----------
        enable : bool
            Averaging a large mesh can take a while; this prints how far the
            calculation has come.
        """
        self.thisptr.EnableProgress(enable)

    def SetAveragingMass(self, mass: float) -> None:
        """Set averaging mass in grams (0 = local SAR)."""
        self.thisptr.SetAveragingMass(float(mass)/1000)

    def SetAveragingMethod(self, method: str, silent: bool | int=True) -> bool:
        """Set the spatial averaging method.

        All three methods perform a real cubical mass averaging: a cube is
        grown around each tissue cell until it encloses the averaging mass,
        and the SAR is the absorbed power in that cube divided by its mass.
        They differ only in how strictly the cube has to qualify as valid,
        and therefore in how many cells end up being filled in from a
        neighbouring cell's cube instead:

        * 'SIMPLE' (default) accepts every cube that reaches the target
          mass, even one clipped by the edge of the dump box, so a cube is
          built for essentially every tissue cell. This avoids the surface
          artifacts that the fill-in step can introduce, but does not
          follow the validity rules of the standards.
        * 'IEEE_C95_3' uses the same 5% mass tolerance, but additionally
          requires the cube to fit inside the dump box.
        * 'IEEE_62704' is the strictest: the mass has to match to within
          1e-6, and no more than 10% of the cube volume may be background
          (air). The latter is what rejects cubes sitting on a tissue
          surface.

        Note that this is unrelated to local SAR: an averaging mass of 0
        skips the averaging entirely and the method has no effect.

        Parameters
        ----------
        method : str
            'SIMPLE', 'IEEE_C95_3' or 'IEEE_62704'.
        silent : bool, optional
            Suppress the confirmation message printed by the C++ code.

        Returns
        -------
        bool
            True on success, False if the method name is unknown.

        Notes
        -----
        None of the methods is validated according to IEC/IEEE-62704-1.

        See Also
        --------
        SetAveragingMass
        """
        return self.thisptr.SetAveragingMethod(method.encode('UTF-8'), silent)

    def EnableAutoRange(self, dBmax: float) -> None:
        """Restrict the calculation to the region around the peak.

        Only the cells whose local SAR is within `dBmax` dB of the peak local
        SAR are averaged, which speeds up large meshes with a localised hot
        spot. The result is written on the reduced mesh, so the output covers a
        smaller region than the input.

        The averaged SAR of a cube is the mass weighted mean of the local SAR
        of its cells and can never exceed the largest local SAR inside that
        cube. Everything that is dropped here is therefore below the threshold
        after averaging as well, and the region is padded by roughly one
        averaging cube so that cubes centred just outside it are covered too.
        That padding is an estimate, so this remains a speedup and not a
        guarantee to find the global peak. A warning is printed if the peak
        that was found is itself below the threshold. Do not use the auto range
        for standard compliance work.

        Parameters
        ----------
        dBmax : float
            Range below the peak local SAR, in dB. Values <= 0 disable the
            auto range.
        """
        self.thisptr.EnableAutoRange(float(dBmax))

    def EnableCubeStats(self) -> None:
        """Record per-cell averaging cube statistics in the output file.

        This exposes how the averaging cube was found for every cell and is
        the main handle for validating the averaging against the conformance
        requirements of IEC/IEEE 62704-1 -- it shows which cells got a proper
        centred cube, which fell back to a neighbouring one, and what mass and
        volume each cube actually enclosed.

        Three datasets are added next to the SAR result:

        ``f{n}_CubeType`` (unsigned byte)
            How the cube for this cell was obtained:

            * 0 -- no averaging cube; background/air, or no cube could be built
            * 1 to 6 -- second pass: the cube was built with one face pinned to
              the cell, 1/2 = lower/upper x face, 3/4 = y, 5/6 = z
            * 7 -- first pass: a valid cube enclosing the target mass was found
              centred on the cell itself
            * 8 -- the cell was covered by another cell's cube but never got a
              valid cube of its own

        ``f{n}_CubeMass``
            Mass actually enclosed by the cube, in kg.  Compare against the
            requested averaging mass to check the convergence tolerance.

        ``f{n}_CubeVol``
            Volume of the cube, in m^3.

        .. note::
            Cube statistics can only be recorded for a **single** frequency.
            With more than one frequency of interest the calculation prints a
            warning and writes no statistics.

        See :ref:`concept_sar` for the averaging methods and the output format.
        """
        self.thisptr.EnableCubeStats()

    def CalcFromHDF5(self, h5_fn: str, out_name: str, export_cube_stats: bool | int=False,
                     numThreads: int=0) -> bool:
        """
        Calculate the SAR from a raw SAR dump and write it to a file, which
        :func:`openEMS.sar_utils.readSAR` reads.

        Parameters
        ----------
        h5_fn : str
            The raw SAR dump of the simulation.
        out_name : str
            Result file to write.
        export_cube_stats : bool, optional
            As :meth:`EnableCubeStats`, default False.
        numThreads : int, optional
            Number of threads, default 0: all.

        Returns
        -------
        bool
            True on success.
        """
        if not os.path.exists(h5_fn):
            raise FileNotFoundError('File "{}" does not exist'.format(h5_fn))
        cdef string in_fn = h5_fn.encode('UTF-8')
        cdef string out_fn = out_name.encode('UTF-8')
        cdef unsigned int c_numThreads = numThreads
        if export_cube_stats:
            self.EnableCubeStats()
        with nogil:
            ok = self.thisptr.CalcFromHDF5(in_fn, out_fn, False, c_numThreads)
        return ok

