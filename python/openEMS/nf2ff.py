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
import numpy as np

from typing import TYPE_CHECKING, Optional, Sequence, Union

from CSXCAD import ContinuousStructure
from CSXCAD.CSProperties import CSPropDumpBox

if TYPE_CHECKING:
    from openEMS._types import (Angles, ComplexArray, FaceMirror, FaceSwitches, FloatArray,
                                Frequencies, Lines, PathLike, Vec3)
import h5py
from openEMS import _nf2ff
from openEMS import utilities
from openEMS.utilities import _format

class nf2ff:
    """
    The recording of the fields on a box from which the far field is calculated.
    Create it with :meth:`openEMS.openEMS.CreateNF2FFBox`, before the
    simulation; the parameters are described there.

    Parameters
    ----------
    CSX : CSXCAD.ContinuousStructure
        The structure the field dumps are added to.
    name : str
        Name of the recording and of its files.
    start, stop : sequence of 3 floats
        Corners of the box, in drawing units.
    directions : sequence of 6 bool, optional
        Faces to record: xmin, xmax, ymin, ymax, zmin, zmax.
    mirror : sequence of 6 int, optional
        Mirroring at these faces: 0 none, 1 PEC, 2 PMC.
    frequency : float or sequence of float, optional
        Record at these frequencies in Hz only.
    sub_sampling : sequence of 3 int, optional
        Record every n-th mesh line per direction, and always the last one.
    opt_resolution : sequence of 3 floats, optional
        Resolution of the recording per direction, in drawing units.
    over_sampling : int, optional
        Multiple of the Nyquist rate for this recording. In time domain it
        replaces the `OverSampling` of the solver (default 4), also with less;
        with `frequency` it can only raise the rate.
    """
    CSX: ContinuousStructure
    name: str
    start: 'Vec3'
    stop: 'Vec3'
    directions: 'FaceSwitches'
    mirror: 'FaceMirror'
    freq: 'Optional[Lines]'         # Hz, of the recording or the last CalcNF2FF()
    theta: 'Optional[Lines]'        # degrees, of the last CalcNF2FF()
    phi: 'Optional[Lines]'          # degrees, of the last CalcNF2FF()
    center: 'Optional[Vec3]'        # m, of the last CalcNF2FF()
    dump_type: int
    dump_mode: int
    e_file: str
    h_file: str
    e_dump: CSPropDumpBox
    h_dump: CSPropDumpBox

    def __init__(self, CSX: ContinuousStructure, name: str, start: 'Vec3', stop: 'Vec3', *,
                 directions: 'FaceSwitches | None'=None, mirror: 'FaceMirror | None'=None,
                 frequency: 'Frequencies | None'=None, sub_sampling: Optional[Sequence[int]]=None,
                 opt_resolution: 'Vec3 | None'=None, over_sampling: Optional[int]=None) -> None:
        self.CSX   = CSX
        self.name  = name
        self.start = start
        self.stop  = stop

        self.freq  = None
        self.theta = None
        self.phi   = None
        self.center = None

        self.directions = [True]*6 # all directions by default
        if directions is not None:
            self.directions = directions
            if len(self.directions)!=6:
                raise ValueError('nf2ff: directions needs 6 entries (xmin, xmax, ymin, ymax, zmin, zmax), got {!r}'.format(directions))

        self.mirror = [0]*6
        if mirror is not None:
            self.mirror = mirror
            if len(self.mirror)!=6:
                raise ValueError('nf2ff: mirror needs 6 entries (xmin, xmax, ymin, ymax, zmin, zmax), got {!r}'.format(mirror))
            if any(m not in (0, 1, 2) for m in self.mirror):
                raise ValueError('nf2ff: mirror entries must be 0 (none), 1 (PEC) or 2 (PMC), got {!r}'.format(mirror))
        if over_sampling is not None and not over_sampling >= 1:
            raise ValueError('nf2ff: over_sampling must be at least 1, got {!r}'.format(over_sampling))

        self.dump_type = 0  # default Et/Ht
        self.dump_mode = 1  # default cell interpolated

        self.freq = frequency   # None: broadband recording
        self._recorded_freq = None if frequency is None else np.atleast_1d(frequency)
        if self.freq is not None:
            self.dump_type = 10  # Ef/Hf

            if np.isscalar(self.freq):
                self.freq = [self.freq]

        self.e_file = '{}_E'.format(self.name)
        self.h_file = '{}_H'.format(self.name)

        self.e_dump = CSX.AddDump(self.e_file, dump_type=self.dump_type, dump_mode=self.dump_mode, file_type=1,
                                  sub_sampling=sub_sampling, opt_resolution=opt_resolution,
                                  over_sampling=over_sampling)
        self.h_dump = CSX.AddDump(self.h_file, dump_type=self.dump_type+1, dump_mode=self.dump_mode, file_type=1,
                                  sub_sampling=sub_sampling, opt_resolution=opt_resolution,
                                  over_sampling=over_sampling)
        if self.freq is not None:
            self.e_dump.SetFrequency(self.freq)
            self.h_dump.SetFrequency(self.freq)

#        print(self.directions)
        for ny in range(3):
            pos = 2*ny
            if self.directions[pos]:
                l_start = np.array(start)
                l_stop  = np.array(stop)
                l_stop[ny] = l_start[ny]
                self.e_dump.AddBox(l_start, l_stop)
                self.h_dump.AddBox(l_start, l_stop)
            if self.directions[pos+1]:
                l_start = np.array(start)
                l_stop  = np.array(stop)
                l_start[ny] = l_stop[ny]
                self.e_dump.AddBox(l_start, l_stop)
                self.h_dump.AddBox(l_start, l_stop)

    def __repr__(self) -> str:
        args = [repr(self.name), 'start={}'.format(_format(self.start)), 'stop={}'.format(_format(self.stop))]
        if not all(self.directions):
            args.append('directions={}'.format(_format([bool(d) for d in self.directions])))
        if any(self.mirror):
            args.append('mirror={}'.format(_format(self.mirror)))
        if self._recorded_freq is not None:
            args.append('frequency={}'.format(_format(self._recorded_freq)))
        return 'nf2ff({})'.format(', '.join(args))

    def CalcNF2FF(self, sim_path: 'PathLike', freq: 'Frequencies', theta: 'Angles', phi: 'Angles',
                  radius: float=1, center: 'Vec3'=[0,0,0], outfile: Optional[str]=None,
                  read_cached: Union[bool, int]=True, verbose: int=0) -> 'nf2ff_results':
        """
        Calculate the far field from the recorded fields, after the simulation.

        Parameters
        ----------
        sim_path : str
            Simulation directory with the recordings.
        freq : float or sequence of float
            Frequencies in Hz.
        theta : float or sequence of float
            Polar angles in degrees, measured from +z.
        phi : float or sequence of float
            Azimuth angles in degrees, measured from +x.
        radius : float, optional
            Distance in m at which the fields are given, default 1.
        center : sequence of 3 floats, optional
            Phase center in m (not drawing units), inside the recording box, default
            the origin. On a cylindrical mesh (r, alpha, z), alpha in radians.
        outfile : str, optional
            Result file in `sim_path`, default ``<name>.h5``.
        read_cached : bool, optional
            Return the result in the file if it is the requested one and the recorded
            fields are still the same, default True.
        verbose : int, optional
            Verbosity, default 0.

        Returns
        -------
        nf2ff_results
            The far field. Its angles are in radians.

        Raises
        ------
        FileNotFoundError
            If the fields are not recorded in `sim_path`.

        Examples
        --------
        A cut through the E-plane, with `nf2ff` from
        :meth:`openEMS.openEMS.CreateNF2FFBox`:

        .. code-block:: python

            theta = np.arange(-180, 181, 2)                      # degrees
            result = nf2ff.CalcNF2FF(sim_path, 2.4e9, theta, phi=0)
            D_dBi = 10*np.log10(result.Dmax[0])                  # at the 1st frequency
            pattern = result.E_norm[0][:, 0]                     # over theta, at phi=0
        """
        if np.shape(center) != (3,):
            raise ValueError('CalcNF2FF: center needs 3 coordinates, got {!r}'.format(center))
        if np.isscalar(freq):
            freq = [freq]
        self.freq  = freq
        if np.isscalar(theta):
            theta = [theta]
        self.theta = theta
        if np.isscalar(phi):
            phi = [phi]
        self.phi   = phi
        self.center = center

        if outfile is None:
            fn = os.path.join(sim_path, self.name + '.h5')
        else:
            fn = os.path.join(sim_path,  outfile)
        files = self._RecordedFiles(sim_path)
        current = [self._DataID(f) for pair in files for f in pair if os.path.exists(f)]
        try:
            result = nf2ff_results(fn)
        except (OSError, KeyError):     # there is none, or it was not completed
            result = None
        # the result was calculated from the recorded fields that are (still) there, unless one has no ID
        stored = [] if result is None or result.recorded is None else list(result.recorded)
        unchanged = len(stored)>0 and all(i and i in stored for i in current)
        if not (read_cached and unchanged and self._IsRequested(result, radius)):
            deleted = unchanged and len(current)<len(stored)
            if deleted or len(current)==0:
                raise FileNotFoundError('CalcNF2FF: {} fields recorded for "{}" in "{}", run the simulation first (with the same sim_path)'.format(
                                        'not all' if deleted else 'no', self.name, os.path.abspath(sim_path)))
            nfc = _nf2ff._nf2ff(self.freq, np.deg2rad(theta), np.deg2rad(phi), center, verbose=verbose)

            for ny in range(3):
                nfc.SetMirror(self.mirror[2*ny]  , ny, self.start[ny])
                nfc.SetMirror(self.mirror[2*ny+1], ny, self.stop[ny])

            nfc.SetRadius(radius)

            for fn_e, fn_h in files:
                if not nfc.AnalyseFile(fn_e, fn_h):
                    raise RuntimeError('CalcNF2FF: unable to analyse "{}" and "{}"'.format(fn_e, fn_h))

            if not nfc.Write2HDF5(fn):
                raise RuntimeError('CalcNF2FF: unable to write "{}"'.format(fn))
            with h5py.File(fn, 'a') as h5_file:
                h5_file['nf2ff'].attrs['Center'] = center
                h5_file['nf2ff'].attrs['Mirror'] = self.mirror
            result = nf2ff_results(fn)
        return result

    def _RecordedFiles(self, sim_path):
        """ The E- and H-field file of each recorded face. A face outside of the mesh has none. """
        num = np.count_nonzero(self.directions)
        # openEMS numbers the boxes of a dump, but not a single one
        numbers = [''] if num==1 else ['_{}'.format(n) for n in range(num)]
        files = [[os.path.join(sim_path, '{}{}.h5'.format(name, nr)) for name in (self.e_file, self.h_file)] for nr in numbers]
        return [f for f in files if os.path.exists(f[0]) or os.path.exists(f[1])]

    @staticmethod
    def _DataID(fn):
        """ The ID of the data in a file, openEMS changes it with every write. Empty for a file of openEMS v0.37 or older. """
        try:
            with h5py.File(fn, 'r') as h5_file:
                return h5_file.attrs.get('data_id', b'')
        except OSError:     # not a complete file, AnalyseFile() will say so
            return b''

    def _IsRequested(self, result, radius):
        """ Whether the *result* is for these angles, frequencies, ... """
        return (np.array_equal(result.center, self.center) and np.array_equal(result.mirror, self.mirror)
                and np.abs((result.r-radius)/radius)<1e-6
                and utilities.Check_Array_Equal(np.rad2deg(result.theta), self.theta, 1e-4)
                and utilities.Check_Array_Equal(np.rad2deg(result.phi), self.phi, 1e-4)
                and utilities.Check_Array_Equal(result.freq, self.freq, 1e-6, relative=True))

class nf2ff_results:
    """
    A far field, as returned by :meth:`nf2ff.CalcNF2FF`, or read from its file.

    Parameters
    ----------
    fn : str
        Result file of CalcNF2FF.

    Attributes
    ----------
    freq : array
        Frequencies in Hz.
    theta, phi : array
        Angles in **radians** (CalcNF2FF takes degrees).
    r : array
        Distance in m at which the fields are given.
    Dmax : array
        Maximum directivity per frequency, as a ratio (``10*log10`` for dBi).
    Prad : array
        Radiated power per frequency, in W for a periodic signal. For a pulse the
        fields and powers are Fourier transforms, as the port values are: compare
        them with each other, e.g. ``Prad/port.P_acc``.
    E_theta, E_phi : list of array
        Per frequency: the complex field components in V/m, over (theta, phi).
    E_norm : list of array
        Per frequency: the magnitude of the field, over (theta, phi).
    E_cprh, E_cplh : list of array
        Per frequency: the right and left hand circular components, over
        (theta, phi).
    P_rad : list of array
        Per frequency: the radiated power density in W/m^2, over (theta, phi).
    center : array or None
        Phase center in m, None in a file not written by CalcNF2FF.
    mirror : array or None
        Mirroring at the six faces, None in a file not written by CalcNF2FF.
    recorded : sequence of bytes or None
        The ``data_id`` of each file with recorded fields, None in a file of openEMS
        v0.37 or older.
    fn : str
        The file.
    """
    fn: 'PathLike'
    theta: 'FloatArray'
    phi: 'FloatArray'
    r: 'FloatArray'
    freq: 'FloatArray'
    Dmax: 'FloatArray'
    Prad: 'FloatArray'
    center: 'Optional[FloatArray]'
    mirror: 'Optional[FloatArray]'
    recorded: Optional[Sequence[bytes]]
    E_theta: 'list[ComplexArray]'
    E_phi: 'list[ComplexArray]'
    E_norm: 'list[FloatArray]'
    E_cprh: 'list[ComplexArray]'
    E_cplh: 'list[ComplexArray]'
    P_rad: 'list[FloatArray]'

    def __repr__(self) -> str:
        r = np.ravel(self.r)
        return 'nf2ff_results(freq={}, theta={}, phi={}, r={}, Dmax=[{}])'.format(
            _format(np.ravel(self.freq)), len(self.theta), len(self.phi), _format(r[0] if len(r)==1 else r),
            ', '.join('{:.3g}'.format(d) for d in np.ravel(self.Dmax)))

    def __init__(self, fn: 'PathLike') -> None:
        self.fn  = fn
        with h5py.File(fn, 'r') as h5_file:
            mesh_grp = h5_file['Mesh']
            self.phi   = np.array(mesh_grp['phi'])
            self.theta = np.array(mesh_grp['theta'])
            self.r     = np.array(mesh_grp['r'])

            data  = h5_file['nf2ff']
            self.freq = np.array(data.attrs['Frequency'])

            self.Dmax = np.array(data.attrs['Dmax'])
            self.Prad = np.array(data.attrs['Prad'])
            self.center = data.attrs.get('Center')
            self.mirror = data.attrs.get('Mirror')
            self.recorded = data.attrs.get('RecordedDataIDs')

            THETA, PHI = np.meshgrid(self.theta, self.phi, indexing='ij')
            cos_phi = np.cos(PHI)
            sin_phi = np.sin(PHI)

            # the current format holds one compound complex dataset per frequency,
            # stored (theta, phi). The legacy format, requested by the Octave and
            # Matlab interface, splits the complex data into a real and an
            # imaginary dataset and stores them (phi, theta).
            self._legacy = 'f0_real' in h5_file['/nf2ff/E_theta/FD']

            self.E_theta = []
            self.E_phi   = []
            self.P_rad   = []
            self.E_norm  = []
            self.E_cprh  = []
            self.E_cplh  = []
            for n in range(len(self.freq)):
                E_theta = self._ReadFD(h5_file, 'E_theta', n)
                E_phi   = self._ReadFD(h5_file, 'E_phi'  , n)
                self.P_rad  .append(self._ReadFD(h5_file, 'P_rad', n))

                self.E_theta.append(E_theta)
                self.E_phi  .append(E_phi)
                self.E_norm .append(np.sqrt(np.abs(E_theta)**2 + np.abs(E_phi)**2))
                self.E_cprh .append((cos_phi+1j*sin_phi) * (E_theta+1j*E_phi)/np.sqrt(2.0))
                self.E_cplh .append((cos_phi-1j*sin_phi) * (E_theta-1j*E_phi)/np.sqrt(2.0))

    def _ReadFD(self, h5_file, name, n):
        """Read frequency index *n* of ``/nf2ff/<name>/FD`` as a (theta, phi) array."""
        grp = h5_file['/nf2ff/{}/FD'.format(name)]
        if not self._legacy:
            # h5py maps the compound {r,i} type onto a native complex array
            return np.array(grp['f{}'.format(n)])
        if 'f{}_real'.format(n) in grp:
            data = np.array(grp['f{}_real'.format(n)]) + 1j*np.array(grp['f{}_imag'.format(n)])
        else:
            data = np.array(grp['f{}'.format(n)])   # P_rad is real in both formats
        return np.swapaxes(data, 0, 1)
