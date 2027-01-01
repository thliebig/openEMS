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

"""Tests for the nf2ff result reader in openEMS.nf2ff and for the transform itself."""

import os
import tempfile
import unittest
import uuid
import numpy as np
import h5py

from CSXCAD import ContinuousStructure
from openEMS import _nf2ff
from openEMS.nf2ff import nf2ff, nf2ff_results
from openEMS.physical_constants import C0, Z0

N_THETA, N_PHI, N_FREQ = 5, 3, 2   # all different, so a wrong axis order shows

THETA = np.linspace(0, np.pi, N_THETA)
PHI   = np.linspace(0, 2*np.pi, N_PHI)
FREQ  = np.array([1e9, 2e9])


def _ref_field(n):
    """Reference far field of frequency *n* in the natural (theta, phi) order."""
    re = np.arange(N_THETA*N_PHI, dtype=np.float64).reshape(N_THETA, N_PHI)
    return (re + n) + 1j*(re + n + 0.5)


def _ref_p_rad(n):
    return np.arange(N_THETA*N_PHI, dtype=np.float64).reshape(N_THETA, N_PHI) + 10*n


def _write_result(path, legacy=False):
    """Write an nf2ff result file in the current or in the legacy format."""
    with h5py.File(path, 'w') as h5:
        h5.attrs['openEMS_HDF5_version'] = np.float64(0.3)
        if legacy:
            h5.attrs['legacy_fmt'] = True

        mesh = h5.create_group('Mesh')
        mesh['theta'] = THETA.astype(np.float32)
        mesh['phi']   = PHI.astype(np.float32)
        mesh['r']     = np.array([1.0], dtype=np.float32)
        mesh.attrs['MeshType'] = np.float32(2)

        nf2ff = h5.create_group('nf2ff')
        nf2ff.attrs['Frequency'] = FREQ
        nf2ff.attrs['Prad'] = np.ones(N_FREQ)
        nf2ff.attrs['Dmax'] = np.ones(N_FREQ)

        for name in ('E_theta', 'E_phi'):
            grp = h5.create_group('/nf2ff/{}/FD'.format(name))
            for n in range(N_FREQ):
                data = _ref_field(n)
                if name == 'E_phi':
                    data = data.conj()
                if legacy:
                    grp['f{}_real'.format(n)] = np.real(data).T
                    grp['f{}_imag'.format(n)] = np.imag(data).T
                else:
                    grp['f{}'.format(n)] = data

        grp = h5.create_group('/nf2ff/P_rad/FD')
        for n in range(N_FREQ):
            data = _ref_p_rad(n)
            grp['f{}'.format(n)] = data.T if legacy else data


class TestNF2FFResults(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.path = os.path.join(self.tmp, 'nf2ff.h5')

    def tearDown(self):
        for fn in os.listdir(self.tmp):
            os.remove(os.path.join(self.tmp, fn))
        os.rmdir(self.tmp)

    def test_mesh_and_attributes(self):
        _write_result(self.path)
        res = nf2ff_results(self.path)
        np.testing.assert_allclose(res.theta, THETA, rtol=1e-6)
        np.testing.assert_allclose(res.phi, PHI, rtol=1e-6)
        np.testing.assert_allclose(res.freq, FREQ)

    def test_both_formats_read_identically(self):
        """The legacy and the current format must decode to the same arrays."""
        for legacy in (False, True):
            # a file of its own per format, so that neither run depends on
            # the other one being closed again
            path = os.path.join(self.tmp, 'nf2ff_legacy_{}.h5'.format(legacy))
            _write_result(path, legacy=legacy)
            res = nf2ff_results(path)
            for n in range(N_FREQ):
                msg = 'legacy={}, f{}'.format(legacy, n)
                self.assertEqual(res.E_theta[n].shape, (N_THETA, N_PHI), msg)
                np.testing.assert_allclose(res.E_theta[n], _ref_field(n),
                                           err_msg=msg)
                np.testing.assert_allclose(res.E_phi[n], _ref_field(n).conj(),
                                           err_msg=msg)
                np.testing.assert_allclose(res.P_rad[n], _ref_p_rad(n),
                                           err_msg=msg)

    def test_reading_does_not_keep_the_file_open(self):
        """A result file must be writable again right after it was read.

        Older HDF5 refuses to create a file that the same process still holds
        open, which is what a leaked reader handle would cause.
        """
        _write_result(self.path)
        res = nf2ff_results(self.path)
        _write_result(self.path, legacy=True)
        self.assertEqual(res.E_theta[0].shape, (N_THETA, N_PHI))

    def test_derived_quantities(self):
        _write_result(self.path)
        res = nf2ff_results(self.path)
        for n in range(N_FREQ):
            E_norm = np.sqrt(np.abs(res.E_theta[n])**2 + np.abs(res.E_phi[n])**2)
            np.testing.assert_allclose(res.E_norm[n], E_norm)
            self.assertEqual(res.E_cprh[n].shape, (N_THETA, N_PHI))


class TestTransform(unittest.TestCase):
    """The far field of a Hertzian dipole, from its exact near field on a closed surface.

    The dipole is off the origin and points in no special direction, and the phase center is somewhere
    else, so every current component and every sign counts. Mirrors: the far field of the dipole and its
    images. The fields are written as openEMS dumps them, there is no simulation.
    """
    freq   = [1e9, 0.8e9]   # two: the planes of the first must not change those of the second
    lam    = C0/1e9
    pos    = np.array([0.31, 0.27, 0.35])*lam
    moment = np.array([0.5, -0.7, 0.6])
    theta  = np.linspace(0, np.pi, 37)
    phi    = np.linspace(0, 2*np.pi, 25)
    PEC, PMC = 1, 2

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def near_field(self, r, sources, k):
        """ The exact E and H field at the points r[3, ...] """
        E, H = 0, 0
        for pos, p in sources:
            d = r - pos.reshape(3, 1, 1, 1)
            R = np.sqrt(np.sum(d**2, axis=0))
            n = d/R
            p = np.broadcast_to(p.reshape(3, 1, 1, 1), d.shape)
            pn = n*np.sum(n*p, axis=0)
            g = np.exp(-1j*k*R)/(4*np.pi*R)
            H = H + g*(1j*k + 1/R)*np.cross(p, n, axis=0)
            E = E + Z0*g*((3*pn - p)*(1/R + 1/(1j*k*R**2)) - 1j*k*(p - pn))
        return E, H

    def far_field(self, sources, center, k):
        """ The exact E_theta and E_phi at a distance of 1 m from the phase center """
        T, P = np.meshgrid(self.theta, self.phi, indexing='ij')
        r_hat = np.array([np.sin(T)*np.cos(P), np.sin(T)*np.sin(P),  np.cos(T)])
        t_hat = np.array([np.cos(T)*np.cos(P), np.cos(T)*np.sin(P), -np.sin(T)])
        p_hat = np.array([-np.sin(P), np.cos(P), 0*P])
        N = sum(p.reshape(3, 1, 1)*np.exp(1j*k*np.tensordot(pos-center, r_hat, 1)) for pos, p in sources)
        f = -1j*k*Z0/(4*np.pi)*np.exp(-1j*k)
        return f*np.sum(N*t_hat, axis=0), f*np.sum(N*p_hat, axis=0)

    def write_dump(self, name, lines, fields, cylinder, closed, data_id=True):
        fn = os.path.join(self.tmp.name, name)
        with h5py.File(fn, 'w') as h5:
            h5.attrs['openEMS_HDF5_version'] = np.float64(0.3)
            if data_id:
                h5.attrs['data_id'] = np.bytes_(str(uuid.uuid4()))
            for axis, l in zip(('rho', 'alpha', 'z') if cylinder else 'xyz', lines):
                h5['Mesh/' + axis] = l
            if cylinder:
                h5['Mesh'].attrs['closed_alpha'] = np.uint8(closed)
            for n, field in enumerate(fields):
                h5['FieldData/FD/f{}'.format(n)] = field.astype(np.complex64)
            h5['FieldData/FD'].attrs['frequency'] = np.array(self.freq)
        return fn

    def check(self, lines, faces, center, cylinder=False, closed=False, mirrors=()):
        """ Transform the near field on the *faces* (axis, index of the line) of the volume *lines*, compare
            the far field, the radiated power and the directivity with the exact ones """
        sources = [(self.pos, self.moment)]
        for mtype, axis, mpos in mirrors:
            images = []
            for pos, p in sources:
                pos, p = pos.copy(), p.copy()
                pos[axis] = 2*mpos - pos[axis]
                p *= -1 if mtype==self.PEC else 1     # the tangential current of an electric dipole
                p[axis] *= -1                         # and its normal one: the opposite
                images.append((pos, p))
            sources = sources + images

        nfc = _nf2ff._nf2ff(self.freq, self.theta, self.phi, center)
        for m in mirrors:
            nfc.SetMirror(*m)
        for axis, idx in faces:
            face = [l if n!=axis else l[[idx]] for n, l in enumerate(lines)]
            r = np.array(np.meshgrid(*face, indexing='ij'))
            if cylinder:
                a = r[1]
                r = np.array([r[0]*np.cos(a), r[0]*np.sin(a), r[2]])
            EH = [self.near_field(r, sources, 2*np.pi*f/C0) for f in self.freq]
            if cylinder:
                EH = [[np.array([F[0]*np.cos(a) + F[1]*np.sin(a), F[1]*np.cos(a) - F[0]*np.sin(a), F[2]]) for F in fields]
                      for fields in EH]
            files = [self.write_dump(name, face, F, cylinder, closed) for name, F in zip(('E.h5', 'H.h5'), zip(*EH))]
            self.assertTrue(nfc.AnalyseFile(*files))
        fn = os.path.join(self.tmp.name, 'nf2ff.h5')
        nfc.Write2HDF5(fn)
        res = nf2ff_results(fn)

        if cylinder:
            center = [center[0]*np.cos(center[1]), center[0]*np.sin(center[1]), center[2]]
        trapz = lambda y, x: np.sum((y[1:] + y[:-1]).T*np.diff(x), axis=-1)/2
        for n, f in enumerate(self.freq):
            E_theta, E_phi = self.far_field(sources, np.array(center), 2*np.pi*f/C0)
            U = (np.abs(E_theta)**2 + np.abs(E_phi)**2)/2/Z0
            peak = np.sqrt(2*Z0*np.max(U))
            np.testing.assert_allclose(res.E_theta[n]/peak, E_theta/peak, rtol=0, atol=0.01)
            np.testing.assert_allclose(res.E_phi[n]/peak, E_phi/peak, rtol=0, atol=0.01)
            P_rad = trapz(trapz(U.T, self.phi)*np.sin(self.theta), self.theta)
            np.testing.assert_allclose(res.Prad[n], P_rad, rtol=0.01)
            np.testing.assert_allclose(res.Dmax[n], 4*np.pi*np.max(U)/P_rad, rtol=0.02)

    def record(self, names, faces, moment, data_id=True):
        """ The dumps of the near field on the *faces* (axis, index of the line) of a box, as a simulation writes them """
        lines = [np.linspace(-0.2, 0.8, 11)*self.lam]*3
        for name, (axis, idx) in zip(names, faces):
            face = [l if n!=axis else l[[idx]] for n, l in enumerate(lines)]
            r = np.array(np.meshgrid(*face, indexing='ij'))
            EH = [self.near_field(r, [(self.pos, moment)], 2*np.pi*f/C0) for f in self.freq]
            for field, F in zip('EH', zip(*EH)):
                self.write_dump('nf2ff_{}{}.h5'.format(field, name), face, F, False, False, data_id)

    def calc(self, directions=(1,)*6, theta=(0, 90), phi=(0, 90), **kw):
        box = nf2ff(ContinuousStructure(), 'nf2ff', [0]*3, [1]*3, directions=directions)
        return box.CalcNF2FF(self.tmp.name, self.freq, theta, phi, **kw)

    def test_stored_result(self):
        """ A stored result is used again only if it is the requested one, of the same recorded fields """
        names, faces = ['_{}'.format(n) for n in range(6)], [(n, i) for n in range(3) for i in (0, -1)]
        self.record(names, faces, self.moment)
        first = self.calc()
        stored = os.stat(first.fn).st_mtime_ns
        self.assertEqual(self.calc().Prad.tolist(), first.Prad.tolist())
        self.assertEqual(os.stat(first.fn).st_mtime_ns, stored)

        center = [0.1, 0, 0]
        moved = self.calc(center=center)
        np.testing.assert_array_equal(moved.E_theta, self.calc(center=center, read_cached=False).E_theta)
        self.assertGreater(np.max(np.abs(np.angle(moved.E_theta[0]/first.E_theta[0]))), 0.1)
        self.assertEqual(self.calc(theta=[30, 60, 90]).E_theta[0].shape, (3, 2))

        # another simulation in the same folder
        self.calc()
        self.record(names, faces, 2*self.moment)
        np.testing.assert_allclose(self.calc().Prad, 4*first.Prad, rtol=1e-5)

        # a face less than the stored result is from: only on request
        stored = self.calc().Prad
        with self.assertRaisesRegex(FileNotFoundError, 'not all fields recorded for "nf2ff"'):
            self.calc(directions=[1, 1, 1, 1, 1, 0])
        self.assertLess(self.calc(directions=[1, 1, 1, 1, 1, 0], read_cached=False).Prad[0], 0.99*stored[0])
        np.testing.assert_allclose(self.calc().Prad, stored, rtol=1e-5)

        # the recorded fields are large, and not needed for the stored result: but all of them or none
        paths = [os.path.join(self.tmp.name, 'nf2ff_{}{}.h5'.format(field, name)) for name in names for field in 'EH']
        os.remove(paths[0])
        for theta in ((0, 90), [45, 60]):
            with self.assertRaisesRegex(FileNotFoundError, 'not all fields recorded for "nf2ff"'):
                self.calc(theta=theta)
        for path in paths[1:]:
            os.remove(path)
        np.testing.assert_allclose(self.calc().Prad, stored, rtol=1e-5)
        with self.assertRaisesRegex(FileNotFoundError, 'no fields recorded for "nf2ff"'):
            self.calc(theta=[45, 60])

        # fields without an ID, recorded by an older openEMS, can have changed at any time
        for moment in (self.moment, 2*self.moment):
            self.record(names, faces, moment, data_id=False)
            Prad = self.calc().Prad
        np.testing.assert_allclose(Prad, 4*first.Prad, rtol=1e-5)

    def test_recorded_faces(self):
        """ Only the faces of this box count, and without any there is no result """
        with self.assertRaisesRegex(FileNotFoundError, 'no fields recorded for "nf2ff"'):
            self.calc()
        # a single box has no number in the file name; the numbered file is left over from another simulation
        self.record(['', '_0'], [(2, -1), (2, 0)], self.moment)
        upper = self.calc(directions=[0, 0, 0, 0, 0, 1])
        nfc = _nf2ff._nf2ff(self.freq, np.deg2rad([0, 90]), np.deg2rad([0, 90]), [0, 0, 0])
        self.assertTrue(nfc.AnalyseFile(*[os.path.join(self.tmp.name, n) for n in ('nf2ff_E.h5', 'nf2ff_H.h5')]))
        nfc.Write2HDF5(os.path.join(self.tmp.name, 'ref.h5'))
        ref = nf2ff_results(os.path.join(self.tmp.name, 'ref.h5'))
        self.assertGreater(ref.Prad[0], 0)
        np.testing.assert_array_equal(upper.E_theta, ref.E_theta)

    def test_box(self):
        lines = [np.linspace(-0.2, 0.8, 41)*self.lam]*3
        self.check(lines, [(n, i) for n in range(3) for i in (0, -1)], np.array([0.1, 0.4, 0.2])*self.lam)

    def test_cylinder(self):
        """ A closed cylinder, and a wedge with its two faces normal to alpha. The center is (r, alpha, z). """
        r, z = np.linspace(0, 0.9, 41)*self.lam, np.linspace(-0.2, 0.8, 41)*self.lam
        ends = [(0, -1), (2, 0), (2, -1)]
        center = [0.2*self.lam, 0.6, 0.2*self.lam]
        with self.subTest('closed'):    # the first line is not repeated at the end
            self.check([r, np.linspace(0, 2*np.pi, 40, endpoint=False), z], ends, center,
                       cylinder=True, closed=True)
        with self.subTest('wedge'):
            self.check([r, np.linspace(-0.5, 2.0, 61), z], ends + [(1, 0), (1, -1)], center, cylinder=True)

    def test_mirrors(self):
        """ One, two and three mirrors: the box is open at a mirror """
        types = (self.PEC, self.PMC, self.PEC)
        pos = np.array([-0.02, 0.01, 0.03])*self.lam
        for axes in ((0,), (1,), (2,), (0, 1), (1, 2), (0, 2), (0, 1, 2)):
            with self.subTest(axes=axes):
                lines = [np.linspace(pos[n]/self.lam if n in axes else -0.2, 0.8, 41)*self.lam for n in range(3)]
                self.check(lines, [(n, i) for n in range(3) for i in (0, -1) if i or n not in axes],
                           np.array([0.1, 0.2, 0.15])*self.lam, mirrors=[(types[n], n, pos[n]) for n in axes])


if __name__ == '__main__':
    unittest.main()
