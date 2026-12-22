# -*- coding: utf-8 -*-
"""
 Lumped elements on edges inside a material

 A lumped element replaces the material of its edge. In a PEC box with a single
 free edge, the element on it must therefore give the same voltage in a Debye or
 Drude material as in the plain dielectric (eps_inf), and as on a conducting
 sheet or a metal. A C below the capacitance of the mesh cell must stay stable.

 (c) 2026 Thorsten Liebig <thorsten.liebig@gmx.de>

"""

import os
import shutil
import tempfile

import numpy as np

from CSXCAD import ContinuousStructure
from CSXCAD.CSProperties import CSPropDebyeMaterial, CSPropLorentzMaterial
from openEMS import openEMS

eps_inf = 4
Sim_Path = os.path.join(tempfile.gettempdir(), 'Lumped_In_Material')
failed = []


def run(name, element, material=None, sheet=None, nrts=20000):
    """The voltage of the element: on the one free edge of a 2x2x2 mm box, or in the
    plane of a sheet in a 4x4x2 mm box."""
    FDTD = openEMS(NrTS=nrts, EndCriteria=0)
    FDTD.SetGaussExcite(5e9, 5e9)
    FDTD.SetBoundaryCond(['PEC']*6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    n = 3 if sheet is None else 5
    for ny, num in zip('xyz', (n, n, 3)):
        mesh.SetLines(ny, np.arange(num))

    exc_dir = [1, 0, 0] if sheet is None else [0, 0, 1]
    exc = CSX.AddExcitation('exc', 0, exc_dir)
    if sheet is None:
        start, stop = [0, 1, 1], [1, 1, 1]
        material(CSX).AddBox([0, 0, 0], [2, 2, 2], priority=1)
        CSX.AddMetal('pec').AddBox([1, 0, 0], [2, 2, 2], priority=5)
        exc.AddBox(start, stop)
    else:
        start, stop = [1, 2, 1], [2, 2, 1]
        sheet(CSX).AddBox([0, 0, 1], [4, 4, 1], priority=1)
        exc.AddBox([2, 2, 0], [2, 2, 1])
    CSX.AddLumpedElement('elem', ny='x', caps=False, **element).AddBox(start, stop, priority=3)
    CSX.AddProbe('ut', 0).AddBox(start, stop)

    path = os.path.join(Sim_Path, name)
    os.makedirs(path, exist_ok=True)
    FDTD.Run(path, cleanup=True, verbose=0)
    return np.loadtxt(os.path.join(path, 'ut'), comments='%')[:, 1]


def check(label, ok):
    if not ok:
        failed.append(label)
    print('{}: {}'.format('PASS' if ok else 'FAIL', label))


def same(a, b):
    # the same coefficients on that edge: only the rounding of the engines may differ
    return len(a) == len(b) and np.all(np.isfinite(a)) and np.abs(a - b).max() <= 1e-3*np.abs(b).max()


def plain(CSX):
    return CSX.AddMaterial('plain', epsilon=eps_inf)


def lossy(CSX):
    return CSX.AddMaterial('lossy', epsilon=eps_inf, kappa=1)


def dispersive(CSX, cls, **pole):
    mat = cls(CSX.GetParameterSet(), order=1, epsilon=eps_inf)
    mat.SetName('dispersive')
    mat.SetDispersiveMaterialProperty(0, **pole)
    CSX.AddProperty(mat)
    return mat


def debye(CSX):
    return dispersive(CSX, CSPropDebyeMaterial, eps_delta=2, eps_relax=20e-12)


def drude(CSX):
    return dispersive(CSX, CSPropLorentzMaterial, eps_plasma=2e10, eps_relax=1e-10)


def copper(CSX):
    return CSX.AddConductingSheet('cu', conductivity=58e6, thickness=35e-6)


def metal(CSX):
    return CSX.AddMetal('metal')


series   = dict(R=0.01, L=100e-12, C=1e-12, LEtype=1)
parallel = dict(L=1e-9, C=1e-12)
only_c   = dict(C=1e-12)

for name, element in (('series', series), ('parallel', parallel), ('only_c', only_c)):
    ref = run(name + '_plain', element, plain)
    for mat in (lossy, debye, drude):
        check('{} element in {}'.format(name, mat.__name__),
              same(run('{}_{}'.format(name, mat.__name__), element, mat), ref))

for name, element in (('LC', dict(L=1e-6, C=20e-15)), ('RC', dict(R=50, C=20e-15))):
    # the losses of the sheet around the element are small, not zero
    a = run(name + '_sheet', element, sheet=copper, nrts=3000)
    b = run(name + '_metal', element, sheet=metal, nrts=3000)
    check('{} element on a conducting sheet'.format(name),
          len(a) == len(b) and np.all(np.isfinite(a)) and np.abs(a - b).max() < 0.05*np.abs(b).max())

for name, element in (('C', dict(C=9.3e-15)), ('LC', dict(L=1e-8, C=9.3e-15))):
    v = np.abs(run('small_' + name, element, plain))
    check('{} below the capacitance of the cell'.format(name),
          np.all(np.isfinite(v)) and v[len(v)//2:].max() <= v[:len(v)//2].max())

assert not failed, 'FAIL: ' + ', '.join(failed)
shutil.rmtree(Sim_Path, ignore_errors=True)
print('PASS')
