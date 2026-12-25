# -*- coding: utf-8 -*-
"""
 Seamless metal test -- metal meshed as a closed staircase (SeamlessMetal=True)

 A cavity cut into a metal block by a box or sphere of air with a higher
 priority; with SeamlessMetal=True the surface of the metal is snapped onto
 the mesh as a closed staircase of mesh faces.

 1. A cube of side s, its faces on mesh lines: the staircase is the cube.
    TE101 at  f = c0 / (2 s) * sqrt(2).

 2. A sphere of radius a = 20 cells on a mesh shifted against it:
    TM101 at  f = 2.7437 c0 / (2 pi a),  TE101 at  f = 4.4934 c0 / (2 pi a).

 3. The cube with walls of a third of a cell, tilted, around the axis r=0 of
    a closed cylindrical mesh. Nothing gets out.

 Pass criteria (measured)
   1: |f / f_TE101 - 1| < 0.1 %                       -0.009 %
   2: |f / f_mode - 1| < 2 %, TM101 and TE101          +1.0 %, +1.4 %
   3: |f / f_TE101 - 1| < 1 %                           -0.07 %
      field outside / inside < 1e-6                    0

 For comparison, the metal meshed by its edge midpoints (without the
 option) gives -7.0 % for the cube: on mesh lines the edge midpoints of
 the walls lie on the air box, which wins by priority, so the walls move out
 by a cell. For the sphere it gives -2.7 % and -1.8 %, and twice that on a
 mesh of half the resolution, where seamless metal gives +2.3 %, +2.7 %.
 The thin walls get holes: +6.9 %, field outside / inside 0.36.

 Tested with
  - python 3.14
  - openEMS v0.0.37+

 (c) 2026 Thorsten Liebig <thorsten.liebig@gmx.de>

"""

import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0

unit = 1e-3   # drawing unit: mm
h    = 0.5    # mesh


def peaks(sim_path, f_modes):
    """ the peaks of the field spectrum near the given frequencies """
    d = np.loadtxt(os.path.join(sim_path, 'et'), comments='%')
    t, e = d[:, 0], d[:, 1:4]
    k0 = np.searchsorted(t, 0.5e-9)     # after the pulse
    sig = e[k0:] * np.hanning(len(t) - k0)[:, None]
    n = 16 * len(sig)
    f = np.fft.rfftfreq(n, t[1] - t[0])
    S = (np.abs(np.fft.rfft(sig, n, axis=0))**2).sum(1)
    out = []
    for fm in f_modes:
        i = np.argmax(np.where((f > 0.92*fm) & (f < 1.08*fm), S, 0))
        y0, y1, y2 = np.log(S[i-1:i+2])
        out.append(f[i] + 0.5*(y0 - y2)/(y0 - 2*y1 + y2) * (f[1] - f[0]))
    return out


def resonances(name, lines, add_cavity, f0, fc, nts, f_modes):
    """ ring down of the cavity """
    FDTD = openEMS(NrTS=nts, EndCriteria=0, SeamlessMetal=True)
    FDTD.SetGaussExcite(f0, fc)
    FDTD.SetBoundaryCond(['PEC'] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    for d in 'xyz':
        mesh.AddLine(d, lines)
    metal = CSX.AddMetal('wall')
    metal.AddBox([-100] * 3, [100] * 3, priority=0)
    add_cavity(CSX.AddMaterial('air', epsilon=1))
    # a soft source off centre, a probe elsewhere
    CSX.AddExcitation('src', exc_type=0, exc_val=[0.3, 0.4, 1.0]).AddBox([1.6, 0.8, -2.5], [2.6, 1.8, 2.5])
    CSX.AddProbe('et', p_type=2).AddPoint([-3.3, 2.7, 1.9])

    Sim_Path = os.path.join(tempfile.gettempdir(), 'Seamless_Metal_' + name)
    FDTD.Run(Sim_Path, cleanup=True)

    return peaks(Sim_Path, f_modes)


### 1. the cube on mesh lines
s = 20
f_cube = C0/(2*s*unit)*np.sqrt(2)
lines = np.arange(-s/2 - 2*h, s/2 + 2*h + h/2, h)
f, = resonances('cube', lines, lambda air: air.AddBox([-s/2]*3, [s/2]*3, priority=10),
                11e9, 6e9, 40000, [f_cube])
err = f/f_cube - 1
print(f'  cube: TE101 {f/1e9:.4f} GHz, {100*err:+.3f} % of {f_cube/1e9:.4f} GHz')
assert abs(err) < 1e-3, f'FAIL [cube]: TE101 {100*err:+.3f} % off, expected < 0.1 %'
print('PASS [cube]')

### 2. the sphere
a = 10
modes = {'TM101': 2.7437, 'TE101': 4.4934}
f_ref = [x*C0/(2*np.pi*a*unit) for x in modes.values()]
lines = np.arange(-a - 2*h, a + 2*h + h/2, h) + 0.3*h
fs = resonances('sphere', lines, lambda air: air.AddSphere([0, 0, 0], a, priority=10),
                17e9, 12e9, 80000, f_ref)
for (m, fr), f in zip(zip(modes, f_ref), fs):
    err = f/fr - 1
    print(f'  sphere: {m} {f/1e9:.4f} GHz, {100*err:+.2f} % of {fr/1e9:.4f} GHz')
    assert abs(err) < 2e-2, f'FAIL [sphere]: {m} {100*err:+.2f} % off, expected < 2 %'
print('PASS [sphere]')

### 3. the tilted housing on a cylindrical mesh
FDTD = openEMS(CoordSystem=1, NrTS=40000, EndCriteria=0, SeamlessMetal=True)
FDTD.SetGaussExcite(11e9, 6e9)
FDTD.SetBoundaryCond(['PEC'] * 6)
CSX = ContinuousStructure(CoordSystem=1)
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(unit)
r, alpha, z = np.arange(23), np.linspace(-np.pi, np.pi, 97), np.arange(-22, 23)
mesh.SetLines('r', r)
mesh.SetLines('a', alpha)
mesh.SetLines('z', z)
w = 0.3
for prop, half, prio in ((CSX.AddMetal('wall'), s/2+w, 0), (CSX.AddMaterial('air', epsilon=1), s/2, 10)):
    box = prop.AddBox([-half]*3, [half]*3, priority=prio)
    box.SetCoordinateSystem(0)
    for axis, angle in zip('xyz', (20, 35, 10)):
        box.AddTransform('RotateAxis', axis, angle)
CSX.AddExcitation('src', exc_type=0, exc_val=[0.3, 0.4, 1.0]).AddBox([2, alpha[50], -3], [3, alpha[51], 2])
CSX.AddProbe('et', p_type=2).AddPoint([4, alpha[20], 2])
CSX.AddProbe('out', p_type=2).AddPoint([21, alpha[60], 0])
Sim_Path = os.path.join(tempfile.gettempdir(), 'Seamless_Metal_cylinder')
FDTD.Run(Sim_Path, cleanup=True)
f, = peaks(Sim_Path, [f_cube])
err = f/f_cube - 1
inside, outside = [np.linalg.norm(np.loadtxt(os.path.join(Sim_Path, p), comments='%')[:, 1:4]) for p in ('et', 'out')]
print(f'  tilted housing, cylindrical mesh: TE101 {f/1e9:.4f} GHz, {100*err:+.2f} % of {f_cube/1e9:.4f} GHz, '
      f'field outside / inside {outside/inside:.1e}')
assert abs(err) < 1e-2, f'FAIL [cylinder]: TE101 {100*err:+.2f} % off, expected < 1 %'
assert outside < 1e-6*inside, 'FAIL [cylinder]: the housing leaks'
print('PASS [cylinder]')
