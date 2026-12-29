# -*- coding: utf-8 -*-
"""
 Cylindrical coordinates test — thin wires over the seam, on the axis and in a multi-grid

 A wire (a curve) in a closed pillbox. The mesh repeats its first alpha line as
 the last one: a wire on this seam or across it must act as the same wire turned
 by some mesh lines, also in a field dump. On the axis r=0 and through it, a wire
 must act as metal boxes on the same mesh lines.

 The sub-grid of a multi-grid has only every second alpha line. A wire over the
 split radius must be whole on every line: it is a loop with the ground, where
 a gap would leave a tenth of the current at 1 GHz.
"""

import os, tempfile
import h5py
import numpy as np

from CSXCAD  import ContinuousStructure
from openEMS import openEMS

Sim_Path = os.path.join(tempfile.gettempdir(), 'Cylindrical_Wire')
N = 32
alpha = np.linspace(-np.pi, np.pi, N+1)

def voltage(name, wire=(), boxes=(), turn=0):
    """metal along points or boxes in r, alpha and z, all turned by some alpha lines: a voltage, and the E-field on line 6"""
    FDTD = openEMS(CoordSystem=1, NrTS=3000, EndCriteria=0)
    FDTD.SetGaussExcite(8e9, 8e9)
    FDTD.SetBoundaryCond(['PEC'] * 6)
    CSX = ContinuousStructure(CoordSystem=1)
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    mesh.SetLines('r', np.arange(13))
    mesh.SetLines('a', alpha)
    mesh.SetLines('z', np.arange(9))
    metal = CSX.AddMetal('wire')
    if wire:
        metal.AddCurve([[p[0] for p in wire], [alpha[0]+(p[1]+turn)*2*np.pi/N for p in wire], [p[2] for p in wire]])
    for start, stop in boxes:
        metal.AddBox([start[0], alpha[start[1]], start[2]], [stop[0], alpha[stop[1]], stop[2]])
    src, probe = alpha[(10+turn) % N], alpha[(14+turn) % N]
    CSX.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([9, src, 0], [9, src, 8])
    CSX.AddProbe('ut', p_type=0).AddBox([6, probe, 3], [6, probe, 4])
    line = alpha[(6+turn) % N]
    CSX.AddDump('Et', dump_type=0, dump_mode=1, file_type=1).AddBox([4, line, 2], [8, line, 6])
    path = f'{Sim_Path}_{name}'
    FDTD.Run(path, cleanup=True)
    with h5py.File(os.path.join(path, 'Et.h5'), 'r') as h:
        E = np.array([h['FieldData/TD'][k][()] for k in sorted(h['FieldData/TD'])])
    return np.loadtxt(os.path.join(path, 'ut'), comments='%')[:, 1], E

def loop_admittance(n):
    """a wire on alpha line n: up from a source, along r over the split radius, down to the ground"""
    FDTD = openEMS(CoordSystem=1, NrTS=12000, EndCriteria=0, MultiGrid=[8])
    FDTD.SetGaussExcite(1.5e9, 1.5e9)
    FDTD.SetBoundaryCond(['PEC'] * 6)
    CSX = ContinuousStructure(CoordSystem=1)
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    mesh.SetLines('r', np.arange(21))
    mesh.SetLines('a', np.linspace(-np.pi, np.pi, 65))
    mesh.SetLines('z', np.arange(11))
    da = 2*np.pi/64
    a = -np.pi + n*da
    CSX.AddMetal('wire').AddCurve([[14, 14, 4, 4], [a] * 4, [1, 5, 5, 0]])
    CSX.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([14, a, 0], [14, a, 1])
    CSX.AddProbe('ut', p_type=0).AddBox([14, a, 0], [14, a, 1])
    CSX.AddProbe('it', p_type=1, norm_dir=2).AddBox([13.4, a-0.6*da, 2.5], [14.6, a+0.6*da, 2.5])
    path = f'{Sim_Path}_loop'
    FDTD.Run(path, cleanup=True)
    i, u = [np.loadtxt(os.path.join(path, p), comments='%') for p in ('it', 'ut')]
    i, u = [abs((x[:, 1]*np.exp(-2j*np.pi*1e9*x[:, 0])).sum()) for x in (i, u)]
    return i/u

def diff(a, b):
    return np.linalg.norm(a-b)/np.linalg.norm(b)

none = voltage('none')
post, slant = [(6, 2, 0), (6, 2, 8)], [(6, 3, 0), (8, 9, 8)]
cases = {
    'on the seam':      (voltage('seam', post, turn=-2), voltage('post', post)),
    'across the seam':  (voltage('across', slant, turn=N-6), voltage('slant', slant)),
    'on the axis':      (voltage('axis', [(0, 0, 0), (0, 0, 8)]), voltage('axis_box', boxes=[[(0, 0, 0), (0, 0, 8)]])),
    'through the axis': (voltage('through', [(6, 3, 0), (6, 3, 4), (6, 3+N//2, 4)]),
                         voltage('through_box', boxes=[[(6, 3, 0), (6, 3, 4)], [(0, 3, 4), (6, 3, 4)], [(0, 3+N//2, 4), (6, 3+N//2, 4)]])),
}
for what, (a, b) in cases.items():
    print(f'  wire {what}: off by {diff(a[0], b[0]):.1e}, without a wire by {diff(none[0], b[0]):.1e}, E-field dump off by {diff(a[1], b[1]):.1e}')
even, odd = loop_admittance(10), loop_admittance(11)
print(f'  wire over the split radius: {even:.2e} S on a line of both grids, {odd:.2e} S on one between')
for what, (a, b) in cases.items():
    assert diff(none[0], b[0]) > 0.1
    assert diff(a[0], b[0]) < 1e-3, f'FAIL: a wire {what} does not act as it should'
    assert diff(a[1], b[1]) < 1e-3, f'FAIL: the E-field dump at a wire {what} is wrong'
assert abs(odd/even-1) < 0.1, 'FAIL: a wire over the split radius of a multi-grid is torn'
print('PASS')
