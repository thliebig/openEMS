# -*- coding: utf-8 -*-
"""
 Impedance ABC (IMP) stability test

 An IMP wall one cell from a dielectric block, the rest of the box PEC, so
 the wall is the only way out: after the excitation pulse the field can only
 decay. The case Mur's ABC is weak at: by Faraday's law its scheme
 dE_t/dt = c dE_t/dn equals d/dt (E_t + eta H x n) = c grad_t E_n, and the
 fringe field of the block drives it; with 'MUR' here the fields grow to
 ~1e20 within 7000 timesteps, on every engine. The IMP wall only dissipates.

 Pass criteria
   the probe at the end of NrTS timesteps is far below its peak (< 1e-3):
   the pulse (DC free, it leaves no static charge in the box) left through
   the wall. The end criteria stays off: in the closed box it stops a run
   before the pulse has left.

 Tested with
  - python 3.13
  - openEMS v0.37+

 (c) 2026 Thorsten Liebig <thorsten.liebig@gmx.de>

"""

import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from openEMS import openEMS

Sim_Path = os.path.join(tempfile.gettempdir(), 'IMP_ABC_Stability')

unit = 1e-3     # 1 mm cells
n    = 25       # mesh lines per direction
gap  = 1        # cells between the wall and the block
NrTS = 20000    # 'MUR' grows to ~1e20 within a third of this

FDTD = openEMS(NrTS=NrTS, EndCriteria=0)
FDTD.SetGaussExcite(5e9, 4e9, dc_free=True)
FDTD.SetBoundaryCond(['IMP', 'PEC', 'PEC', 'PEC', 'PEC', 'PEC'])

CSX = ContinuousStructure()
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(unit)
H = (n - 1) // 2
for d in 'xyz':
    mesh.AddLine(d, np.arange(n) - H)

CSX.AddMaterial('block', epsilon=4).AddBox([-H + gap, -H + 3, -H + 3], [-2, H - 3, H - 3], priority=10)
CSX.AddExcitation('dipole', exc_type=0, exc_val=[0, 0, 1]).AddBox([2, 0, -1], [2, 0, 1])
CSX.AddProbe('E_probe', p_type=2).AddPoint([-H + gap + 1, 1, 0])

FDTD.Run(Sim_Path, cleanup=True, exact_endcriteria=True)

data = np.loadtxt(os.path.join(Sim_Path, 'E_probe'), comments='%')
t, E = data[:, 0], np.linalg.norm(data[:, 1:], axis=1)
peak, last = E.max(), E[-len(E)//20:].max()

print('ended at {:.3g} ns, peak |E| {:.3g}, at the end {:.3g} ({:.1e} of the peak)'.format(
    t[-1] * 1e9, peak, last, last / peak))
assert np.isfinite(last) and last < 1e-3 * peak, 'FAIL: |E| at the end {:.1e} of its peak, expected < 1e-3'.format(last / peak)
print('PASS')
