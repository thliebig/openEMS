# -*- coding: utf-8 -*-
"""
 Cylindrical coordinates test — the axis and the alpha seam of a closed mesh

 Axis: two opposite z-directed sources, half a turn apart around the r=0 axis of a
 closed mesh: the field is odd under that rotation, so E_z on the axis must
 stay zero. The axis update sums the alpha currents around it, where the two
 alpha lines past the seam repeat the first two and must not count again.

 Conductor on the axis: a thin wire and a plate that begins at the axis, of a
 conducting sheet, are metal there, and so are the caps of lumped elements and a
 short: no voltage along the axis. The boundary condition at r=0 must not matter.
 A current probe around the axis that begins at r=0 has the current of the wire.

 Seam: the first alpha line is the last one too, so the fields must not depend
 on where the alpha mesh starts, beside a dispersive body or a conducting sheet, or
 inside it. Lumped elements work there as anywhere else. On a wedge, the first alpha
 line is a metal wall like any other end of the mesh.
"""

import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from CSXCAD.CSProperties import CSPropLorentzMaterial, CSPropDebyeMaterial
from openEMS import openEMS

Sim_Path = os.path.join(tempfile.gettempdir(), 'Cylindrical_Axis')

FDTD = openEMS(CoordSystem=1, NrTS=5000, EndCriteria=0)
FDTD.SetGaussExcite(5e9, 4e9)
FDTD.SetBoundaryCond(['PEC'] * 6)
CSX = ContinuousStructure(CoordSystem=1)
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(1e-3)
mesh.SetLines('r', np.arange(12))
mesh.SetLines('a', np.linspace(-np.pi, np.pi, 17))
mesh.SetLines('z', np.arange(12) - 5.5)
for n, a in enumerate((np.pi/4, -3*np.pi/4)):
    CSX.AddExcitation(f'src{n}', exc_type=0, exc_val=[0, 0, 1-2*n]).AddBox([3, a, -1.5], [3, a, 1.5])
CSX.AddProbe('v_axis', p_type=0).AddBox([0, 0, -0.5], [0, 0, 0.5])
CSX.AddProbe('v_src', p_type=0).AddBox([3, np.pi/4, -0.5], [3, np.pi/4, 0.5])
FDTD.Run(Sim_Path, cleanup=True)

v_axis, v_src = [np.max(np.abs(np.loadtxt(os.path.join(Sim_Path, p), comments='%')[:, 1])) for p in ('v_axis', 'v_src')]
print(f'  voltage on the axis {v_axis/v_src:.1e} of the source voltage')
assert v_axis < 1e-5*v_src, 'FAIL: E_z on the axis must stay zero'

FDTD = openEMS(CoordSystem=1, NrTS=5000, EndCriteria=0)
FDTD.SetGaussExcite(5e9, 4e9)
FDTD.SetBoundaryCond(['PMC'] + ['PEC'] * 5)
CSX = ContinuousStructure(CoordSystem=1)
FDTD.SetCSX(CSX)
CSX.GetGrid().SetDeltaUnit(1e-3)
CSX.GetGrid().SetLines('r', np.arange(12))
CSX.GetGrid().SetLines('a', np.linspace(-np.pi, np.pi, 17))
CSX.GetGrid().SetLines('z', np.arange(12))
sheet = CSX.AddConductingSheet('sheet', conductivity=5.8e7, thickness=35e-6)
sheet.AddCylinder([0, 0, 0], [0, 0, 3], 0.1)
sheet.AddBox([0, 0, 3], [5, 0, 5])
# the metal of lumped elements: their caps and a short
CSX.AddLumpedElement('RL', ny='r', caps=True, R=50, L=1e-9, LEtype=1).AddBox([0, 0, 5], [3, 0, 7])
CSX.AddLumpedElement('R', ny='r', caps=True, R=50).AddBox([0, 0, 7], [3, 0, 9])
CSX.AddLumpedElement('short', ny='z', caps=False, R=0).AddBox([0, 0, 9], [0, 0, 11])
CSX.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([8, np.pi/4, 3], [8, np.pi/4, 8])
CSX.AddProbe('v_axis', p_type=0).AddBox([0, 0, 0], [0, 0, 11])
CSX.AddProbe('v_src', p_type=0).AddBox([8, np.pi/4, 3], [8, np.pi/4, 8])
for name, r in (('i_axis', 0), ('i_wire', -1)):
    CSX.AddProbe(name, p_type=1, norm_dir=2).AddBox([r, -np.pi, 1], [2, np.pi, 1])
FDTD.Run(Sim_Path, cleanup=True)

v_axis, v_src = [np.max(np.abs(np.loadtxt(os.path.join(Sim_Path, p), comments='%')[:, 1])) for p in ('v_axis', 'v_src')]
print(f'  voltage along the metal on the axis {v_axis/v_src:.1e} of the source voltage')
assert v_axis < 1e-5*v_src, 'FAIL: a conductor or lumped element on the axis is not metal'
i_axis, i_wire = [np.loadtxt(os.path.join(Sim_Path, p), comments='%')[:, 1] for p in ('i_axis', 'i_wire')]
err = np.max(np.abs(i_axis - i_wire)) / np.max(np.abs(i_wire))
print(f'  current of the wire on the axis, probe from r=0 on: {err:.1e}')
assert err < 1e-5, f'FAIL: a probe from r=0 on does not have the current of the axis: {err:.1e}, expected < 1e-5'


def seam_voltage(prop, pole, first_line, span=2*np.pi, a_probe=5*np.pi/8):
    """ The voltage beside a body of this material (None: a conducting sheet) around alpha = pi, on an alpha mesh from first_line on """
    FDTD = openEMS(CoordSystem=1, NrTS=3000, EndCriteria=0)
    FDTD.SetGaussExcite(10e9, 8e9)
    FDTD.SetBoundaryCond(['PEC'] * 6)
    CSX = ContinuousStructure(CoordSystem=1)
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    mesh.SetLines('r', np.arange(5, 16))
    mesh.SetLines('a', first_line + np.linspace(0, span, 17))
    mesh.SetLines('z', np.arange(11))

    z = (0, 8)
    if prop is None:
        mat, z = CSX.AddConductingSheet('mat', conductivity=1e4, thickness=20e-6), (5, 5)
    else:
        mat = prop(CSX.GetParameterSet(), order=1, epsilon=2)
        mat.SetName('mat')
        mat.SetDispersiveMaterialProperty(0, **pole)
        CSX.AddProperty(mat)
    for a in (3*np.pi/4, np.pi if first_line == 0 else -np.pi):   # its halves on both sides of alpha = pi
        mat.AddBox([5, a, z[0]], [12, a + np.pi/4, z[1]])
    CSX.AddExcitation('src', exc_type=0, exc_val=[1, 0, 1]).AddBox([9, np.pi/2, 4], [10, np.pi/2, 5])
    CSX.AddProbe('ut', p_type=0).AddBox([9, a_probe, 6], [9, a_probe, 7])
    FDTD.Run(Sim_Path, cleanup=True)
    return np.loadtxt(os.path.join(Sim_Path, 'ut'), comments='%')[:, 1]


for prop, pole in ((None, None),
                   (CSPropLorentzMaterial, dict(eps_plasma=6e9, eps_pole_freq=5e9, eps_relax=1e-9,
                                                mue_plasma=4e9, mue_pole_freq=5e9, mue_relax=1e-9)),
                   (CSPropDebyeMaterial, dict(eps_delta=2, eps_relax=2e-11))):
    beside, inside = [seam_voltage(prop, pole, first_line) for first_line in (0, -np.pi)]
    err = np.max(np.abs(inside - beside)) / np.max(np.abs(beside))
    print(f'  {prop.__name__ if prop else "conducting sheet"}: seam inside against beside the body: {err:.1e}')
    assert err < 1e-5, f'FAIL: the fields depend on where the alpha mesh starts: {err:.1e}, expected < 1e-5'


def port_voltage(first_line):
    """ Voltage and current of a lumped port in z, a contour around its lines, voltage and current of a port in alpha and the voltage of a series RL, all across alpha = pi, on an alpha mesh from first_line on """
    FDTD = openEMS(CoordSystem=1, NrTS=3000, EndCriteria=0)
    FDTD.SetGaussExcite(10e9, 8e9)
    FDTD.SetBoundaryCond(['PEC'] * 6)
    CSX = ContinuousStructure(CoordSystem=1)
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    mesh.SetLines('r', np.arange(5, 16))
    mesh.SetLines('a', first_line + np.linspace(0, 2*np.pi, 17))
    mesh.SetLines('z', np.arange(11))
    a1, a2 = 7*np.pi/8, 9*np.pi/8
    FDTD.AddLumpedPort(1, 50, [8, a1, 4], [8, a2, 6], 'z', excite=1)
    FDTD.AddLumpedPort(2, 50, [13, 3*np.pi/4, 5], [13, a2, 5], 'y')   # its center in the last alpha cell
    CSX.AddLumpedElement('RL', ny='r', caps=True, R=50, L=1e-9, LEtype=1).AddBox([10, a1, 5], [12, a2, 5])
    CSX.AddProbe('it', p_type=1, norm_dir=2).AddBox([7.5, 13*np.pi/16, 5], [8.5, 19*np.pi/16, 5])   # ends in the middle of cells
    CSX.AddProbe('ut', p_type=0).AddBox([8, np.pi, 4], [8, np.pi, 6])
    CSX.AddProbe('ul', p_type=0).AddBox([10, np.pi, 5], [12, np.pi, 5])
    FDTD.Run(Sim_Path, cleanup=True)
    return [np.loadtxt(os.path.join(Sim_Path, p), comments='%')[:, 1] for p in ('ut', 'port_it_1', 'it', 'port_ut_2', 'port_it_2', 'ul')]


res = port_voltage(0), port_voltage(-np.pi)
for _, it, contour, *_ in res:
    err = np.max(np.abs(contour - it)) / np.max(np.abs(it))
    print(f'  current of a lumped port against a contour around its lines: {err:.1e}')
    assert err < 1e-5, f'FAIL: a port does not have the current around its lines: {err:.1e}, expected < 1e-5'
for name, beside, on in zip(('port, voltage', 'port, current', 'port, contour', 'alpha port, voltage', 'alpha port, current', 'series RL'), *res):
    err = np.max(np.abs(on - beside)) / np.max(np.abs(beside))
    print(f'  lumped {name}: seam on it against beside it: {err:.1e}')
    assert err < 1e-5, f'FAIL: a lumped element depends on where the alpha mesh starts: {err:.1e}, expected < 1e-5'


def subgrid_voltage(first_line):
    """ Inside the sub-grid of a multi-grid, the alpha voltage of the cell above alpha = pi and that of a lumped R across it, on an alpha mesh from first_line on """
    FDTD = openEMS(CoordSystem=1, NrTS=3000, EndCriteria=0, MultiGrid=[10])
    FDTD.SetGaussExcite(10e9, 8e9)
    FDTD.SetBoundaryCond(['PEC'] * 6)
    CSX = ContinuousStructure(CoordSystem=1)
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    mesh.SetLines('r', np.arange(5, 16))
    mesh.SetLines('a', first_line + np.linspace(0, 2*np.pi, 17))
    mesh.SetLines('z', np.arange(11))
    CSX.AddExcitation('src', exc_type=0, exc_val=[1, 0, 1]).AddBox([12, np.pi/2, 4], [13, np.pi/2, 5])
    CSX.AddLumpedElement('R', ny='a', caps=False, R=50).AddBox([8, 3*np.pi/4, 3], [8, 5*np.pi/4, 3])
    CSX.AddProbe('ut', p_type=0).AddBox([7, np.pi, 5], [7, 9*np.pi/8, 5])
    CSX.AddProbe('ur', p_type=0).AddBox([8, 3*np.pi/4, 3], [8, 5*np.pi/4, 3])
    FDTD.Run(Sim_Path, cleanup=True)
    return [np.loadtxt(os.path.join(Sim_Path, p), comments='%')[:, 1] for p in ('ut', 'ur')]


for name, beside, on in zip(('one cell', 'lumped R'), subgrid_voltage(0), subgrid_voltage(-np.pi)):
    err = np.max(np.abs(on - beside)) / np.max(np.abs(beside))
    print(f'  alpha voltage in a sub-grid, {name}: seam on it against beside it: {err:.1e}')
    assert err < 1e-5, f'FAIL: a voltage in a sub-grid depends on where the alpha mesh starts: {err:.1e}, expected < 1e-5'

# the source is on the first alpha line of this wedge, its field must not spread along that wall
on_wall = seam_voltage(prop, pole, np.pi/2, span=np.pi, a_probe=np.pi/2)
assert not on_wall.any(), 'FAIL: the first alpha line of a wedge must be metal'
print('PASS')
