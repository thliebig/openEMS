# -*- coding: utf-8 -*-
"""
 Surface impedance test — conductor loss of ConductingSheet bodies

 1. Plane-wave transmission through a thin copper layer (1D channel of PEC and
    PMC walls, PML at both z-ends, as in Conducting_Sheet.py). The layer is a
    ConductingSheet box of thickness t collapsed onto one mesh line, a body
    thinner than the mesh, which is modelled as a sheet:

        T(f) = 2 / (2 + Z0 Y(f)),   Y = 2 sigma / gamma * tanh(gamma t / 2)

    With a Roughness of 1 um rms and t = 18 um, many skin depths, Y = 2 / Zs
    with Zs of the gradient model (see 2.), drawn as a box and as a flat sheet
    with a Thickness.

 2. A rectangular TE101 cavity with ConductingSheet walls (3D boxes, the
    inner faces on mesh lines). The quality factor from the ring-down is
    compared with the closed form (Pozar, Microwave Engineering, eq. 6.46)

        Qc = (k a d)^3 b eta / (2 pi^2 Rs) / (2 a^3 b + 2 b d^3 + a^3 d + a d^3)

    smooth and rough, for which Rs is the real part of the surface impedance
    of the gradient model from its 1D solution (G. Gold, K. Helmreich, "A
    Physical Surface Roughness Model and Its Applications", IEEE TMTT 65
    (2017) 3720-3732). The conductivity is lowered to keep the ring-down short.

 3. Without a max. frequency (a step with f_max 0) a body is PEC: the probes
    behind a ConductingSheet body equal those behind the same Metal body.

 4. A TM010 pillbox cavity on a cylindrical mesh (closed in alpha, with the
    axis; also as a multi-grid), the walls ConductingSheet bodies. The wall currents run along r
    and z, across faces whose widths are arcs along alpha. The Q from the
    ring-down is compared with the closed form (Pozar, eq. 6.57)

        Qc = eta x01 / (2 Rs (1 + a/d))

    smooth and rough.

 5. A wire thinner than a cell, straight and across the mesh, in a PEC box with
    a lumped port at its end: the resistance, against the same PEC wire. At
    these frequencies it is that of the full cross-section, l / (sigma pi r^2).

 6. A 1D cavity filled with a Debye or a Lorentz material, one end a
    ConductingSheet body. Its face is on a mesh line, or drawn a bit further and
    moved to the same line: there the edges of the surface are in the material
    as well. Both must be the same.

 7. Tilted and curved walls on a Cartesian mesh: the TE101 mode of a box cut
    out of a ConductingSheet block and turned about all three axes, and the
    TM101 mode of a sphere,

        Qc = eta / (2 Rs) (u - 2 / u),   u = k r = 2.7437

    The surface of the staircase is up to 1.7 times that of the walls, and
    without a correction the Q is too low by as much (about 0.6 of the closed
    form for both). With it they are 2 % too low with these cells.

 Pass criteria
   1: |dB(T_fdtd) - dB(T_analytic)| < 0.4 dB, |arg(T_fdtd / T_analytic)| < 3 deg
      (1 .. 10 GHz), smooth and rough; the rough layer 0.1 dB or more off
      the smooth one
   2: Q within 2 % of the closed form, smooth and rough
   3: max. deviation from the Metal body below 1e-6 of the peak
   4: Q within 2 % of the closed form, smooth and rough
   5: resistance within 2 %
   6: max. deviation from the body on the mesh line below 1e-6 of the peak
   7: Q within 4 % of the closed form

 Tested with
  - python 3.14
  - openEMS v0.37+

"""

import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from CSXCAD.CSProperties import CSPropDebyeMaterial, CSPropLorentzMaterial
from openEMS import openEMS
from openEMS.physical_constants import Z0, MUE0, C0
from openEMS.utilities import DFT_time2freq
from _surface_impedance import zs_gradient

unit = 1e-3   # drawing unit: mm


### 1. Plane wave through a thin copper layer
dz, width, length = 0.25, 1.0, 150
z_src, z_sheet, z_probe = 20, 60, 110
freq = np.linspace(1e9, 10e9, 91)


def run_layer(name, sigma=0, t=0, rq=0, flat=False):
    FDTD = openEMS(NrTS=40000, EndCriteria=1e-5)
    FDTD.SetGaussExcite(5.5e9, 4.5e9)
    FDTD.SetBoundaryCond(['PEC', 'PEC', 'PMC', 'PMC', 'PML_8', 'PML_8'])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', [0, width/2, width])
    mesh.AddLine('y', [0, width/2, width])
    mesh.AddLine('z', np.arange(0, length + dz, dz))
    CSX.AddExcitation('plane', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, z_src], [width, width, z_src])
    CSX.AddProbe('et', p_type=2).AddPoint([width/2, width/2, z_probe])
    if t > 0:
        cs = CSX.AddConductingSheet('layer', conductivity=sigma, roughness=rq, thickness=t if flat else 0)
        h = 0 if flat else t/2/unit
        cs.AddBox([0, 0, z_sheet - h], [width, width, z_sheet + h], priority=10)
    Sim_Path = os.path.join(tempfile.gettempdir(), 'SurfaceImpedance_' + name)
    FDTD.Run(Sim_Path, cleanup=True, exact_endcriteria=True)
    data = np.loadtxt(os.path.join(Sim_Path, 'et'), comments='%')
    return DFT_time2freq(data[:, 0], data[:, 1], freq)


def dev(T, T_ref):
    return np.max(np.abs(20*np.log10(np.abs(T/T_ref)))), np.max(np.abs(np.angle(T/T_ref, deg=True)))


print('Running reference (no layer)...')
E_ref = run_layer('Ref')
sigma = 5.8e7
T_smooth = {}
for t in (1e-6, 18e-6):
    gamma = np.sqrt(1j*2*np.pi*freq*MUE0*sigma)
    T_ana = 2/(2 + Z0*2*sigma/gamma*np.tanh(gamma*t/2))
    name = 'layer_{:g}um'.format(t*1e6)
    T_smooth[t] = T = run_layer(name, sigma, t)/E_ref
    dB_err, ph_err = dev(T, T_ana)
    print(f'  {name}: max |dB error| = {dB_err:.3f} dB, max |phase error| = {ph_err:.2f} deg')
    assert dB_err < 0.4, f'FAIL [{name}]: |T| deviates {dB_err:.3f} dB from analytic, expected < 0.4 dB'
    assert ph_err < 3, f'FAIL [{name}]: arg(T) deviates {ph_err:.2f} deg from analytic, expected < 3 deg'
    print(f'PASS [{name}]')

t, rq = 18e-6, 1e-6
T_ana = 2/(2 + Z0*2/np.array([zs_gradient(f, sigma, rq) for f in freq]))
for name, flat in (('rough_layer', False), ('rough_sheet', True)):
    T = run_layer(name, sigma, t, rq, flat)/E_ref
    dB_err, ph_err = dev(T, T_ana)
    dB_rough, _ = dev(T, T_smooth[t])
    print(f'  {name}: max |dB error| = {dB_err:.3f} dB, max |phase error| = {ph_err:.2f} deg; {dB_rough:.2f} dB off the smooth one')
    assert dB_err < 0.4, f'FAIL [{name}]: |T| deviates {dB_err:.3f} dB from analytic, expected < 0.4 dB'
    assert ph_err < 3, f'FAIL [{name}]: arg(T) deviates {ph_err:.2f} deg from analytic, expected < 3 deg'
    assert dB_rough > 0.1, f'FAIL [{name}]: the roughness changes |T| by only {dB_rough:.3f} dB'
    print(f'PASS [{name}]')


### 2. TE101 cavity with lossy (and rough) walls
a, b, d, wall, res = 22.86, 10.16, 20.0, 1.0, 1.0   # mm
sigma_cav = 5.8e6         # lowered conductivity: Q ~ 2500, short ring-down
rq_cav = 6.3e-6           # Rq / skin depth ~ 3 at 10 GHz


def ringdown(t, sig, f_near):
    """ resonance frequency near f_near and Q of the ring-down in the probe signal """
    dt = t[1] - t[0]
    window = np.hanning(int(80/f_near/dt) | 1)       # low pass, +/- 2.5 % around f_near
    base = np.convolve(sig*np.exp(-2j*np.pi*f_near*t), window, 'valid')
    tb = np.arange(len(base))*dt
    sel = slice(len(base)//10, -len(base)//10)       # after the excitation
    f_res = f_near + np.polyfit(tb[sel], np.unwrap(np.angle(base[sel])), 1)[0]/(2*np.pi)
    return f_res, -np.pi*f_res/np.polyfit(tb[sel], np.log(np.abs(base[sel])), 1)[0]


def run_cavity(name, rq):
    FDTD = openEMS(NrTS=30000, EndCriteria=0)
    FDTD.SetGaussExcite(8e9, 2.2e9)     # the mode is just below the max. frequency, with 30 cells per wavelength
    FDTD.SetBoundaryCond(['PEC']*6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    W = 2*res                           # even cells: the timestep is as large as it can be
    for ax, L in (('x', a), ('y', b), ('z', d)):
        mesh.AddLine(ax, np.r_[-W, -W/2, np.linspace(0, L, int(np.ceil(L/res)) + 1), L + W/2, L + W])
    cs = CSX.AddConductingSheet('wall', conductivity=sigma_cav, roughness=rq)
    for p1, p2 in (([-W, -W, -W], [a+W, b+W, 0]), ([-W, -W, d], [a+W, b+W, d+W]),
                   ([-W, -W, 0], [0, b+W, d]), ([a, -W, 0], [a+W, b+W, d]),
                   ([0, -W, 0], [a, 0, d]), ([0, b, 0], [a, b+W, d])):
        cs.AddBox(p1, p2, priority=10)
    x_src, z_src = mesh.GetLine('x', 2 + 7), mesh.GetLine('z', 2 + 6)
    CSX.AddExcitation('src', exc_type=0, exc_val=[0, 1, 0]).AddBox([x_src, 0, z_src], [x_src, b, z_src])
    CSX.AddProbe('et', p_type=2).AddPoint([0.6*a, b/2, 0.6*d])
    Sim_Path = os.path.join(tempfile.gettempdir(), 'SurfaceImpedance_' + name)
    FDTD.Run(Sim_Path, cleanup=True)

    data = np.loadtxt(os.path.join(Sim_Path, 'et'), comments='%')
    f_res, Q = ringdown(data[:, 0], data[:, 2], 10e9)

    k = 2*np.pi*f_res/C0
    A, B, D = a*unit, b*unit, d*unit
    Rs = np.real(zs_gradient(f_res, sigma_cav, rq))
    Qc = (k*A*D)**3*B*Z0/(2*np.pi**2*Rs)/(2*A**3*B + 2*B*D**3 + A**3*D + A*D**3)
    return f_res, Q, Qc


for name, rq in (('cavity_smooth', 0), ('cavity_rough', rq_cav)):
    f_res, Q, Qc = run_cavity(name, rq)
    err = Q/Qc - 1
    print(f'  {name}: f = {f_res/1e9:.4f} GHz, Q = {Q:.0f}, closed form {Qc:.0f}, error {err*100:+.1f} %')
    assert abs(err) < 0.02, f'FAIL [{name}]: Q = {Q:.0f}, expected {Qc:.0f} +/- 2 %'
    print(f'PASS [{name}]')


### 3. PEC without a max. frequency
def run_wall(name, wall):
    """ wall: 'metal' or 'body' (a rough ConductingSheet box) """
    FDTD = openEMS(NrTS=1000, EndCriteria=0)
    FDTD.SetStepExcite(0)   # no max. frequency
    FDTD.SetBoundaryCond(['PEC', 'PEC', 'PMC', 'PMC', 'PML_8', 'PML_8'])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', [0, 0.5, 1])
    mesh.AddLine('y', [0, 0.5, 1])
    mesh.AddLine('z', np.arange(0, 100.5, 0.5))
    CSX.AddExcitation('src', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, 20], [1, 1, 20])
    probes = ([0.5, 0.5, 70], [0.5, 0.5, 40])
    if wall == 'metal':
        prop = CSX.AddMetal('wall')
    else:
        prop = CSX.AddConductingSheet('wall', conductivity=5.8e7, roughness=1e-6)
    prop.AddBox([0, 0, 45], [1, 1, 47], priority=10)
    for i, p in enumerate(probes):
        CSX.AddProbe(f'et{i}', p_type=2).AddPoint(p)
    Sim_Path = os.path.join(tempfile.gettempdir(), 'SurfaceImpedance_' + name)
    FDTD.Run(Sim_Path, cleanup=True)
    return [np.loadtxt(os.path.join(Sim_Path, f'et{i}'), comments='%')[:, 1:] for i in range(len(probes))]


def deviation(res, ref):
    peak = max(np.max(np.abs(r)) for r in ref)
    return max(np.max(np.abs(r - m)) for r, m in zip(res, ref))/peak


err = deviation(run_wall('pec_no_fmax', 'body'), run_wall('pec_no_fmax_metal', 'metal'))
print(f'  pec_no_fmax: max. deviation from the Metal body {err:.1e} of the peak')
assert err < 1e-6, f'FAIL [pec_no_fmax]: the body deviates {err:.1e} from PEC'
print('PASS [pec_no_fmax]')


### 4. TM010 pillbox cavity on a cylindrical mesh
x01 = 2.405
R_cyl, d_cyl = 11.5, 10.0   # mm, TM010 near 10 GHz


def run_pillbox(name, rq, n_r=24, n_a=25, n_z=21, multi_grid=None):
    # 35 ns of ring-down, with the time step of the smallest cell, the arc at the axis
    dr, dz = R_cyl/(n_r - 1), d_cyl/(n_z - 1)
    dt = unit/C0/np.sqrt(dr**-2 + (dr*2*np.pi/(n_a - 1))**-2 + dz**-2)
    FDTD = openEMS(CoordSystem=1, NrTS=int(35e-9/dt), EndCriteria=0)
    if multi_grid:
        FDTD.SetMultiGrid(multi_grid)
    FDTD.SetGaussExcite(10e9, 3e9)
    FDTD.SetBoundaryCond(['PEC']*6)
    CSX = ContinuousStructure(CoordSystem=1)
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    W = wall
    mesh.AddLine('r', np.r_[np.linspace(0, R_cyl, n_r), R_cyl + W/2, R_cyl + W])
    mesh.AddLine('a', np.linspace(-np.pi, np.pi, n_a))
    mesh.AddLine('z', np.r_[-W, -W/2, np.linspace(0, d_cyl, n_z), d_cyl + W/2, d_cyl + W])
    cs = CSX.AddConductingSheet('wall', conductivity=sigma_cav, roughness=rq)
    for p1, p2 in (([0, -np.pi, -W], [R_cyl + W, np.pi, 0]), ([0, -np.pi, d_cyl], [R_cyl + W, np.pi, d_cyl + W]),
                   ([R_cyl, -np.pi, 0], [R_cyl + W, np.pi, d_cyl])):
        cs.AddBox(p1, p2, priority=10)
    CSX.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([3, 0, 0], [3, 0, d_cyl])
    CSX.AddProbe('et', p_type=2).AddPoint([2, np.pi/2, d_cyl/2])
    Sim_Path = os.path.join(tempfile.gettempdir(), 'SurfaceImpedance_' + name)
    FDTD.Run(Sim_Path, cleanup=True)

    data = np.loadtxt(os.path.join(Sim_Path, 'et'), comments='%')
    f_res, Q = ringdown(data[:, 0], data[:, 3], 10e9)
    Rs = np.real(zs_gradient(f_res, sigma_cav, rq))
    Qc = Z0*x01/(2*Rs*(1 + R_cyl/d_cyl))
    return f_res, Q, Qc


# the multi-grid halves the alpha lines inside R/2: the extension runs on each grid
for name, rq, kw in (('pillbox_smooth', 0, {}), ('pillbox_rough', rq_cav, {}),
                     ('pillbox_multigrid', 0, dict(n_a=49, multi_grid=[R_cyl/2]))):
    f_res, Q, Qc = run_pillbox(name, rq, **kw)
    err = Q/Qc - 1
    print(f'  {name}: f = {f_res/1e9:.4f} GHz, Q = {Q:.0f}, closed form {Qc:.0f}, error {err*100:+.1f} %')
    assert abs(err) < 0.02, f'FAIL [{name}]: Q = {Q:.0f}, expected {Qc:.0f} +/- 2 %'
    print(f'PASS [{name}]')


### 5. resistance of a thin wire
def run_wire(sigma_wire, r_wire, x_end):
    """ the impedance of the port at 0.1 and 0.3 GHz, sigma_wire None: PEC """
    FDTD = openEMS(NrTS=60000, EndCriteria=1e-6)
    FDTD.SetGaussExcite(0.55e9, 0.5e9)
    FDTD.SetBoundaryCond(['PEC']*6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', np.arange(-6, 13))
    mesh.AddLine('y', np.arange(-6, 7))
    mesh.AddLine('z', np.arange(0, 11))
    wire = CSX.AddMetal('wire', seamless=True) if sigma_wire is None else CSX.AddConductingSheet('wire', conductivity=sigma_wire)
    wire.AddCylinder([0.1, 0.1, 1], [x_end + 0.1, 0.1, 10], r_wire, priority=5)
    port = FDTD.AddLumpedPort(1, 50, [0, 0, 0], [0, 0, 1], 'z', excite=1)
    Sim_Path = os.path.join(tempfile.gettempdir(), 'SurfaceImpedance_wire')
    FDTD.Run(Sim_Path, cleanup=True)
    port.CalcPort(Sim_Path, np.array([1e8, 3e8]))
    return port.uf_tot/port.if_tot


sigma_wire, r_wire = 2e4, 0.12
for name, x_end in (('wire_straight', 0), ('wire_diagonal', 6)):
    R = np.real(run_wire(sigma_wire, r_wire, x_end) - run_wire(None, r_wire, x_end))
    R_ref = np.hypot(9, x_end)*unit/(sigma_wire*np.pi*(r_wire*unit)**2)
    print(f'  {name}: R = {R[0]:.2f}, {R[1]:.2f} Ohm, expected {R_ref:.2f} Ohm')
    assert np.max(np.abs(R/R_ref - 1)) < 0.02, f'FAIL [{name}]: R = {R} Ohm, expected {R_ref:.2f} Ohm +/- 2 %'
    print(f'PASS [{name}]')


### 6. a surface inside of a dispersive material
def run_filled(name, prop_type, pole, z_face):
    FDTD = openEMS(NrTS=20000, EndCriteria=0)
    FDTD.SetGaussExcite(6e9, 5e9)
    FDTD.SetBoundaryCond(['PEC', 'PEC', 'PMC', 'PMC', 'PEC', 'PEC'])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', [0, 1, 2])
    mesh.AddLine('y', [0, 1, 2])
    mesh.AddLine('z', np.arange(0, 25))
    filling = prop_type(CSX.GetParameterSet(), order=1, epsilon=2)
    filling.SetName('filling')
    filling.SetDispersiveMaterialProperty(0, **pole)
    CSX.AddProperty(filling)
    filling.AddBox([0, 0, 0], [2, 2, 24], priority=1)
    CSX.AddConductingSheet('end', conductivity=5.8e7).AddBox([0, 0, z_face], [2, 2, 24], priority=10)
    CSX.AddExcitation('src', exc_type=0, exc_val=[1, 0, 0]).AddBox([0, 0, 7], [2, 2, 7])
    CSX.AddProbe('et', p_type=2).AddPoint([1, 1, 12])
    Sim_Path = os.path.join(tempfile.gettempdir(), 'SurfaceImpedance_' + name)
    FDTD.Run(Sim_Path, cleanup=True)
    return [np.loadtxt(os.path.join(Sim_Path, 'et'), comments='%')[:, 1:]]


for name, prop_type, pole in (('filled_debye', CSPropDebyeMaterial, dict(eps_delta=4, eps_relax=2e-11)),
                              ('filled_lorentz', CSPropLorentzMaterial, dict(eps_plasma=6e9, eps_pole_freq=5e9))):
    err = deviation(run_filled(name, prop_type, pole, 20.2), run_filled(name, prop_type, pole, 20))
    print(f'  {name}: max. deviation from the body on the mesh line {err:.1e} of the peak')
    assert err < 1e-6, f'FAIL [{name}]: the body off the mesh line deviates {err:.1e} from that on the line'
    print(f'PASS [{name}]')


### 7. tilted and curved walls on a Cartesian mesh
A, B, D, R_sph = 13.0, 7.0, 11.0, 10.0   # mm
sigma_tilt = 1e6                         # Q ~ 850 of the box, 1660 of the sphere
u01 = 2.7437


def run_tilted(name, f0, half, cut, E_dir, res=0.5):
    """ the cavity that cut() takes out of a block of 2 half, with E along E_dir in its middle """
    dt = 0.99*res*unit/C0/np.sqrt(3)
    FDTD = openEMS(NrTS=int(25e-9/dt), EndCriteria=0)
    FDTD.SetGaussExcite(f0, f0/4)
    FDTD.SetBoundaryCond(['PEC']*6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    n = int(np.ceil(half/res))
    for ax in 'xyz':
        mesh.AddLine(ax, np.arange(-n, n + 1)*res)
    CSX.AddConductingSheet('block', conductivity=sigma_tilt).AddBox([-half - res]*3, [half + res]*3, priority=0)
    cut(CSX.AddMaterial('air'))
    CSX.AddExcitation('src', exc_type=0, exc_val=E_dir).AddBox([-1.4*res]*3, [1.4*res]*3)
    CSX.AddProbe('et', p_type=2).AddPoint([0, 0, 0])
    Sim_Path = os.path.join(tempfile.gettempdir(), 'SurfaceImpedance_' + name)
    FDTD.Run(Sim_Path, cleanup=True)
    data = np.loadtxt(os.path.join(Sim_Path, 'et'), comments='%')
    return ringdown(data[:, 0], data[:, 1:4] @ np.array(E_dir), f0)


def cut_box(air):
    box = air.AddBox([-A/2, -B/2, -D/2], [A/2, B/2, D/2], priority=10)
    for ax, angle in zip('zyx', (30, 20, 10)):
        box.AddTransform('RotateAxis', ax, angle)


def cut_sphere(air):
    air.AddSphere([0, 0, 0], R_sph, priority=10)


# the y-axis of the box, turned in the same way
cz, sz, cy, sy, cx, sx = [fn(np.radians(angle)) for angle in (30, 20, 10) for fn in (np.cos, np.sin)]
E_box = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]]) @ np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]]) @ np.array([-sz, cz, 0])

k = np.pi*np.hypot(1/A, 1/D)/unit
f_res, Q = run_tilted('cavity_tilted', k*C0/(2*np.pi), 9.5, cut_box, list(E_box))
am, bm, dm = A*unit, B*unit, D*unit
Qc = (k*am*dm)**3*bm*Z0/(2*np.pi**2*np.real(zs_gradient(f_res, sigma_tilt, 0)))/(2*am**3*bm + 2*bm*dm**3 + am**3*dm + am*dm**3)
results = [('cavity_tilted', f_res, Q, Qc)]
f_res, Q = run_tilted('cavity_sphere', u01*C0/(2*np.pi*R_sph*unit), 11, cut_sphere, [0, 0, 1])
results.append(('cavity_sphere', f_res, Q, Z0/(2*np.real(zs_gradient(f_res, sigma_tilt, 0)))*(u01 - 2/u01)))
for name, f_res, Q, Qc in results:
    print(f'  {name}: f = {f_res/1e9:.4f} GHz, Q = {Q:.0f}, closed form {Qc:.0f}, error {(Q/Qc - 1)*100:+.1f} %')
    assert abs(Q/Qc - 1) < 0.04, f'FAIL [{name}]: Q = {Q:.0f}, expected {Qc:.0f} +/- 4 %'
    print(f'PASS [{name}]')

print('PASS')
