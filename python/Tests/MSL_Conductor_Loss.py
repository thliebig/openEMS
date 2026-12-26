# -*- coding: utf-8 -*-
"""
 Microstrip conductor loss test -- ConductingSheet bodies and sheets

 A 50 Ohm microstrip line on a lossless substrate (er 3.66, h 508 um, w 1.1 mm,
 35 um copper), so all of its attenuation is conductor loss. The attenuation
 constant alpha is measured between two planes 8 mm apart: with the voltage V and
 current I at both planes,

     cosh(gamma L) = (V1 I1 + V2 I2) / (V1 I2 + V2 I1)

 which holds for any termination and any scaling of V and I, so neither the
 lumped ports at the ends nor the probe definitions enter. Five cases:

 1. PEC strip and ground: alpha must vanish, which shows that the measurement
    sees nothing but the line. The side and top walls are PMC and close to the
    line (2.5 mm), so no box mode propagates below 10 GHz; PML side walls, or a
    larger box, give an apparent alpha as large as the copper loss.

 2. Strip and ground as ConductingSheet bodies (3D boxes, all faces on mesh
    lines), the strip thickness in one cell (the usual model of a thin trace)
    and in two cells (half the timestep), against Wheeler's incremental
    inductance rule

        alpha_c = Rs / (2 eta0 Z0) * dZ0_air/dn

    with dZ0_air/dn the change of the air-filled line impedance as all
    conductor surfaces recede (strip narrower and thinner, ground lower), and
    Z0 from Hammerstad and Jensen.
    H. A. Wheeler, "Formulas for the skin effect", Proc. IRE 30 (1942) 412-424
    E. Hammerstad, O. Jensen, "Accurate models for microstrip computer-aided
    design", IEEE MTT-S Int. Microwave Symp. Digest (1980) 407-409

 3. Strip and ground as 2D ConductingSheets with the Thickness of the copper
    (the sheet model), against the same closed form. The strip ends a third of
    a cell beyond the last mesh line on the metal.

 4. The bodies of 2. with a Roughness of 1 um rms, as standard ED copper,
    against the smooth bodies on the same mesh, which leaves out the closed
    form and the mesh. To first order the loss scales with the real part of the
    surface impedance, alpha_rough / alpha_body = Re(Zs) / Rs, with Zs of the
    gradient model from its 1D solution (as in Surface_Impedance.py), 1.5 at
    2 GHz to 2.4 at 10 GHz. But the reactance of the rough surface is four
    times its resistance, not equal to it as for a smooth one, and takes
    current off the strip edges: the loss stays 5 to 7 % below that ratio. The
    reference is therefore the series impedance of the cross-section with Zs
    on its conductors, solved on the transverse mesh of the run (alpha_ratio).

 5. The rough strip and ground as 2D sheets with the Thickness of the copper,
    their edges on mesh lines, against rough_1. A flat strip has no side walls,
    which carry part of the current, and its loss is 3 to 5 % lower. The same
    drawn as a box of 10 um on one mesh plane: the Thickness of the property
    counts, not the drawn one, and both must be equal.

 The PEC residual must be below 2 % of alpha_c. All other cases allow 5 %
 relative error across 2 .. 10 GHz, a rough flat strip 10 %.

 The closed form agrees with a 2D quasi-static solution of the open line within
 1 % in Z0 and alpha; the PMC box raises alpha by 1.7 %. With edge cells of
 50/25/12.5 um the bodies (two cells) give 1.00-1.03/0.99-1.01/0.97-1.00 of
 alpha_c. A 2D sheet has no thickness, its edge current is more singular, and
 its loss grows with every refinement of the edge cells, by about 6 % per step.

 Tested with
  - python 3.14
  - openEMS v0.37+

 (c) 2026 Thorsten Liebig <thorsten.liebig@gmx.de>

"""

import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import Z0 as eta0, MUE0
from openEMS.utilities import DFT_time2freq
from _surface_impedance import zs_gradient

unit = 1e-6   # drawing unit: um
W, h, t = 1100, 508, 35
eps_r, sigma = 3.66, 5.8e7
rq     = 1e-6           # roughness (rms) of case 4
L      = 8000           # distance of the two measurement planes, beta L < pi up to 10 GHz
y_port = L/2 + 8000     # the lumped ports, 8 mm outside the planes
wall   = 2500           # PMC side and top walls, distance from the strip
d_edge = 25             # mesh at the strip edges
dy     = 200            # mesh along the line
f0, fc = 5.5e9, 4.5e9
freq   = np.linspace(2e9, 10e9, 17)


### closed form: Hammerstad-Jensen Z0, Wheeler's incremental inductance rule
def z0_air(u):
    f = 6 + (2*np.pi - 6)*np.exp(-(30.666/u)**0.7528)
    return eta0/(2*np.pi)*np.log(f/u + np.sqrt(1 + (2/u)**2))

def du_t(u, tn):
    """ width correction for the thickness tn = t/h """
    return tn/np.pi*np.log(1 + 4*np.e/(tn/np.tanh(np.sqrt(6.517*u))**2))

def eps_eff(u, er):
    a = 1 + np.log((u**4 + (u/52)**2)/(u**4 + 0.432))/49 + np.log(1 + (u/18.1)**3)/18.7
    b = 0.564*((er - 0.9)/(er + 3))**0.053
    return (er + 1)/2 + (er - 1)/2*(1 + 10/u)**(-a*b)

def Z0_line(w, h, t, er):
    u = w/h
    ur = u + 0.5*(1 + 1/np.cosh(np.sqrt(er - 1)))*du_t(u, t/h)
    return z0_air(ur)/np.sqrt(eps_eff(ur, er))

def alpha_c(f, w, h, t, er, sigma):
    Za = lambda w, h, t: z0_air(w/h + du_t(w/h, t/h))
    d = 1e-4*h
    dZdn = (-2*(Za(w + d, h, t) - Za(w - d, h, t)) - 2*(Za(w, h, t + d) - Za(w, h, t - d))
            + 2*(Za(w, h + d, t) - Za(w, h - d, t)))/(2*d)
    Rs = np.sqrt(np.pi*f*MUE0/sigma)
    return Rs/(2*eta0*Z0_line(w, h, t, er))*dZdn

alpha_ref = alpha_c(freq, W*unit, h*unit, t*unit, eps_r, sigma)


def alpha_ratio(x, z, zs_a, zs_b):
    """ alpha of the line with the surface impedance zs_a over that with zs_b (per frequency), on
        the transverse mesh x, z (um). psi = j w A / E0 obeys the discrete Laplace equation with
        the PMC walls as natural boundaries; a conductor node is tied to its conductor through
        the width of the surface it holds over lc = Zs / (j w mu0), and the strip is driven by 1.
        Z' = Zs / sum(width (1 - psi)) and alpha ~ Re(sqrt(j Z')). The metal holds no field. """
    nx, nz = len(x), len(z)
    idx = np.arange(nx*nz).reshape(nx, nz)
    xc, zc = np.meshgrid((x[1:] + x[:-1])/2, (z[1:] + z[:-1])/2, indexing='ij')
    dx, dz = np.meshgrid(np.diff(x), np.diff(z), indexing='ij')
    air = (zc > 0) & ~((np.abs(xc) < W/2) & (zc > h) & (zc < h + t))
    K = np.zeros((nx*nz, nx*nz))
    i, j = np.nonzero(air)
    gx, gz = (dz/(2*dx))[air], (dx/(2*dz))[air]
    for n1, n2, g in ((idx[i, j], idx[i+1, j], gx), (idx[i, j+1], idx[i+1, j+1], gx),
                      (idx[i, j], idx[i, j+1], gz), (idx[i+1, j], idx[i+1, j+1], gz)):
        np.add.at(K, (n1, n1), g)
        np.add.at(K, (n2, n2), g)
        np.add.at(K, (n1, n2), -g)
        np.add.at(K, (n2, n1), -g)

    # the surface each node holds: half cells backwards and forwards
    bx, fx = np.r_[0, np.diff(x)/2], np.r_[np.diff(x)/2, 0]
    bz, fz = np.r_[0, np.diff(z)/2], np.r_[np.diff(z)/2, 0]
    k0, kh, kt = (np.argmin(np.abs(z - v)) for v in (0, h, h + t))
    strip, ground = np.zeros((nx, nz)), np.zeros((nx, nz))
    tol = 1e-6
    on = np.abs(x) < W/2 + tol
    wx = bx*(x > -W/2 + tol) + fx*(x < W/2 - tol)
    strip[on, kh] += wx[on]
    strip[on, kt] += wx[on]
    on = (z > h - tol) & (z < h + t + tol)
    wz = bz*(z > h + tol) + fz*(z < h + t - tol)
    for n in (np.argmin(np.abs(x + W/2)), np.argmin(np.abs(x - W/2))):
        strip[n, on] += wz[on]
    ground[:, k0] = bx + fx
    strip, ground = strip.ravel(), ground.ravel()
    free = np.diag(K) > 0

    def z_series(f, zs):
        lc = zs/(2j*np.pi*f*MUE0)/unit
        A = K + np.diag((strip + ground)/lc)
        psi = np.linalg.solve(A[np.ix_(free, free)], (strip/lc)[free])
        return zs/np.sum(strip[free]*(1 - psi))
    return np.array([np.real(np.sqrt(1j*z_series(f, za)))/np.real(np.sqrt(1j*z_series(f, zb)))
                     for f, za, zb in zip(freq, zs_a, zs_b)])


### the line
lines = {}   # name: (gamma, Z) of each run, for the plots
grids = {}   # name: the transverse mesh lines x, z of each run

def run_line(name, conductor, cells=1):
    """ conductor: 'pec', 'body' (ConductingSheet boxes), 'rough' (the same with a Roughness)
        or 'sheet' (2D ConductingSheets), 'rough_flat' (the same with a Roughness),
        'rough_thin' (drawn with a thickness of 10 um);
        cells: mesh cells across the strip thickness; returns alpha """
    FDTD = openEMS(EndCriteria=1e-5)
    FDTD.SetGaussExcite(f0, fc)
    FDTD.SetBoundaryCond(['PMC', 'PMC', 'PML_8', 'PML_8', 'PEC', 'PMC'])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)

    x_max = W/2 + wall
    y_max = y_port + 3000
    if conductor == 'sheet':
        # Thirds rule with graded cells on the inside of the strip.
        edge = W/2 + np.array([-d_edge/3, 2*d_edge/3])
        mesh.AddLine('x', np.r_[-x_max, -edge, 0, edge, x_max])
    else:
        mesh.AddLine('x', [-x_max, -W/2 - d_edge, -W/2, -W/2 + d_edge, 0, W/2 - d_edge, W/2, W/2 + d_edge, x_max])
    mesh.SmoothMeshLines('x', 400, 1.3)
    mesh.AddLine('y', np.arange(-y_max, y_max + dy/2, dy))
    mesh.AddLine('z', [-100, 0, h - d_edge, h + t + d_edge, h + t + wall])
    if conductor not in ('rough_flat', 'rough_thin'):
        mesh.AddLine('z', np.linspace(h, h + t, cells + 1))
    mesh.AddLine('z', np.linspace(0, h, 9))
    mesh.SmoothMeshLines('z', 400, 1.3)
    grids[name] = (np.array(mesh.GetLines('x')), np.array(mesh.GetLines('z')))

    sub = CSX.AddMaterial('substrate', epsilon=eps_r)
    sub.AddBox([-x_max, -y_max, 0], [x_max, y_max, h], priority=1)

    if conductor == 'pec':
        cu = CSX.AddMetal('copper')
    else:
        cu = CSX.AddConductingSheet('copper', conductivity=sigma, thickness=t*unit,
                                    roughness=rq if conductor.startswith('rough') else 0)
    if conductor in ('sheet', 'rough_flat', 'rough_thin'):
        d = 10 if conductor == 'rough_thin' else 0
        cu.AddBox([-W/2, -y_port, h], [W/2, y_port, h + d], priority=10)
        cu.AddBox([-x_max, -y_max, -d], [x_max, y_max, 0], priority=10)
    else:
        cu.AddBox([-W/2, -y_port, h], [W/2, y_port, h + t], priority=10)
        cu.AddBox([-x_max, -y_max, -100], [x_max, y_max, 0], priority=10)

    FDTD.AddLumpedPort(1, 50, [-W/2, -y_port, 0], [W/2, -y_port, h], 'z', excite=1.0)
    FDTD.AddLumpedPort(2, 50, [-W/2,  y_port, 0], [W/2,  y_port, h], 'z')

    # voltage on the mesh line of each plane, the current half a cell on either side of it
    for k, yp in enumerate([-L/2, L/2]):
        CSX.AddProbe(f'u{k}', p_type=0).AddBox([0, yp, 0], [0, yp, h])
        for s, yc in enumerate([yp - dy/2, yp + dy/2]):
            CSX.AddProbe(f'i{k}{s}', p_type=1, norm_dir=1).AddBox([-W/2 - 150, yc, h - 100], [W/2 + 150, yc, h + t + 150])

    Sim_Path = os.path.join(tempfile.gettempdir(), 'MSL_Conductor_Loss_' + name)
    FDTD.Run(Sim_Path, cleanup=True, exact_endcriteria=True)

    def probe(fn):
        d = np.loadtxt(os.path.join(Sim_Path, fn), comments='%')
        return DFT_time2freq(d[:, 0], d[:, 1], freq)
    V = [probe('u0'), probe('u1')]
    I = [0.5*(probe('i00') + probe('i01')), 0.5*(probe('i10') + probe('i11'))]
    A = (V[0]*I[0] + V[1]*I[1])/(V[0]*I[1] + V[1]*I[0])   # cosh(gamma L)
    gamma = np.arccosh(A)/(L*unit)
    # the line impedance from the other two chain parameters: Z^2 = B/C
    Z = np.sqrt((V[0] - A*V[1])/I[1]/((I[0] - A*I[1])/V[1]))
    lines[name] = (gamma, Z*np.sign(np.real(Z)))
    return np.real(gamma)


failed = []
def check(name, ok, msg):
    """ print the verdict of one case; the test fails after the plots """
    print(f'PASS [{name}]' if ok else f'FAIL [{name}]: {msg}')
    if not ok:
        failed.append(name)


print(f'  closed form: Z0 {Z0_line(W, h, t, eps_r):.1f} Ohm, alpha_c {alpha_ref[0]:.3f} .. {alpha_ref[-1]:.3f} Np/m (2 .. 10 GHz)')

### 1. PEC: no attenuation
alpha = {}
alpha['pec'] = run_line('pec', 'pec')
err = np.max(np.abs(alpha['pec'])/alpha_ref)
print(f'  pec: max. |alpha| {err*100:.2f} % of alpha_c')
check('pec', err < 0.02, f'|alpha| up to {err*100:.2f} % of alpha_c, expected < 2 %')

### 2. ConductingSheet bodies, the strip thickness in one and in two cells
for n in (1, 2):
    name = f'body_{n}'
    alpha[name] = run_line(name, 'body', n)
    ratio = alpha[name]/alpha_ref
    print(f'  {name}: alpha / alpha_c = {np.min(ratio):.3f} .. {np.max(ratio):.3f}')
    check(name, np.max(np.abs(ratio - 1)) < 0.05, f'alpha / alpha_c = {np.min(ratio):.3f} .. {np.max(ratio):.3f}, expected 1 +/- 5 %')

### 3. 2D ConductingSheets
alpha['sheet'] = run_line('sheet', 'sheet')
ratio = alpha['sheet']/alpha_ref
print(f'  sheet: alpha / alpha_c = {np.min(ratio):.3f} .. {np.max(ratio):.3f}')
check('sheet', np.max(np.abs(ratio - 1)) < 0.05, f'alpha / alpha_c = {np.min(ratio):.3f} .. {np.max(ratio):.3f}, expected 1 +/- 5 %')

### 4. rough bodies, against the smooth ones on the same mesh
zs_rough = np.array([zs_gradient(f, sigma, rq) for f in freq])
zs_smooth = np.array([zs_gradient(f, sigma, 0) for f in freq])
K = np.real(zs_rough)/np.real(zs_smooth)
print(f'  Re(Zs)/Rs = {np.min(K):.3f} .. {np.max(K):.3f}')
expect = {}
for name, cells, smooth in (('rough_1', 1, 'body_1'), ('rough_2', 2, 'body_2')):
    alpha[name] = run_line(name, 'rough', cells)
    expect[name] = alpha_ratio(*grids[name], zs_rough, zs_smooth)
    ratio = alpha[name]/alpha[smooth]/expect[name]
    print(f'  {name}: alpha / alpha_{smooth} = {np.min(alpha[name]/alpha[smooth]):.3f} .. {np.max(alpha[name]/alpha[smooth]):.3f}, '
          f'expected {np.min(expect[name]):.3f} .. {np.max(expect[name]):.3f} ({np.min(expect[name]/K):.3f} .. {np.max(expect[name]/K):.3f} of Re(Zs)/Rs), '
          f'ratio {np.min(ratio):.3f} .. {np.max(ratio):.3f}')
    check(name, np.max(np.abs(ratio - 1)) < 0.05, f'the roughness scales alpha by {np.min(ratio):.3f} .. {np.max(ratio):.3f} of the expected factor, expected 1 +/- 5 %')

### 5. rough flat strips, against the rough body
for name in ('rough_flat', 'rough_thin'):
    alpha[name] = run_line(name, name)
ratio = alpha['rough_flat']/alpha['rough_1']
print(f'  rough_flat: alpha / alpha_rough_1 = {np.min(ratio):.3f} .. {np.max(ratio):.3f}')
check('rough_flat', np.max(np.abs(ratio - 1)) < 0.1, f'alpha / alpha_rough_1 = {np.min(ratio):.3f} .. {np.max(ratio):.3f}, expected 1 +/- 10 %')
err = np.max(np.abs(alpha['rough_thin']/alpha['rough_flat'] - 1))
print(f'  rough_thin: {err*100:.2g} % off rough_flat')
check('rough_thin', err < 1e-3, f'alpha is {err*100:.2g} % off the flat strip, expected the same')

if 0:
    import matplotlib.pyplot as plt
    from openEMS.physical_constants import C0
    # closed-form eps_eff and Z0 (Hammerstad-Jensen, with the thickness), quasi-static
    u = W/h
    u1 = u + du_t(u, t/h)
    ur = u + 0.5*(1 + 1/np.cosh(np.sqrt(eps_r - 1)))*du_t(u, t/h)
    ee_ref = eps_eff(ur, eps_r)*(z0_air(u1)/z0_air(ur))**2
    fG = freq/1e9
    style = {'pec': 'x', 'body_1': 'o', 'body_2': 'D', 'sheet': 's', 'rough_1': '^', 'rough_2': '<', 'rough_flat': 'v', 'rough_thin': '1'}
    color = {'pec': 'C0', 'body_1': 'C1', 'body_2': 'C5', 'sheet': 'C2', 'rough_1': 'C3', 'rough_2': 'C6', 'rough_flat': 'C7', 'rough_thin': 'C8'}
    label = {'pec': 'PEC', 'body_1': 'body, 1 cell', 'body_2': 'body, 2 cells', 'sheet': '2D sheet, legacy model',
             'rough_1': 'body, Roughness 1 um, 1 cell', 'rough_2': 'body, Roughness 1 um, 2 cells',
             'rough_flat': '2D sheet, Roughness 1 um', 'rough_thin': 'box of 10 um, Roughness 1 um'}
    expect['rough_flat'] = expect['rough_thin'] = expect['rough_1']
    expect = {name: alpha_ref*expect[name] if name in expect else alpha_ref for name in lines}
    fig, ax = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    ax[0, 0].plot(fG, alpha_ref*8.686, 'k-', label='closed form')
    ax[0, 0].plot(fG, alpha_ref*K*8.686, 'k--', label='closed form x Re(Zs)/Rs')
    ax[0, 1].axhline(1, color='k')
    ax[0, 1].set_ylim(0.8, 1.1)
    # beta and Z: the closed form is the open line; the PMC box raises both, a 2D
    # quasi-static solution of the line in this box gives eps_eff 2.895 and Z0 50.35 Ohm
    ax[1, 0].axhline(np.sqrt(ee_ref), color='k', label='closed form, open line')
    ax[1, 0].axhline(np.sqrt(2.895), color='k', ls='--', label='quasi-static, in the box')
    ax[1, 1].axhline(Z0_line(W, h, t, eps_r), color='k', label='closed form, open line')
    ax[1, 1].axhline(50.35, color='k', ls='--', label='quasi-static, in the box')
    for name, (gamma, Z) in lines.items():
        ax[0, 0].plot(fG, np.real(gamma)*8.686, style[name], color=color[name], label=label[name])
        if name != 'pec':   # zero, see the left panel
            ax[0, 1].plot(fG, np.real(gamma)/expect[name], style[name], color=color[name], label=label[name])
        ax[1, 0].plot(fG, np.abs(np.imag(gamma))/(2*np.pi*freq/C0), style[name], color=color[name], label=label[name])   # beta L < pi
        ax[1, 1].plot(fG, np.real(Z), style[name], color=color[name], label=label[name])
    ax[0, 0].set_ylabel('alpha (dB/m)')
    ax[0, 1].set_ylabel('alpha / closed form (rough: x expected factor)')
    ax[1, 0].set_ylabel('beta / beta0 = sqrt(eps_eff)')
    ax[1, 1].set_ylabel('Re(Z) (Ohm)')
    for a in ax.flat:
        a.grid()
        a.legend()
    for a in ax[1]:
        a.set_xlabel('frequency (GHz)')
    fig.tight_layout()
    plt.show()

assert not failed, 'FAIL: ' + ', '.join(failed)
