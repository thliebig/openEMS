# -*- coding: utf-8 -*-
"""
 Microstrip conductor loss test -- ConductingSheet bodies and sheets

 A 50 Ohm microstrip line on a lossless substrate (er 3.66, h 508 um, w 1.1 mm,
 35 um copper), so all of its attenuation is conductor loss. The attenuation
 constant alpha is measured between two planes 8 mm apart: with the voltage V and
 current I at both planes,

     cosh(gamma L) = (V1 I1 + V2 I2) / (V1 I2 + V2 I1)

 which holds for any termination and any scaling of V and I, so neither the
 lumped ports at the ends nor the probe definitions enter. Six cases:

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

 4. The bodies of 2. with a Roughness of 1 um rms, as standard ED copper. All
    surfaces have the same surface impedance, so the loss scales with its real
    part: alpha_rough / alpha_body = Re(Zs) / Rs on the same mesh, with Zs of
    the gradient model from its 1D solution (as in Surface_Impedance.py), 1.5 at
    2 GHz to 2.4 at 10 GHz. The ratio leaves out the closed form and the mesh.

 5. The 2D sheets of 3. with the same Roughness, which takes them from the sheet
    model to the surface impedance: alpha_rough_sheet / alpha_sheet = Re(Zs) / Rs.

 6. With just 1 nm rms roughness the surface impedance should give the same
    attenuation as the smooth sheet model, including at the strip borders.

 The PEC residual must be below 2 % of alpha_c. All other cases allow 5 %
 relative error across 2 .. 10 GHz.

 The closed form agrees with a 2D quasi-static solution of the open line within
 1 % in Z0 and alpha; the PMC box raises alpha by 1.7 %. With edge cells of
 50/25/12.5 um the bodies (two cells) give 1.00-1.03/0.99-1.01/0.97-1.00 of
 alpha_c. A 2D sheet has no thickness, its edge current is more singular, and
 its loss grows with every refinement of the edge cells, by about 6 % per step.

 Tested with
  - python 3.14
  - openEMS v0.0.37+

 (c) 2026 Thorsten Liebig <thorsten.liebig@gmx.de>

"""

import os, tempfile
import numpy as np
from math import erf

from CSXCAD  import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import Z0 as eta0, MUE0
from openEMS.utilities import DFT_time2freq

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


def zs_gradient(f, sigma, rq):
    """ surface impedance of the gradient roughness model (mean plane reference),
        integrating Y' = j w mu0 Y^2 - sigma(x) out of the metal """
    w = 2*np.pi*f
    g = np.sqrt(1j*w*MUE0*sigma)
    if rq <= 0:
        return g/sigma
    delta = np.sqrt(2/(w*MUE0*sigma))
    x0, x = -6*rq, 6*rq
    n = int(np.ceil((x - x0)/(min(rq, delta)/40)))
    h = (x - x0)/n
    Y = sigma/g
    s = lambda x: sigma*0.5*(1 + erf(x/rq/np.sqrt(2)))
    fy = lambda x, Y: 1j*w*MUE0*Y*Y - s(x)
    for _ in range(n):
        k1 = fy(x, Y); k2 = fy(x - h/2, Y - h/2*k1); k3 = fy(x - h/2, Y - h/2*k2); k4 = fy(x - h, Y - h*k3)
        Y -= h/6*(k1 + 2*k2 + 2*k3 + k4)
        x -= h
    return 1/Y - 1j*w*MUE0*abs(x0)


### the line
lines = {}   # name: (gamma, Z) of each run, for the plots

def run_line(name, conductor, cells=1, roughness=rq):
    """ conductor: 'pec', 'body' (ConductingSheet boxes), 'rough' (the same with a Roughness),
        'sheet' (2D ConductingSheets) or 'rough_sheet' (the same with a Roughness);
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
    if conductor in ('sheet', 'rough_sheet'):
        # Thirds rule with graded cells on the inside of the strip.
        edge = W/2 + np.array([-d_edge/3, 2*d_edge/3])
        mesh.AddLine('x', np.r_[-x_max, -edge, 0, edge, x_max])
    else:
        mesh.AddLine('x', [-x_max, -W/2 - d_edge, -W/2, -W/2 + d_edge, 0, W/2 - d_edge, W/2, W/2 + d_edge, x_max])
    mesh.SmoothMeshLines('x', 400, 1.3)
    mesh.AddLine('y', np.arange(-y_max, y_max + dy/2, dy))
    mesh.AddLine('z', [-100, 0, h - d_edge, h + t + d_edge, h + t + wall])
    mesh.AddLine('z', np.linspace(h, h + t, cells + 1))
    mesh.AddLine('z', np.linspace(0, h, 9))
    mesh.SmoothMeshLines('z', 400, 1.3)

    sub = CSX.AddMaterial('substrate', epsilon=eps_r)
    sub.AddBox([-x_max, -y_max, 0], [x_max, y_max, h], priority=1)

    if conductor == 'pec':
        cu = CSX.AddMetal('copper')
    else:
        cu = CSX.AddConductingSheet('copper', conductivity=sigma, thickness=t*unit,
                                    roughness=roughness if conductor in ('rough', 'rough_sheet') else 0)
    if conductor in ('sheet', 'rough_sheet'):
        cu.AddBox([-W/2, -y_port, h], [W/2, y_port, h], priority=10)
        cu.AddBox([-x_max, -y_max, 0], [x_max, y_max, 0], priority=10)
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

### 4. rough bodies, against the smooth ones on the same mesh; 5. rough 2D sheets
K = np.array([np.real(zs_gradient(f, sigma, rq)) for f in freq])/np.sqrt(np.pi*freq*MUE0/sigma)
print(f'  Re(Zs)/Rs = {np.min(K):.3f} .. {np.max(K):.3f}')
for name, conductor, cells, smooth in (('rough_1', 'rough', 1, 'body_1'), ('rough_2', 'rough', 2, 'body_2'),
                                       ('rough_sheet', 'rough_sheet', 1, 'sheet')):
    alpha[name] = run_line(name, conductor, cells)
    ratio = alpha[name]/alpha[smooth]/K
    print(f'  {name}: alpha / alpha_{smooth} = {np.min(alpha[name]/alpha[smooth]):.3f} .. {np.max(alpha[name]/alpha[smooth]):.3f}, '
          f'ratio to Re(Zs)/Rs {np.min(ratio):.3f} .. {np.max(ratio):.3f}')
    check(name, np.max(np.abs(ratio - 1)) < 0.05, f'the roughness scales alpha by {np.min(ratio):.3f} .. {np.max(ratio):.3f} of Re(Zs)/Rs, expected 1 +/- 5 %')

### 6. Switch sheet models without appreciably changing the surface resistance.
ratio = run_line('near_smooth', 'rough_sheet', roughness=1e-9)/alpha['sheet']
print(f'  near_smooth: alpha / alpha_sheet = {np.min(ratio):.3f} .. {np.max(ratio):.3f}')
check('near_smooth', np.max(np.abs(ratio - 1)) < 0.05,
      f'alpha / alpha_sheet = {np.min(ratio):.3f} .. {np.max(ratio):.3f}, expected 1 +/- 5 %')

if 0:
    import matplotlib.pyplot as plt
    from openEMS.physical_constants import C0
    # closed-form eps_eff and Z0 (Hammerstad-Jensen, with the thickness), quasi-static
    u = W/h
    u1 = u + du_t(u, t/h)
    ur = u + 0.5*(1 + 1/np.cosh(np.sqrt(eps_r - 1)))*du_t(u, t/h)
    ee_ref = eps_eff(ur, eps_r)*(z0_air(u1)/z0_air(ur))**2
    fG = freq/1e9
    style = {'pec': 'x', 'body_1': 'o', 'body_2': 'D', 'sheet': 's', 'rough_1': '^', 'rough_2': '<', 'rough_sheet': 'v', 'near_smooth': '+'}
    color = {'pec': 'C0', 'body_1': 'C1', 'body_2': 'C5', 'sheet': 'C2', 'rough_1': 'C3', 'rough_2': 'C6', 'rough_sheet': 'C4', 'near_smooth': 'C7'}
    label = {'pec': 'PEC', 'body_1': 'body, 1 cell', 'body_2': 'body, 2 cells', 'sheet': '2D sheet, legacy model',
             'rough_1': 'body, Roughness 1 um, 1 cell', 'rough_2': 'body, Roughness 1 um, 2 cells',
             'rough_sheet': '2D sheet, Roughness 1 um', 'near_smooth': '2D sheet, Roughness 1 nm'}
    expect = {name: alpha_ref*K if name.startswith('rough') else alpha_ref for name in lines}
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
    ax[0, 1].set_ylabel('alpha / closed form (rough: x Re(Zs)/Rs)')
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
