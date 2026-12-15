# -*- coding: utf-8 -*-
"""
 Surface impedance test -- a parallel-plate line, without edges

 A TEM line between a copper plate (a ConductingSheet body) and a PEC plate,
 gap g = 100 um, with PMC side walls, so the current is uniform across the
 plate and the line has no edges. Per unit length and width w its series
 impedance is j w mu0 g / w + Zs / w and its shunt admittance j w eps0 w / g, so

     gamma = j k sqrt(1 + Zs / (j w mu0 g))

 for k g << 1, with Zs the surface impedance of the plate in the plane of its
 drawn surface. Both parts of Zs enter: Re(Zs) the attenuation alpha, Im(Zs)
 the phase constant beta, which is the only test here of the surface
 reactance. gamma is measured as in MSL_Conductor_Loss.py, from V and I at two
 planes 8 mm apart, cosh(gamma L) = (V1 I1 + V2 I2) / (V1 I2 + V2 I1). beta is
 taken relative to a PEC run on the same mesh, which removes the numerical
 dispersion.

 Three cases:
 1. PEC plate: alpha vanishes.
 2. Smooth copper: Zs = (1 + j) Rs.
 3. Copper with a Roughness of 1 um rms: Zs of the gradient model in the mean
    plane, from its 1D solution (as in Surface_Impedance.py); its reactance is
    negative above about 2.2 GHz.
    G. Gold, K. Helmreich, "A Physical Surface Roughness Model and Its
    Applications", IEEE TMTT 65 (2017) 3720-3732

 Pass criteria (2 .. 10 GHz)
   1: |alpha_PEC| < 1 % of alpha of smooth copper
   2, 3: |alpha / alpha_cf - 1| < 3 %,
         |beta / beta_PEC - beta_cf / k| < 1e-3, the expected shift of beta is
         +1.6e-3 .. +3.7e-3 (smooth) and -3.8e-3 .. +0.6e-3 (rough)

 Tested with
  - python 3.12
  - openEMS v0.0.37+

"""

import os, tempfile
import numpy as np
from math import erf

from CSXCAD  import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import MUE0, C0
from openEMS.utilities import DFT_time2freq

unit = 1e-6   # drawing unit: um
w, g, t = 100, 100, 50     # plate width (between the PMC walls), gap, copper thickness
dz, dy = 10, 200
L      = 8000              # distance of the two measurement planes
y_max  = 9000
sigma  = 5.8e7
rq     = 1e-6
f0, fc = 5.5e9, 4.5e9
freq   = np.linspace(2e9, 10e9, 17)


def zs_gradient(f, sigma, rq):
    """ surface impedance of the gradient roughness model (mean plane reference),
        integrating Y' = j w mu0 Y^2 - sigma(x) out of the metal """
    om = 2*np.pi*f
    gm = np.sqrt(1j*om*MUE0*sigma)
    if rq <= 0:
        return gm/sigma
    delta = np.sqrt(2/(om*MUE0*sigma))
    x0, x = -6*rq, 6*rq
    n = int(np.ceil((x - x0)/(min(rq, delta)/40)))
    h = (x - x0)/n
    Y = sigma/gm
    s = lambda x: sigma*0.5*(1 + erf(x/rq/np.sqrt(2)))
    fy = lambda x, Y: 1j*om*MUE0*Y*Y - s(x)
    for _ in range(n):
        k1 = fy(x, Y); k2 = fy(x - h/2, Y - h/2*k1); k3 = fy(x - h/2, Y - h/2*k2); k4 = fy(x - h, Y - h*k3)
        Y -= h/6*(k1 + 2*k2 + 2*k3 + k4)
        x -= h
    return 1/Y - 1j*om*MUE0*abs(x0)


def gamma_cf(Zs):
    """ gamma of the line with the surface impedance Zs on one plate """
    om = 2*np.pi*freq
    return 1j*om/C0*np.sqrt(1 + Zs/(1j*om*MUE0*g*unit))


def run_line(name, conductor):
    """ conductor: 'pec', 'smooth' or 'rough'; returns gamma """
    FDTD = openEMS(NrTS=300000, EndCriteria=1e-9)   # at most 10 ns: the slowest fit branches decay slowly
    FDTD.SetGaussExcite(f0, fc)
    FDTD.SetBoundaryCond(['PMC', 'PMC', 'PML_8', 'PML_8', 'PEC', 'PEC'])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', [0, w/2, w])
    mesh.AddLine('y', np.arange(-y_max, y_max + dy/2, dy))
    mesh.AddLine('z', np.arange(-t, g + dz/2, dz))

    if conductor == 'pec':
        cu = CSX.AddMetal('copper')
    else:
        cu = CSX.AddConductingSheet('copper', conductivity=sigma, roughness=rq if conductor == 'rough' else 0)
    cu.AddBox([0, -y_max, -t], [w, y_max, 0], priority=10)

    CSX.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([0, -y_max + 2400, 0], [w, -y_max + 2400, g])   # on a mesh line

    # voltage on the mesh line of each plane, the current half a cell on either side of it;
    # the current loop closes inside the copper and in the middle of the gap
    for k, yp in enumerate([-L/2, L/2]):
        CSX.AddProbe(f'u{k}', p_type=0).AddBox([w/2, yp, 0], [w/2, yp, g])
        for s, yc in enumerate([yp - dy/2, yp + dy/2]):
            CSX.AddProbe(f'i{k}{s}', p_type=1, norm_dir=1).AddBox([0, yc, -t/2], [w, yc, g/2])

    Sim_Path = os.path.join(tempfile.gettempdir(), 'SI_ParallelPlate_' + name)
    FDTD.Run(Sim_Path, cleanup=True, exact_endcriteria=True)

    def probe(fn):
        d = np.loadtxt(os.path.join(Sim_Path, fn), comments='%')
        return DFT_time2freq(d[:, 0], d[:, 1], freq)
    V = [probe('u0'), probe('u1')]
    I = [0.5*(probe('i00') + probe('i01')), 0.5*(probe('i10') + probe('i11'))]
    A = (V[0]*I[0] + V[1]*I[1])/(V[0]*I[1] + V[1]*I[0])   # cosh(gamma L)
    gamma = np.arccosh(A)/(L*unit)
    return np.abs(np.real(gamma)) + 1j*np.abs(np.imag(gamma))


failed = []
def check(name, ok, msg):
    print(f'PASS [{name}]' if ok else f'FAIL [{name}]: {msg}')
    if not ok:
        failed.append(name)


k0 = 2*np.pi*freq/C0
gam = {c: run_line(c, c) for c in ('pec', 'smooth', 'rough')}
Zs = {'smooth': np.array([zs_gradient(f, sigma, 0) for f in freq]),
      'rough':  np.array([zs_gradient(f, sigma, rq) for f in freq])}

### 1. PEC: no attenuation
a_smooth = np.real(gamma_cf(Zs['smooth']))
err = np.max(np.real(gam['pec'])/a_smooth)
print(f'  pec: max. alpha {err*100:.2f} % of smooth copper')
check('pec', err < 0.01, f'alpha up to {err*100:.2f} % of smooth copper, expected < 1 %')

### 2., 3. smooth and rough copper: alpha and beta
for c in ('smooth', 'rough'):
    gcf = gamma_cf(Zs[c])
    ra = np.real(gam[c])/np.real(gcf)
    db = np.imag(gam[c])/np.imag(gam['pec']) - np.imag(gcf)/k0
    print(f'  {c}: alpha / alpha_cf = {np.min(ra):.4f} .. {np.max(ra):.4f}')
    print(f'  {c}: beta / beta_PEC - 1 = {np.min(np.imag(gam[c])/np.imag(gam["pec"]) - 1):+.2e} .. '
          f'{np.max(np.imag(gam[c])/np.imag(gam["pec"]) - 1):+.2e}, closed form '
          f'{np.min(np.imag(gcf)/k0 - 1):+.2e} .. {np.max(np.imag(gcf)/k0 - 1):+.2e}')
    for i in range(0, len(freq), 4):
        print(f'    {freq[i]/1e9:5.1f} GHz: Im(Zs)/(w mu0) {np.imag(Zs[c][i])/(2*np.pi*freq[i]*MUE0)*1e6:+.3f} um, '
              f'beta excess over the closed form, as a plane shift: {db[i]*2*g:+.3f} um')
    check(f'{c}_alpha', np.max(np.abs(ra - 1)) < 0.03, f'alpha / alpha_cf = {np.min(ra):.4f} .. {np.max(ra):.4f}, expected 1 +/- 3 %')
    check(f'{c}_beta', np.max(np.abs(db)) < 1e-3, f'beta / beta_PEC deviates up to {np.max(np.abs(db)):.2e} from the closed form, expected < 1e-3')

assert not failed, 'FAIL: ' + ', '.join(failed)
