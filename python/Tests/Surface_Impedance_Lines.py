"""Conductor loss and phase check at 20 .. 80 GHz.

Symmetric stripline and dielectric-covered grounded coplanar waveguide.
The signal is smooth or rough copper. All returns are PEC to isolate signal loss.
Dimensions in um. A PMC symmetry plane bisects the signal at x=0.
The outer PEC wall joins the returns. Leaving them separate allows a
second TEM mode that the one-sided voltage source also excites.

Smooth copper is checked against Wheeler's incremental inductance rule.
The rule is first order in Zs and keeps the current of the PEC line. The
reactance of rough copper takes current off the strip edges, and its loss
stays 20 % below the rule on these lines. Rough copper is therefore
checked against the series impedance of the cross-section with Zs on the
signal surface (impedance_boundary).
"""
import os
import tempfile

import numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0, MUE0
from openEMS.utilities import DFT_time2freq
from _surface_impedance import zs_gradient

freq = np.arange(20, 81, 10)*1e9
unit = 1e-6
sigma = 5.8e7
er = 4
speed = C0/np.sqrt(er)


def electrostatic(cpw, t, recess, top):
    """Return vacuum C/epsilon0."""
    x, z = np.mgrid[0:301, 0:top+1]
    signal = (x <= 100-recess) & (z >= 100+recess) & (z <= 100+t-recess)
    ground = (z == 0) | (x == 300)
    if cpw:
        ground |= (x >= 160) & (z >= 100) & (z <= 100+t)
    else:
        ground |= z == top

    # Red-black SOR. Mirror the potential at PMC walls.
    v = signal.astype(float)
    free = ~(signal | ground)
    for iteration in range(6000):
        for parity in (0, 1):
            u = np.pad(v, 1, mode="reflect")
            for i in (0, 1):
                sl = np.s_[i::2, (i ^ parity)::2]
                mean = (u[:-2, 1:-1][sl] + u[2:, 1:-1][sl]
                        + u[1:-1, :-2][sl] + u[1:-1, 2:][sl])/4
                v[sl] += 1.99*free[sl]*(mean-v[sl])
        if iteration % 50 == 0:
            previous = v.copy()
        elif iteration % 50 == 49 and np.max(abs(v-previous)) < 1e-8:
            break
    else:
        raise RuntimeError('Electrostatic solve did not converge')

    # Sum energy on unit squares, with half weight on exterior edges.
    dx = np.diff(v, axis=0)**2
    dz = np.diff(v, axis=1)**2
    dx[:, [0, -1]] *= .5
    dz[[0, -1]] *= .5
    return 2*(dx.sum()+dz.sum())


def wheeler(cpw, t, top):
    # L = mu0/(Cvac/epsilon0). Recede the lossy faces by +/- 1 um.
    inductance = [MUE0/electrostatic(cpw, t, r, top) for r in (-1, 0, 1)]
    z0 = speed*inductance[1]
    slope = (inductance[2]-inductance[0])/(2*unit)
    return slope/(2*MUE0*z0)


def impedance_boundary(cpw, t, top, rq):
    """Return gamma - gamma_PEC for a signal with the surface impedance Zs.

    psi = j w A / E0 obeys Laplace on a 1 um grid, with psi = 0 on the
    returns. The signal is at 1 behind lc = Zs/(j w mu0) per width of its
    surface, so Z' = Zs/sum(width*(1-psi)).
    """
    x, z = np.mgrid[0:301, 0:top+1]
    ground = (z == 0) | (x == 300)
    if cpw:
        ground |= (x >= 160) & (z >= 100) & (z <= 100+t)
    else:
        ground |= z == top
    # Cells of the signal metal carry no flux. Pad with it beyond the PMC walls.
    metal = np.zeros((x.shape[0]+1, x.shape[1]+1), bool)
    xc, zc = x[:-1, :-1]+.5, z[:-1, :-1]+.5
    metal[1:-1, 1:-1] = (xc < 100) & (zc > 100) & (zc < 100+t)
    # Each node holds half of the surface segments that end on it.
    width = np.zeros(x.shape)
    along_x = metal[1:-1, :-1] != metal[1:-1, 1:]
    along_z = metal[:-1, 1:-1] != metal[1:, 1:-1]
    along_z[0] = False  # the symmetry plane
    width[:-1] += along_x/2
    width[1:] += along_x/2
    width[:, :-1] += along_z/2
    width[:, 1:] += along_z/2
    air = ~metal
    air[[0, -1]] = air[:, [0, -1]] = False
    # Link conductances to the four neighbours: half per adjacent air cell.
    east, north = np.zeros(x.shape), np.zeros(x.shape)
    east[:-1] = (air[1:-1, :-1].astype(float)+air[1:-1, 1:])/2
    north[:, :-1] = (air[:-1, 1:-1].astype(float)+air[1:, 1:-1])/2
    links = east+np.roll(east, 1, axis=0)+north+np.roll(north, 1, axis=1)

    # Only the diagonal of the surface nodes depends on Zs. Solve once for their
    # potentials v = response*charge, by elimination from x = 300 um to x = 0.
    fixed = ground | (links == 0)
    nx, nz = x.shape
    node = np.argwhere(width > 0)
    behind, rhs = np.zeros((nz, nz)), np.zeros((nz, len(node)))
    steps = []
    for i in range(nx-1, -1, -1):
        up = np.where(fixed[i, :-1] | fixed[i, 1:], 0, north[i, :-1])
        matrix = np.diag(np.where(fixed[i], 1, links[i]))-np.diag(up, 1)-np.diag(up, -1)-behind
        rhs[node[:, 1], np.arange(len(node))] += node[:, 0] == i
        link = np.where(fixed[i] | fixed[i-1], 0, east[i-1]) if i else np.zeros(nz)
        solution = np.linalg.solve(matrix, np.column_stack((np.diag(link), rhs)))
        steps.append((solution[:, :nz], solution[:, nz:]))
        behind, rhs = link[:, None]*solution[:, :nz], link[:, None]*solution[:, nz:]
    response = np.zeros((len(node), len(node)))
    v = np.zeros((nz, len(node)))
    for i, (inward, own) in enumerate(reversed(steps)):
        v = own+inward@v
        response[node[:, 0] == i] = v[node[node[:, 0] == i, 1]]

    # PEC signal: its charge gives vacuum C/epsilon0 of the full line.
    c = 2*np.linalg.solve(response, np.ones(len(node))).sum()
    width = width[width > 0]
    gamma = []
    for f in freq:
        omega = 2*np.pi*f
        zs = zs_gradient(f, sigma, rq)
        source = width/(zs/(1j*omega*MUE0)/unit)
        drop = np.linalg.solve(np.eye(len(node))+response*source, np.ones(len(node)))
        series = zs/(2*np.sum(width*drop)*unit)
        gamma.append((np.sqrt(series*1j*omega*c/MUE0)-1j*omega)/speed)
    return np.array(gamma)


def run(cpw, t, rq, dz, top, half_width=100):
    fine = dz == 1
    # Cover the second probe's gate (122 ps) on either grid.
    fdtd = openEMS(NrTS=20400 if fine else 2900, EndCriteria=0)
    fdtd.SetGaussExcite(50e9, 45e9)
    fdtd.SetBoundaryCond(['PMC', 'PEC', 'PEC', 'PEC', 'PEC', 'PMC' if cpw else 'PEC'])
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    mesh = csx.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', np.arange(0, 301, 10))
    mesh.AddLine('y', np.arange(-7000, 13001, 100))
    if fine:
        mesh.AddLine('z', np.r_[np.arange(0, 100, 10), np.arange(100, 100+t, dz),
                                np.arange(100+t, top+1, 10)])
    else:
        mesh.AddLine('z', np.arange(0, top+1, dz))
    csx.AddMaterial('fill', epsilon=er).AddBox([0, -7000, 0], [300, 13000, top])
    strip = (csx.AddMetal('strip') if rq is None else
             csx.AddConductingSheet('strip', conductivity=sigma, roughness=rq))
    strip.AddBox([0, -7000, 100], [half_width, 13000, 100+t], priority=10)
    if cpw:
        csx.AddMetal('return').AddBox([160, -7000, 100], [300, 13000, 100+t], priority=10)
    csx.AddExcitation('source', 0, [0, 0, 1]).AddBox([0, 0, 0], [90, 0, 100], priority=20)
    planes = [2000, 6000]
    with tempfile.TemporaryDirectory() as path:
        for i, y in enumerate(planes):
            csx.AddProbe(f'u{i}', p_type=0).AddBox([50, y, 0], [50, y, 100])
        if fdtd.Run(path, cleanup=True, numThreads=5):
            raise RuntimeError('Line simulation failed')
        volts = []
        for i, y in enumerate(planes):
            time, u = np.loadtxt(os.path.join(path, f'u{i}'), comments='%').T
            assert np.isfinite(u).all(), 'Nonfinite voltage trace'
            # The first end reflection travels an extra 14 mm (93 ps).
            gate = time < y*unit/speed + 82e-12
            assert not gate[-1], "Simulation ended before the gate closed"
            volts.append(DFT_time2freq(time[gate], u[gate], freq))
    return volts[1]/volts[0]


def check_line(cpw):
    top = 300 if cpw else 220
    pec = run(cpw, 20, None, 10, top)
    factor = wheeler(cpw, 20, top)
    for rq, tolerance in ((0, .05), (1e-6, .12)):
        if rq:
            ref = impedance_boundary(cpw, 20, top, rq)
        else:
            ref = factor*np.array([zs_gradient(f, sigma, rq) for f in freq])
        gamma = -np.log(run(cpw, 20, rq, 10, top)/pec)/.004
        print('GCPW' if cpw else 'stripline', f'20 um copper, Rq = {rq*1e6:g} um')
        print('GHz   alpha (Np/m)   reference   delta_beta (rad/m)   reference')
        print(np.column_stack((freq/1e9, gamma.real, ref.real, gamma.imag, ref.imag)))
        assert np.max(abs(gamma.real/ref.real-1)) < tolerance, 'Attenuation outside tolerance'
        assert np.max(abs(gamma.imag/ref.imag-1)) < tolerance, 'Phase shift outside tolerance'


def check_thin_strip():
    # Four 1 um cells through the copper, 10 um outside. This stresses
    # unequal face currents.
    pec = run(False, 4, None, 1, 204)
    copper = run(False, 4, 0.25e-6, 1, 204)
    gamma = -np.log(copper/pec)/.004
    ref = impedance_boundary(False, 4, 204, 0.25e-6)
    print('Thin stripline, GHz, alpha, reference, delta_beta, reference')
    print(np.column_stack((freq/1e9, gamma.real, ref.real, gamma.imag, ref.imag)))
    # The 10 um cells across the strip do not resolve its edge current.
    assert np.max(abs(gamma.real/ref.real-1)) < .15
    assert np.max(abs(gamma.imag/ref.imag-1)) < .15, 'Phase shift outside tolerance'

    # At Rq = t/4 the profiles of both faces meet. Check stability only.
    stress = run(False, 4, 1e-6, 1, 204)
    assert np.all(abs(stress/pec) < 1), 'Expected attenuation on the rough strip'


def check_subcell_border():
    # A 4 um body on one mesh line has the same occupied edges after
    # moving the border by one third of the 10 um transverse cell.
    aligned = run(False, 4, 1e-6, 10, 200)
    offset = run(False, 4, 1e-6, 10, 200, 100+10/3)
    assert np.max(abs(offset/aligned-1)) < 1e-4, 'Subcell loss depends on the border position'


if __name__ == '__main__':
    check_subcell_border()
    check_thin_strip()
    for cpw in (False, True):
        check_line(cpw)
