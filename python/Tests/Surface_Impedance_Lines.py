"""Wheeler incremental inductance check at 20 .. 80 GHz.

Symmetric stripline and dielectric-covered grounded coplanar waveguide.
The signal is smooth or rough copper. All returns are PEC to isolate signal loss.
Dimensions in um. A PMC symmetry plane bisects the signal at x=0.
The outer PEC wall joins the returns. Leaving them separate allows a
second TEM mode that the one-sided voltage source also excites.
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


def electrostatic(cpw, t, recess, top, sheet=False):
    """Return vacuum C/epsilon0 for a body or the sheet loss factor."""
    x, z = np.mgrid[0:301, 0:top+1]
    signal = (x <= 100-recess) & (z >= 100+recess) & (z <= 100+t-recess)
    ground = (z == 0) | (x == 300)
    if cpw:
        ground |= (x >= 160) & (z >= 100) & (z <= 100+t)
    else:
        ground |= z == top
    if sheet:
        # Match the 10 um line mesh, including its edge current cutoff.
        signal = (x[::10, ::10] <= 100) & (z[::10, ::10] == 100+t/2)
        ground = ground[::10, ::10]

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
    c = 2*(dx.sum()+dz.sum())
    if sheet:
        # PEC charge per node in units of epsilon0, mirrored about x=0.
        # TEM current fractions equal the corresponding charge fractions.
        u = np.pad(v, 1, mode="reflect")
        q = (4*v-u[:-2, 1:-1]-u[2:, 1:-1]-u[1:-1, :-2]-u[1:-1, 2:])[signal]
        q[0] *= .5
        assert np.isclose(2*q.sum(), c)
        # Half widths at symmetry and at the rim. The two sheet faces
        # share the total current, giving an effective impedance Zs/2.
        widths = np.full(q.shape, 10*unit)
        widths[[0, -1]] *= .5
        z0 = speed*MUE0/c
        return 2*np.sum((q/c)**2/widths)/(4*z0)
    return c


def wheeler(cpw, t, top):
    # L = mu0/(Cvac/epsilon0). Recede the lossy faces by +/- 1 um.
    inductance = [MUE0/electrostatic(cpw, t, r, top) for r in (-1, 0, 1)]
    z0 = speed*inductance[1]
    slope = (inductance[2]-inductance[0])/(2*unit)
    return slope/(2*MUE0*z0)


def run(cpw, t, rq, dz, top, half_width=100, sheet=False):
    # Leave timestep margin for the reference-plane correction.
    fine = dz == 1 and not sheet
    # Cover the second probe's gate (122 ps) on either grid.
    fdtd = openEMS(NrTS=25450 if fine else 4800, TimeStepFactor=0.8 if fine else 0.6, EndCriteria=0)
    fdtd.SetGaussExcite(50e9, 45e9)
    fdtd.SetBoundaryCond(['PMC', 'PEC', 'PEC', 'PEC', 'PEC', 'PMC' if cpw else 'PEC'])
    csx = ContinuousStructure()
    fdtd.SetCSX(csx)
    mesh = csx.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', np.arange(0, 301, 10))
    mesh.AddLine('y', np.arange(-7000, 13001, 100))
    if dz == 1 and sheet:
        # Collapse the four metal cells. Leaving them in place limits
        # reference-plane compensation at the sheet for this timestep.
        mesh.AddLine('z', np.r_[np.arange(0, 100, 10), 100+t/2, np.arange(110+t, top+1, 10)])
    elif fine:
        mesh.AddLine('z', np.r_[np.arange(0, 100, 10), np.arange(100, 100+t, dz),
                                np.arange(100+t, top+1, 10)])
    else:
        mesh.AddLine('z', np.arange(0, top+1, dz))
    csx.AddMaterial('fill', epsilon=er).AddBox([0, -7000, 0], [300, 13000, top])
    strip = (csx.AddMetal('strip') if rq is None else
             csx.AddConductingSheet('strip', conductivity=sigma, roughness=rq,
                                    thickness=t*unit if sheet else 0))
    low, high = (100+t/2, 100+t/2) if sheet else (100, 100+t)
    strip.AddBox([0, -7000, low], [half_width, 13000, high], priority=10)
    if cpw:
        csx.AddMetal('return').AddBox([160, -7000, 100], [300, 13000, 100+t], priority=10)
    csx.AddExcitation('source', 0, [0, 0, 1]).AddBox([0, 0, 0], [90, 0, low], priority=20)
    planes = [2000, 6000]
    with tempfile.TemporaryDirectory() as path:
        for i, y in enumerate(planes):
            csx.AddProbe(f'u{i}', p_type=0).AddBox([50, y, 0], [50, y, low])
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
        zs = np.array([zs_gradient(f, sigma, rq) for f in freq])
        ref = factor*zs
        gamma = -np.log(run(cpw, 20, rq, 10, top)/pec)/.004
        if rq == 1e-6:
            rough_body = gamma
        print('GCPW' if cpw else 'stripline', f'20 um copper, Rq = {rq*1e6:g} um')
        print('GHz   alpha (Np/m)   Wheeler   delta_beta (rad/m)   Wheeler')
        print(np.column_stack((freq/1e9, gamma.real, ref.real, gamma.imag, ref.imag)))
        assert np.max(abs(gamma.real/ref.real-1)) < tolerance, 'Attenuation outside tolerance'
        assert np.max(abs(gamma.imag/ref.imag-1)) < tolerance, 'Phase shift outside tolerance'

    # A sheet has no sidewalls. Compare with the PEC sheet current on
    # this mesh and report how far it is from the resolved rough body.
    sheet_pec = run(cpw, 20, None, 10, top, sheet=True)
    sheet_factor = electrostatic(cpw, 20, 0, top, sheet=True)
    for rq in (.25e-6, 1e-6):
        sheet = -np.log(run(cpw, 20, rq, 10, top, sheet=True)/sheet_pec)/.004
        expected = sheet_factor*np.array([zs_gradient(f, sigma, rq) for f in freq])
        print(f'Sheet Rq = {rq*1e6:g} um, GHz, alpha, PEC current estimate, delta_beta, estimate')
        print(np.column_stack((freq/1e9, sheet.real, expected.real, sheet.imag, expected.imag)))
        if rq == .25e-6:
            assert np.max(abs(sheet.real/expected.real-1)) < .10
            assert np.max(abs(sheet.imag-expected.imag)) < 2.0
        else:
            # Large roughness is a stress case, not an accuracy target.
            print('Sheet / rough body, attenuation and phase')
            print(np.column_stack((sheet.real/rough_body.real, sheet.imag/rough_body.imag)))
            assert np.all(sheet.real > 0) and np.all(sheet.imag < 0)


def check_thin_strip():
    # Four 1 um cells through the copper, 10 um outside. This stresses
    # unequal face currents and the choice of H cells at a shared edge.
    pec = run(False, 4, None, 1, 204)
    copper = run(False, 4, 0.25e-6, 1, 204)
    gamma = -np.log(copper/pec)/.004
    ref = wheeler(False, 4, 204)*np.array([zs_gradient(f, sigma, 0.25e-6) for f in freq])
    print('Thin stripline, GHz, alpha, Wheeler, delta_beta, Wheeler')
    print(np.column_stack((freq/1e9, gamma.real, ref.real, gamma.imag, ref.imag)))
    assert np.max(abs(gamma.real/ref.real-1)) < .12
    # The reference reactance crosses zero in this band.
    assert np.max(abs(gamma.imag-ref.imag)) < 2.0, 'Phase error exceeds 2 rad/m'

    sheet_pec = run(False, 4, None, 1, 204, sheet=True)
    sheet = -np.log(run(False, 4, .25e-6, 1, 204, sheet=True)/sheet_pec)/.004
    print('Thin sheet, GHz, alpha, resolved body, delta_beta, resolved body')
    print(np.column_stack((freq/1e9, sheet.real, gamma.real, sheet.imag, gamma.imag)))
    assert np.max(abs(sheet.real/ref.real-1)) < .15
    assert np.max(abs(sheet.imag-ref.imag)) < 2.0

    # This larger shift used to drive disabled interior currents and
    # produce NaNs. At Rq = t/4 check stability only.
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
