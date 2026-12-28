# -*- coding: utf-8 -*-
"""
Lumped RLC element validation — CurvePort loop test.

Geometry: a small rectangular loop in the xz-plane.
  - CurvePort  at x=0,         z ∈ [0, h]  — measures input impedance
  - LumpedRLC  at x=w,         z ∈ [0, h]  — element under test
  - PEC curves at z=0 and z=h, x ∈ [0, w]  — close the circuit

A reference run with a PEC short at the element position yields Z_loop(f).
Subtracting it isolates the element impedance:
    Z_element(f) = Z_in(f) - Z_loop(f)
This is exact (FDTD is linear), removing the parasitic loop inductance.

Test cases
----------
1. Parallel RLC  (R, L, C all set) — resonance at f0, peak  |Z| ≈ R_par
2. Parallel RL   (C = NaN)         — absent capacitor, RL parallel impedance
3. Series   RLC  (R, L, C all set) — resonance at f0, min   |Z| ≈ R_ser
4. Series   RL   (C = NaN)         — absent capacitor, RL series impedance
5. Parallel RC   (L = NaN)         — absent inductor, handled by base FDTD (not the extension)
6. Series   RC   (L = NaN)         — absent inductor, RC series impedance via extension with dL=0
7. Series   RL in a microstrip gap — the fields must not grow again long after the pulse (#241)
8. Lumped ports of exactly one cell width, on a mesh with rounded coordinates; a current
   probe that ends far outside the mesh
9. Series   RL beside a PMC wall at the upper end of y — the mirror image of one at the lower end

Pass criteria
-------------
Resonant cases : f_res within 5 % of f0, |Z| at resonance within 15 % of R
Non-resonant   : |Z_measured − Z_analytic| / |Z_analytic| < 10 % at spot freqs
Long run       : port voltage in the last quarter of 30000 timesteps < 1e-4 of its peak
Port width     : voltage / current of the port within 1 % of its R; the current does not depend
                 on how far the box of a probe reaches outside the mesh, within 1e-5
PMC wall       : voltages of the element and its mirror image differ by less than 0.1 % of the peak

(c) 2026 Thorsten Liebig <thorsten.liebig@gmx.de>
"""

import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from openEMS import openEMS
from openEMS.ports import CurvePort

# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------
unit   = 1e-3   # drawing unit: mm
loop_w = 2.0    # mm — port-to-element separation (x)
loop_h = 1.0    # mm — element / port height (z)
small  = 0.05   # mm — half-thickness of element snap box
pad    = 15.0   # mm — airbox clearance to boundary

# ---------------------------------------------------------------------------
# Frequency sweep
# ---------------------------------------------------------------------------
f_start = 0.5e9
f_stop  = 2.0e9
freq    = np.linspace(f_start, f_stop, 401)

# ---------------------------------------------------------------------------
# Component values — target resonance at f0 = 1 GHz
# ---------------------------------------------------------------------------
f_0   = 1.0e9
L_val = 10e-9                                      # 10 nH
C_val = 1.0 / ((2*np.pi*f_0)**2 * L_val)           # ≈ 2.53 pF → f0 = 1 GHz
R_par = 1000.0   # Ω  — parallel resonator peak impedance
R_ser = 10.0     # Ω  — series   resonator minimum impedance

# ---------------------------------------------------------------------------
# Analytic impedance formulas (NaN component = absent)
# ---------------------------------------------------------------------------
def z_par(f, R=np.nan, L=np.nan, C=np.nan):
    """Parallel RLC admittance; absent components contribute zero admittance."""
    f = np.asarray(f, dtype=float)
    Y = np.zeros_like(f, dtype=complex)
    if not np.isnan(R): Y += 1.0 / R
    if not np.isnan(L): Y += 1.0 / (1j * 2*np.pi*f * L)
    if not np.isnan(C): Y += 1j * 2*np.pi*f * C
    return 1.0 / Y

def z_ser(f, R=np.nan, L=np.nan, C=np.nan):
    """Series RLC impedance; absent components contribute zero impedance (wire)."""
    f = np.asarray(f, dtype=float)
    Z = np.zeros_like(f, dtype=complex)
    if not np.isnan(R): Z += R
    if not np.isnan(L): Z += 1j * 2*np.pi*f * L
    if not np.isnan(C): Z += 1.0 / (1j * 2*np.pi*f * C)
    return Z

# ---------------------------------------------------------------------------
# Build + run one loop simulation
# ---------------------------------------------------------------------------
def run_loop(Sim_Path, element_fn):
    """
    Build the rectangular loop, apply element_fn(CSX) at the element position,
    run FDTD and return Z_in(freq) as a complex numpy array.

    element_fn must add its geometry inside the box
        [loop_w ± small, ± small, 0 .. loop_h]
    """
    FDTD = openEMS(EndCriteria=1e-4)
    FDTD.SetGaussExcite(0.5*(f_start + f_stop), 0.5*(f_stop - f_start))
    FDTD.SetBoundaryCond(['MUR'] * 6)

    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)

    mesh.AddLine('x', [-pad, 0, loop_w, loop_w + pad])
    mesh.AddLine('y', [-pad, 0, pad])
    mesh.AddLine('z', [-pad, 0, loop_h, loop_h + pad])
    mesh.SmoothMeshLines('all', 0.5, ratio=1.4)

    # CurvePort at x=0, spanning z=[0, loop_h]
    port = CurvePort(CSX, 1, R=50, start=[0, 0, 0], stop=[0, 0, loop_h], excite=1)

    # PEC curves closing the loop at z=0 and z=loop_h
    conn = CSX.AddMetal('connections')
    conn.AddCurve([[0, loop_w], [0, 0], [0,      0     ]])   # bottom
    conn.AddCurve([[0, loop_w], [0, 0], [loop_h, loop_h]])   # top

    element_fn(CSX)

    FDTD.Run(Sim_Path, cleanup=True, exact_endcriteria=True)

    port.CalcPort(Sim_Path, freq)
    s11  = port.uf_ref / port.uf_inc
    return port.Z_ref * (1 + s11) / (1 - s11)

# ---------------------------------------------------------------------------
# Element box coordinates (same for element and calibration short)
# ---------------------------------------------------------------------------
elem_start = [loop_w - small, -small, 0       ]
elem_stop  = [loop_w + small,  small, loop_h  ]

# ---------------------------------------------------------------------------
# Calibration: PEC short at element position → Z_loop(f)
# ---------------------------------------------------------------------------
def add_short(CSX):
    CSX.AddMetal('short').AddBox(elem_start, elem_stop, priority=20)

print('Running calibration (PEC short)...')
Z_loop = run_loop(os.path.join(tempfile.gettempdir(), 'LRLC_calib'), add_short)

# ---------------------------------------------------------------------------
# Check helpers
# ---------------------------------------------------------------------------
def check_spot(label, Z_in, Z_ref_fn, f_spot, tol=0.10):
    """Compare calibrated Z at spot frequencies against analytic formula."""
    Z_corr = Z_in - Z_loop
    Z_ref  = Z_ref_fn(f_spot)
    errs   = np.abs(Z_corr[[np.argmin(np.abs(freq - f)) for f in f_spot]] - Z_ref) \
             / np.maximum(np.abs(Z_ref), 1.0)
    for f, err in zip(f_spot, errs):
        assert err < tol, (
            'FAIL [{}] @ {:.2f} GHz: err={:.1%} (limit {:.0%})'.format(label, f/1e9, err, tol)
        )
    print('  PASS [{}]: spot-frequency check OK (max err {:.1%})'.format(label, np.max(errs)))

def check_resonance(label, Z_in, expect_peak, R_ref, f_lo=0.7e9, f_hi=1.4e9):
    """Check resonant frequency and impedance value at resonance."""
    Z_corr = np.abs(Z_in - Z_loop)
    mask   = (freq >= f_lo) & (freq <= f_hi)
    i_res  = np.argmax(Z_corr[mask]) if expect_peak else np.argmin(Z_corr[mask])
    f_res  = freq[mask][i_res]
    Z_res  = Z_corr[mask][i_res]

    f_err = abs(f_res - f_0) / f_0
    Z_err = abs(Z_res - R_ref) / R_ref
    assert f_err < 0.05, (
        'FAIL [{}]: f_res={:.3f} GHz, expected {:.3f} GHz ({:.1%} > 5 %)'.format(
            label, f_res/1e9, f_0/1e9, f_err)
    )
    assert Z_err < 0.15, (
        'FAIL [{}]: |Z|_res={:.1f} Ohm, expected {:.0f} Ohm ({:.1%} > 15 %)'.format(
            label, Z_res, R_ref, Z_err)
    )
    print('  PASS [{}]: f_res={:.3f} GHz, |Z|_res={:.1f} Ohm'.format(label, f_res/1e9, Z_res))

# ---------------------------------------------------------------------------
# Test 1: Parallel RLC  (R, L, C all set)
# ---------------------------------------------------------------------------
def add_par_rlc(CSX):
    e = CSX.AddLumpedElement('par_rlc', ny='z', caps=False,
                             R=R_par, L=L_val, C=C_val, LEtype=0)
    e.AddBox(elem_start, elem_stop, priority=20)

print('Test 1: Parallel RLC ...')
Z_par_rlc = run_loop(os.path.join(tempfile.gettempdir(), 'LRLC_par_rlc'), add_par_rlc)
check_resonance('Parallel RLC', Z_par_rlc, expect_peak=True, R_ref=R_par)

# ---------------------------------------------------------------------------
# Test 2: Parallel RL  (C = NaN — absent)
# ---------------------------------------------------------------------------
def add_par_rl(CSX):
    e = CSX.AddLumpedElement('par_rl', ny='z', caps=False,
                             R=R_par, L=L_val, LEtype=0)   # C not set → NaN
    e.AddBox(elem_start, elem_stop, priority=20)

f_spot = np.array([0.7e9, 1.0e9, 1.5e9])

print('Test 2: Parallel RL (NaN C) ...')
Z_par_rl = run_loop(os.path.join(tempfile.gettempdir(), 'LRLC_par_rl'), add_par_rl)
check_spot('Parallel RL', Z_par_rl,
           lambda f: z_par(f, R=R_par, L=L_val),
           f_spot)

# ---------------------------------------------------------------------------
# Test 3: Series RLC  (R, L, C all set)
# ---------------------------------------------------------------------------
def add_ser_rlc(CSX):
    e = CSX.AddLumpedElement('ser_rlc', ny='z', caps=False,
                             R=R_ser, L=L_val, C=C_val, LEtype=1)
    e.AddBox(elem_start, elem_stop, priority=20)

print('Test 3: Series RLC ...')
Z_ser_rlc = run_loop(os.path.join(tempfile.gettempdir(), 'LRLC_ser_rlc'), add_ser_rlc)
check_resonance('Series RLC', Z_ser_rlc, expect_peak=False, R_ref=R_ser)

# ---------------------------------------------------------------------------
# Test 4: Series RL  (C = NaN — absent)
# ---------------------------------------------------------------------------
def add_ser_rl(CSX):
    e = CSX.AddLumpedElement('ser_rl', ny='z', caps=False,
                             R=R_ser, L=L_val, LEtype=1)    # C not set → NaN
    e.AddBox(elem_start, elem_stop, priority=20)

print('Test 4: Series RL (NaN C) ...')
Z_ser_rl = run_loop(os.path.join(tempfile.gettempdir(), 'LRLC_ser_rl'), add_ser_rl)
check_spot('Series RL', Z_ser_rl,
           lambda f: z_ser(f, R=R_ser, L=L_val),
           f_spot)

# ---------------------------------------------------------------------------
# Test 5: Parallel RC  (L = NaN — absent)
#         IsLElumpedRLC returns False for parallel without L, so this element
#         is handled entirely by the base FDTD operator (standard EC_G / EC_C).
# ---------------------------------------------------------------------------
R_rc = 100.0                                # Ω
C_rc = 1.0 / (2*np.pi*f_0 * R_rc)         # → -3 dB corner at f_0 = 1 GHz

def add_par_rc(CSX):
    e = CSX.AddLumpedElement('par_rc', ny='z', caps=False,
                             R=R_rc, C=C_rc, LEtype=0)   # L not set → NaN
    e.AddBox(elem_start, elem_stop, priority=20)

print('Test 5: Parallel RC (NaN L, base FDTD) ...')
Z_par_rc = run_loop(os.path.join(tempfile.gettempdir(), 'LRLC_par_rc'), add_par_rc)
check_spot('Parallel RC', Z_par_rc,
           lambda f: z_par(f, R=R_rc, C=C_rc),
           f_spot)

# ---------------------------------------------------------------------------
# Test 6: Series RC  (L = NaN — absent)
#         Goes through the extension with dL = 0 — exercises NaN-L handling.
# ---------------------------------------------------------------------------
def add_ser_rc(CSX):
    e = CSX.AddLumpedElement('ser_rc', ny='z', caps=False,
                             R=R_ser, C=C_val, LEtype=1)  # L not set → NaN
    e.AddBox(elem_start, elem_stop, priority=20)

print('Test 6: Series RC (NaN L) ...')
Z_ser_rc = run_loop(os.path.join(tempfile.gettempdir(), 'LRLC_ser_rc'), add_ser_rc)
check_spot('Series RC', Z_ser_rc,
           lambda f: z_ser(f, R=R_ser, C=C_val),
           f_spot)

# ---------------------------------------------------------------------------
# Test 7: Series RL stays stable long after the pulse (#241)
#         A series inductor with a small R in the gap of a microstrip: with
#         the RL update in float, the fields fell to about -57 dB and grew
#         again from there, past the start within 40000 timesteps.
# ---------------------------------------------------------------------------
def run_msl_rl(Sim_Path, nrts=30000):
    from CSXCAD.SmoothMeshLines import SmoothMeshLines
    L_msl, w, h, res = 30.0, 1.9, 1.0, 0.2
    FDTD = openEMS(NrTS=nrts, EndCriteria=0)   # all timesteps
    FDTD.SetGaussExcite(2e9, 1.5e9)
    FDTD.SetBoundaryCond(['PML_8', 'PML_8', 'MUR', 'MUR', 'PEC', 'MUR'])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', SmoothMeshLines([-L_msl/2, -res/2, res/2, L_msl/2], res, 1.5))
    mesh.AddLine('y', SmoothMeshLines([-4, -w/2 - res/3, -w/2 + 2*res/3, w/2 - 2*res/3, w/2 + res/3, 4], res, 1.5))
    mesh.AddLine('z', SmoothMeshLines(np.concatenate([np.linspace(0, h, 6), [h + 4]]), res, 1.5))
    CSX.AddMaterial('FR4', epsilon=4.3).AddBox([-L_msl/2, -4, 0], [L_msl/2, 4, h])
    pec = CSX.AddMetal('strip')
    pec.AddBox([-L_msl/2 + 5, -w/2, h], [-res/2, w/2, h], priority=10)
    pec.AddBox([res/2, -w/2, h], [L_msl/2 - 5, w/2, h], priority=10)
    e = CSX.AddLumpedElement('ser_l', ny='x', caps=True, R=0.1, L=1.8e-9, LEtype=1)
    e.AddBox([-res/2, -w/2, h], [res/2, w/2, h], priority=20)
    port = FDTD.AddMSLPort(1, pec, [-L_msl/2, -w/2, h], [-L_msl/2 + 5, w/2, 0], 'x', 'z',
                           excite=-1, FeedShift=2, MeasPlaneShift=2.5, priority=10)
    FDTD.AddMSLPort(2, pec, [L_msl/2, -w/2, h], [L_msl/2 - 5, w/2, 0], 'x', 'z',
                    MeasPlaneShift=2.5, priority=10)
    FDTD.Run(Sim_Path, cleanup=True)
    port.ReadUIData(Sim_Path, freq)
    return np.abs(port.ut_tot)

print('Test 7: Series RL, long run (#241) ...')
u_msl = run_msl_rl(os.path.join(tempfile.gettempdir(), 'LRLC_msl_rl'))
late = u_msl[3*len(u_msl)//4:].max() / u_msl.max()
assert late < 1e-4, 'FAIL [Series RL long run]: the port voltage grows again, {:.1e} of its peak in the last quarter'.format(late)
print('  PASS [Series RL long run]: last quarter {:.1e} of the peak'.format(late))

# ---------------------------------------------------------------------------
# Test 8: Ports that begin and end in the middle between two mesh lines: the
#         lumped R and the current probe must take the same line, for any
#         rounding of the coordinates. A probe box may end anywhere outside.
# ---------------------------------------------------------------------------
def run_narrow_ports(Sim_Path):
    d = 0.1
    FDTD = openEMS(NrTS=20000, EndCriteria=1e-5)
    FDTD.SetGaussExcite(10e9, 9e9)
    FDTD.SetBoundaryCond(['MUR'] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    for ny in 'xyz':
        mesh.SetLines(ny, np.arange(25)*d)
    CSX.AddExcitation('src', exc_type=0, exc_val=[0, 0, 1]).AddBox([12*d, 12*d, 10*d], [12*d, 12*d, 12*d])
    lines = np.arange(3, 22, 3)
    ports = [FDTD.AddLumpedPort(n, 50, [k*d - d/2, 6*d, 10*d], [k*d + d/2, 6*d, 12*d], 'z') for n, k in enumerate(lines)]
    for name, far in (('i_near', 3), ('i_far', 1e7)):
        CSX.AddProbe(name, p_type=1, norm_dir=2).AddBox([13*d, -far, 11*d], [far, far, 11*d])
    FDTD.Run(Sim_Path, cleanup=True)
    for port in ports:
        port.CalcPort(Sim_Path, np.array([1e9]))
    i_near, i_far = [np.loadtxt(os.path.join(Sim_Path, name), comments='%')[:, 1] for name in ('i_near', 'i_far')]
    return [abs(port.uf_tot[0]/port.if_tot[0]) for port in ports], np.max(np.abs(i_far - i_near)) / np.max(np.abs(i_near))

print('Test 8: Lumped ports of one cell width ...')
R_port, err_far = run_narrow_ports(os.path.join(tempfile.gettempdir(), 'LumpedRLC_Port'))
print('  R = ' + ', '.join('{:.2f}'.format(R) for R in R_port) + ' Ohm (50)')
assert np.max(np.abs(np.array(R_port)/50 - 1)) < 0.01, 'FAIL [Port width]: a port of 50 Ohm has {} Ohm'.format(R_port)
assert err_far < 1e-5, 'FAIL [Port width]: the current of a box that ends far outside the mesh is {:.0f} % off'.format(100*err_far)
print('  PASS [Port width]')

# ---------------------------------------------------------------------------
# Test 9: Series RL on the mesh line next to a PMC wall: the wall has no hole
#         behind the element, at the upper end of y as at the lower one.
# ---------------------------------------------------------------------------
def run_pmc(Sim_Path, upper):
    FDTD = openEMS(NrTS=1000, EndCriteria=0)
    FDTD.SetGaussExcite(15e9, 14e9)
    FDTD.SetBoundaryCond(['PEC', 'PEC', 'PEC', 'PMC', 'PEC', 'PEC'] if upper else ['PEC', 'PEC', 'PMC', 'PEC', 'PEC', 'PEC'])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    CSX.GetGrid().SetDeltaUnit(unit)
    for n in 'xyz':
        CSX.GetGrid().AddLine(n, np.arange(10))
    y = lambda line: line if upper else 9 - line
    element = CSX.AddLumpedElement('ser_rl', ny='z', caps=False, R=50, L=1e-9, LEtype=1)
    element.AddBox([4, y(8), 4], [4, y(8), 5])
    element.AddBox([2, y(9), 4], [2, y(9), 5])   # on the wall itself: without effect
    CSX.AddExcitation('source', exc_type=0, exc_val=[0, 0, 1]).AddBox([3, y(6), 3], [3, y(6), 4])
    CSX.AddProbe('ut', p_type=0).AddBox([4, y(8), 4], [4, y(8), 5])
    FDTD.Run(Sim_Path, cleanup=True)
    return np.loadtxt(os.path.join(Sim_Path, 'ut'), comments='%')[:, 1]

print('Test 9: Series RL beside a PMC wall ...')
u_upper, u_lower = [run_pmc(os.path.join(tempfile.gettempdir(), 'LRLC_pmc'), upper) for upper in (True, False)]
err = np.max(np.abs(u_upper - u_lower)) / np.max(np.abs(u_lower))
assert err < 1e-3, 'FAIL [Series RL beside a PMC wall]: the voltage differs by {:.1f} % from that of the mirror image'.format(100*err)
print('  PASS [Series RL beside a PMC wall]: difference to the mirror image {:.1e}'.format(err))

print('\nAll lumped RLC tests PASSED')

if 0:  # set to 1 for debugging plots
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 3, figsize=(16, 8))
    plt.tight_layout()

    for ax, Z, label, Z_analytic in [
        (axes[0, 0], Z_par_rlc, 'Parallel RLC',      z_par(freq, R=R_par, L=L_val, C=C_val)),
        (axes[0, 1], Z_par_rl,  'Parallel RL (NaN C)', z_par(freq, R=R_par, L=L_val)),
        (axes[0, 2], Z_par_rc,  'Parallel RC (NaN L)', z_par(freq, R=R_rc,  C=C_rc)),
        (axes[1, 0], Z_ser_rlc, 'Series RLC',        z_ser(freq, R=R_ser, L=L_val, C=C_val)),
        (axes[1, 1], Z_ser_rl,  'Series RL (NaN C)', z_ser(freq, R=R_ser, L=L_val)),
        (axes[1, 2], Z_ser_rc,  'Series RC (NaN L)', z_ser(freq, R=R_ser, C=C_val)),
    ]:
        Z_corr = Z - Z_loop
        ax.plot(freq/1e9, np.abs(Z_corr),    label='FDTD')
        ax.plot(freq/1e9, np.abs(Z_analytic), label='Analytic', linestyle='--')
        ax.set_title(label)
        ax.set_xlabel('Frequency (GHz)')
        ax.set_ylabel('|Z| (Ω)')
        ax.grid(True)
        ax.legend()

    plt.show()
