# -*- coding: utf-8 -*-
"""
 Conducting sheet test — plane-wave transmission through a thin metal sheet

 A TEM plane wave (Ex, travelling in +z) is launched in a 1D channel built
 from PEC walls normal to x, PMC walls normal to y and PML at both z-ends.
 A conducting sheet (zero-thickness model of a metal layer with finite
 conductivity sigma and thickness t) spans the full channel cross-section.

 The conducting sheet model approximates the sheet admittance

     Y(f) = 2 sigma / gamma * tanh(gamma t / 2),   gamma = sqrt(j w mue0 sigma)

 so the transmission, normalised to a reference run without the sheet, is

     T(f) = 2 / (2 + Z0 Y(f))

 Test cases
 ----------
 1. Resistive film   sigma = 1e5 S/m,   t = 10 um  (t < skin depth, flat response)
 2. Thin copper      sigma = 5.8e7 S/m, t = 1 um   (t ~ skin depth at 10 GHz)
 3. Thick copper     sigma = 5.8e7 S/m, t = 18 um  (t >> skin depth, T ~ sqrt(f))

 Pass criteria (1 .. 10 GHz)
   case 1, 2 : |dB(T_fdtd) - dB(T_analytic)| < 0.25 dB,  |arg(T_fdtd / T_analytic)| < 10 deg
   case 3    : |dB(T_fdtd) - dB(T_analytic)| < 2.5 dB  (the model accuracy degrades
               for t >> skin depth, this guards against gross errors only)
   case 3    : T rises with frequency by 10 dB/decade (skin effect) within 2 dB

 The resistance of a strip of 4 x 10 mm with 10 Ohm/sq from a lumped port to a
 PEC wall, against the same strip of PEC: 25 Ohm. Metal across 2 mm of it shorts
 5 Ohm, whatever has the higher priority. Within 2 %.

 Half of a symmetric model with a PMC wall across the sheet gives the same voltage as
 all of it. Within 1e-4.

 Tested with
  - python 3.13
  - openEMS v0.0.37+

 (c) 2026 Sean Mollet <sean@malmoset.com>

"""

import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import Z0, MUE0
from openEMS.utilities import DFT_time2freq

### Geometry
unit     = 1e-3    # drawing unit: mm
dz       = 0.25    # axial mesh resolution (mm)
width    = 1.0     # transverse channel width (mm)
length   = 150     # channel length (mm)
z_src    = 20      # excitation plane
z_sheet  = 60      # conducting sheet position
z_probe  = 110     # transmitted-field probe

### Frequency
f_start = 1e9
f_stop  = 10e9
freq    = np.linspace(f_start, f_stop, 91)


def run(Sim_Path, sheet=None):
    """ Run the channel with an optional (conductivity, thickness) sheet and return Ex(freq) at the probe. """
    FDTD = openEMS(NrTS=20000, EndCriteria=1e-5)
    FDTD.SetGaussExcite(0.5*(f_start + f_stop), 0.5*(f_stop - f_start))
    FDTD.SetBoundaryCond(['PEC', 'PEC', 'PMC', 'PMC', 'PML_8', 'PML_8'])

    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', [0, width/2, width])
    mesh.AddLine('y', [0, width/2, width])
    mesh.AddLine('z', np.arange(0, length + dz, dz))

    exc = CSX.AddExcitation('plane', exc_type=0, exc_val=[1, 0, 0])
    exc.AddBox([0, 0, z_src], [width, width, z_src])

    probe = CSX.AddProbe('et_trans', p_type=2)
    probe.AddPoint([width/2, width/2, z_probe])

    if sheet is not None:
        cs = CSX.AddConductingSheet('sheet', conductivity=sheet[0], thickness=sheet[1])
        cs.AddBox([0, 0, z_sheet], [width, width, z_sheet], priority=10)

    FDTD.Run(Sim_Path, cleanup=True, exact_endcriteria=True)

    # field probe file columns: t/s, Ex, Ey, Ez
    data = np.loadtxt(os.path.join(Sim_Path, 'et_trans'), comments='%')
    return DFT_time2freq(data[:, 0], data[:, 1], freq)


def sheet_transmission(sigma, thickness):
    gamma = np.sqrt(1j * 2*np.pi*freq * MUE0 * sigma)
    Y = 2*sigma/gamma * np.tanh(gamma*thickness/2)
    return 2 / (2 + Z0*Y)


### Reference run (empty channel)
print('Running reference (no sheet)...')
E_ref = run(os.path.join(tempfile.gettempdir(), 'CondSheet_Ref'))

cases = [('Resistive film', 1e5,   10e-6, 0.25, 10),
         ('Thin copper',    5.8e7,  1e-6, 0.25, 10),
         ('Thick copper',   5.8e7, 18e-6, 2.5,  None)]

results = {}
for name, sigma, thickness, dB_tol, phase_tol in cases:
    print('Running {} (sigma = {:g} S/m, t = {:g} um)...'.format(name, sigma, thickness*1e6))
    Sim_Path = os.path.join(tempfile.gettempdir(), 'CondSheet_' + name.replace(' ', '_'))

    T_fdtd = run(Sim_Path, (sigma, thickness)) / E_ref
    T_ana  = sheet_transmission(sigma, thickness)
    results[name] = (T_fdtd, T_ana)

    dB_err    = 20*np.log10(np.abs(T_fdtd / T_ana))
    phase_err = np.angle(T_fdtd / T_ana, deg=True)
    print(f'  |T| = {20*np.log10(np.abs(T_fdtd[0])):.1f} .. {20*np.log10(np.abs(T_fdtd[-1])):.1f} dB'
          f'  (analytic {20*np.log10(np.abs(T_ana[0])):.1f} .. {20*np.log10(np.abs(T_ana[-1])):.1f} dB)')
    print(f'  max |dB error| = {np.max(np.abs(dB_err)):.3f} dB,  max |phase error| = {np.max(np.abs(phase_err)):.2f} deg')

    assert np.max(np.abs(dB_err)) < dB_tol, \
        f'FAIL [{name}]: |T| deviates {np.max(np.abs(dB_err)):.3f} dB from analytic, expected < {dB_tol} dB'
    if phase_tol is not None:
        assert np.max(np.abs(phase_err)) < phase_tol, \
            f'FAIL [{name}]: arg(T) deviates {np.max(np.abs(phase_err)):.2f} deg from analytic, expected < {phase_tol} deg'

    print('PASS [{}]'.format(name))

### Skin effect: for t >> skin depth |Y| ~ 1/sqrt(f), i.e. |T| rises by 10 dB/decade
T_fdtd, _ = results['Thick copper']
slope = 20*np.log10(np.abs(T_fdtd[-1] / T_fdtd[0])) / np.log10(freq[-1] / freq[0])
print(f'Thick copper |T| slope: {slope:.1f} dB/decade (skin effect: 10 dB/decade)')
assert abs(slope - 10) < 2, \
    f'FAIL [Thick copper]: |T| slope {slope:.1f} dB/decade, expected 10 +/- 2 dB/decade'


### Resistance of a strip, with metal on it
def run_strip(lossy=True, bar=None, priority=0):
    """ bar: None, 'metal' or 'body' (ConductingSheet) """
    FDTD = openEMS(NrTS=20000, EndCriteria=1e-6)
    FDTD.SetGaussExcite(1e9, 0.9e9)
    FDTD.SetBoundaryCond(['PEC']*6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', np.arange(0, 11))
    mesh.AddLine('y', np.arange(-3, 11))
    mesh.AddLine('z', np.arange(0, 7))
    strip = CSX.AddConductingSheet('strip', conductivity=1e4, thickness=1e-5) if lossy else CSX.AddMetal('strip')
    strip.AddBox([3, 0, 2], [7, 10, 2], priority=10)
    if bar:
        prop = CSX.AddMetal('bar') if bar == 'metal' else CSX.AddConductingSheet('bar', conductivity=5.8e7)
        prop.AddBox([2, 4, 2], [8, 6, 4], priority=priority)
    port = FDTD.AddLumpedPort(1, 50, [3, 0, 0], [7, 0, 2], 'z', excite=1)
    Sim_Path = os.path.join(tempfile.gettempdir(), 'CondSheet_Strip')
    FDTD.Run(Sim_Path, cleanup=True)
    port.CalcPort(Sim_Path, np.array([1e8]))
    return np.real(port.uf_tot/port.if_tot)[0]


R_pec = run_strip(lossy=False)
R_strip = [run_strip(**kw) - R_pec for kw in ({}, dict(bar='metal', priority=20), dict(bar='body', priority=5))]
R_short = [R_strip[0] - R for R in R_strip[1:]]
print(f'strip: {R_strip[0]:.2f} Ohm (25), shorted by metal: {R_short[0]:.2f} Ohm, by a body of lower priority: {R_short[1]:.2f} Ohm (5)')
assert abs(R_strip[0]/25 - 1) < 0.02, f'FAIL [Strip]: {R_strip[0]:.2f} Ohm, expected 25 Ohm +/- 2 %'
for name, R in zip(('metal', 'body'), R_short):
    assert abs(R/5 - 1) < 0.02, f'FAIL [Strip]: the {name} shorts {R:.2f} Ohm, expected 5 Ohm +/- 2 %'
print('PASS [Strip]')


### Half of a symmetric model, with a PMC wall
def run_symmetric(half):
    """ The voltage below a sheet at x < 0, symmetric to x = 0; the PMC wall is in the middle of the last cell """
    FDTD = openEMS(NrTS=3000, EndCriteria=0)
    FDTD.SetGaussExcite(10e9, 9e9)
    FDTD.SetBoundaryCond(['PEC', 'PMC' if half else 'PEC'] + ['PEC']*4)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)
    mesh.AddLine('x', np.arange(0, 11 if half else 20) - 9.5)
    mesh.AddLine('y', np.arange(0, 13))
    mesh.AddLine('z', np.arange(0, 9))
    CSX.AddConductingSheet('sheet', conductivity=1e4, thickness=1e-5).AddBox([-3.5, 0, 4], [3.5, 8, 4])
    for s in (-1, 1)[:1 if half else 2]:
        CSX.AddExcitation(f'src{s}', exc_type=0, exc_val=[0, 0, 1]).AddBox([2.5*s, 4, 0], [2.5*s, 4, 4])
    CSX.AddProbe('u_sheet', p_type=0).AddBox([-0.5, 6, 0], [-0.5, 6, 4])
    Sim_Path = os.path.join(tempfile.gettempdir(), 'CondSheet_Symmetric')
    FDTD.Run(Sim_Path, cleanup=True)
    return np.loadtxt(os.path.join(Sim_Path, 'u_sheet'), comments='%')[:, 1]


full, half = run_symmetric(False), run_symmetric(True)
err = np.max(np.abs(half - full)) / np.max(np.abs(full))
print(f'half a model with a PMC wall: {err:.1e}')
assert err < 1e-4, f'FAIL [PMC wall]: the voltage is {err:.1e} off, expected < 1e-4'
print('PASS [PMC wall]')

print('PASS')

if 0:  # set to 1 for debugging plots
    import matplotlib.pyplot as plt

    fig, axis = plt.subplots(num='Sheet transmission', tight_layout=True)
    for n, (name, (T_fdtd, T_ana)) in enumerate(results.items()):
        axis.plot(freq/1e9, 20*np.log10(np.abs(T_fdtd)), f'C{n}-',  linewidth=2, label=name)
        axis.plot(freq/1e9, 20*np.log10(np.abs(T_ana)),  f'C{n}--', linewidth=1)
    axis.grid()
    axis.set_xmargin(0)
    axis.set_xlabel('Frequency (GHz)')
    axis.set_ylabel('|T| (dB)')
    axis.legend()
    plt.show()
