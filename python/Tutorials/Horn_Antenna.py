# -*- coding: utf-8 -*-
"""
 Horn Antenna Tutorial with Coaxial Pin Feed

 A pyramidal horn antenna fed by a coaxial probe (pin) inside the
 rectangular feed waveguide.  The back of the waveguide is closed by a
 metal short-circuit plate (back-short) instead of being terminated into a
 PML absorber.  A vertical pin, modelled as a lumped port, excites the TE10
 waveguide mode.

 Design rules used here:
   * Back-short distance from pin to the back wall = lambda_g / 4
     (quarter guided wavelength at f0 ⟹ maximum forward wave coupling)
   * Pin length  ≈ 0.55 * b_wg  (starting point; tune for 50 Ω match)
   * Pin is centred at x=0 where the TE10 E-field is maximum

 Tested with
  - python 3.14
  - openEMS v0.37

 (c) 2025 Thorsten Liebig <thorsten.liebig@gmx.de>

"""

### Import Libraries
import os, tempfile
import numpy as np

from CSXCAD import ContinuousStructure
import CSXCAD.Viewer  # early: lets the 3D view open after matplotlib figures
from openEMS import openEMS
from openEMS.results import Results
from openEMS.physical_constants import *

### Simulation path
Sim_Path = os.path.join(tempfile.gettempdir(), 'Horn_Antenna_PinFeed')

post_proc_only = False
# show the structure before simulating; set True here, or run with SHOW_STRUCTURE=1
show_structure = os.environ.get('SHOW_STRUCTURE', '0') == '1'
# show how the mesh sees the metal, before simulating; set True here, or run with SHOW_PEC=1
show_pec = os.environ.get('SHOW_PEC', '0') == '1'
# show field results in 3D after simulating; set False here, or run with SHOW_FIELDS=0
show_fields = os.environ.get('SHOW_FIELDS', '1') == '1'
# run the simulation in a window showing its progress, with Stop; 'process': in the
# console, 'none': in this process; set it here, or run with OPENEMS_RUN_CONTROL=...
run_control = os.environ.get('OPENEMS_RUN_CONTROL', 'window')

unit = 1e-3     # all lengths in mm

### Waveguide and Horn Parameters
a_wg = 20.0     # feed waveguide width  [mm] – TE10 propagates above fc = C0/(2a)
b_wg = 10.0     # feed waveguide height [mm]
wg_t  = 2.0     # metal wall thickness  [mm]

feed_length = 50.0  # length of the closed feed waveguide behind the horn mouth [mm]

horn_length = 50.0  # horn length in propagation direction (z) [mm]
horn_angle  = 20.0  # horn opening half-angle in both x and y [degrees]

### Frequency
f_start = 10e9
f_stop  = 20e9
f0      = 15e9      # centre frequency of interest [Hz]

### Derived parameters
fc_wg    = C0 / (2 * a_wg * unit)                          # TE10 cutoff [Hz]
lambda_g = C0/f0/unit / np.sqrt(1 - (fc_wg/f0)**2)        # guided wavelength at f0 [mm]

back_short = lambda_g / 4       # quarter-wave back-short [mm]
pin_length = b_wg * 0.55        # probe length [mm]  ← tune for best impedance match
pin_r      = 0.5                # probe cross-section half-width [mm] (≈ SMA inner conductor)
port_h     = 1.0                # lumped-port gap height at pin base [mm]
feed_R     = 50.0               # feed resistance [Ohm]

z_back = -feed_length           # inner face of the back-short wall [mm]
z_pin  = z_back + back_short    # pin position along the waveguide axis [mm]

# Horn aperture half-dimensions (at z = horn_length)
horn_ax = a_wg/2 + np.sin(np.deg2rad(horn_angle)) * horn_length
horn_ay = b_wg/2 + np.sin(np.deg2rad(horn_angle)) * horn_length

# Aperture area for antenna efficiency calculation
A_aperture = (2*horn_ax*unit) * (2*horn_ay*unit)

print(f'TE10 cutoff:            {fc_wg/1e9:.2f} GHz')
print(f'Guided wavelength at f0:{lambda_g:.2f} mm')
print(f'Back-short distance:    {back_short:.2f} mm')
print(f'Pin z-position:         {z_pin:.2f} mm  (from back wall: {back_short:.2f} mm)')
print(f'Pin length:             {pin_length:.2f} mm  (tune for matching)')
print(f'Pin cross-section:      {2*pin_r:.1f} x {2*pin_r:.1f} mm')

### FDTD setup
FDTD = openEMS(EndCriteria=1e-4)
FDTD.SetGaussExcite(0.5*(f_start+f_stop), 0.5*(f_stop-f_start))
FDTD.SetBoundaryCond(['PML_8']*6)

### Geometry and mesh
CSX = ContinuousStructure()
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(unit)

max_res   = C0/f_stop/unit/20       # ≈ lambda/20 at highest frequency ≈ 0.75 mm

# Simulation box dimensions: structure edge + lambda/4 air gap + 8-cell PML estimate
lam0      = C0/f0/unit            # free-space wavelength at f0 [mm]
bc_offset = 9                     # PML_8 + 1 cell, matches CreateNF2FFBox placement
margin    = lam0/2 + bc_offset*max_res   # lambda/2 air gap + PML overhead [mm]

x_max     = horn_ax + margin      # x boundary (same margin used for y)
y_max     = horn_ay + margin      # y boundary
z_sim_back  = lam0/4 + bc_offset*max_res  # lambda/4 free space + PML overhead behind back wall
z_front   = 2*lam0                # air in front of the horn aperture: 2 lambda [mm]
z_sim_front = z_front + bc_offset*max_res   # plus PML overhead

# Fixed mesh lines at key geometry locations
mesh.AddLine('x', [-x_max, -horn_ax, -(a_wg/2 + wg_t), -a_wg/2, -pin_r, pin_r,
                   a_wg/2, a_wg/2 + wg_t, horn_ax, x_max])
mesh.AddLine('y', [-y_max, -horn_ay, -(b_wg/2 + wg_t), -b_wg/2,
                   -b_wg/2+port_h, -b_wg/2+pin_length,
                   b_wg/2, b_wg/2 + wg_t, horn_ay, y_max])
mesh.AddLine('z', [z_back - z_sim_back, z_back - lam0/4, z_back - wg_t, z_back,
                   z_pin-pin_r, z_pin+pin_r,
                   0, horn_length, horn_length + z_sim_front])

### Create horn antenna geometry
horn = CSX.AddMetal('horn')

## Feed waveguide walls (closed rectangular tube from z_back to z=0)
# left wall  (at x = -a_wg/2)
horn.AddBox(priority=10, start=[-a_wg/2 - wg_t, -b_wg/2, z_back], stop=[-a_wg/2, b_wg/2, 0])
# right wall (at x = +a_wg/2)
horn.AddBox(priority=10, start=[ a_wg/2, -b_wg/2, z_back], stop=[ a_wg/2 + wg_t, b_wg/2, 0])
# top wall   (at y = +b_wg/2)
horn.AddBox(priority=10, start=[-a_wg/2 - wg_t,  b_wg/2,        z_back], stop=[ a_wg/2 + wg_t,  b_wg/2 + wg_t, 0])
# bottom wall (at y = -b_wg/2)
horn.AddBox(priority=10, start=[-a_wg/2 - wg_t, -b_wg/2 - wg_t, z_back], stop=[ a_wg/2 + wg_t, -b_wg/2,        0])

## Back-short wall (metal lid closing the waveguide)
horn.AddBox(priority=10,
            start=[-a_wg/2 - wg_t, -b_wg/2 - wg_t, z_back - wg_t],
            stop= [ a_wg/2 + wg_t,  b_wg/2 + wg_t,  z_back       ])

## Flared horn walls (four trapezoidal plates, one per side)
#
# LinPoly coordinate convention (from CSXCAD C++ cyclic index formula):
#   norm_dir='y': points[0] = z-coords, points[1] = x-coords
#   norm_dir='x': points[0] = y-coords, points[1] = z-coords
#
# Each plate starts in the plane of its normal direction at y/x = 0,
# is extruded by wg_t (centred on the elevation), then transformed with
# a rotation (to create the flare angle) and a translation (to the waveguide edge).

# Shared z-coordinates for the top/bottom horn-wall polygon
z_tb = np.array([0, horn_length, horn_length, 0])
# Corresponding x-coordinates (trapezoid widening along z)
x_tb = np.array([ a_wg/2, a_wg/2 + np.sin(np.deg2rad(horn_angle))*horn_length,
                 -a_wg/2 - np.sin(np.deg2rad(horn_angle))*horn_length, -a_wg/2])

# Bottom horn wall: rotate +horn_angle around x → far end tilts to −y
p = horn.AddLinPoly(points=[z_tb, x_tb], norm_dir='y',
                    elevation=-wg_t/2, length=wg_t, priority=10)
p.AddTransform('RotateAxis', 'x',  horn_angle)
p.AddTransform('Translate', [0, -b_wg/2 - wg_t/2, 0])

# Top horn wall: rotate −horn_angle around x → far end tilts to +y
p = horn.AddLinPoly(points=[z_tb, x_tb], norm_dir='y',
                    elevation=-wg_t/2, length=wg_t, priority=10)
p.AddTransform('RotateAxis', 'x', -horn_angle)
p.AddTransform('Translate', [0,  b_wg/2 + wg_t/2, 0])

# Shared y-coordinates for the left/right horn-wall polygon
# (spans full waveguide height including wall thickness, flares outward in y)
y_lr = np.array([ b_wg/2 + wg_t, b_wg/2 + wg_t + np.sin(np.deg2rad(horn_angle))*horn_length,
                 -b_wg/2 - wg_t - np.sin(np.deg2rad(horn_angle))*horn_length, -b_wg/2 - wg_t])
z_lr = np.array([0, horn_length, horn_length, 0])

# Left horn wall: rotate −horn_angle around y → far end tilts to −x
p = horn.AddLinPoly(points=[y_lr, z_lr], norm_dir='x',
                    elevation=-wg_t/2, length=wg_t, priority=10)
p.AddTransform('RotateAxis', 'y', -horn_angle)
p.AddTransform('Translate', [-a_wg/2 - wg_t/2, 0, 0])

# Right horn wall: rotate +horn_angle around y → far end tilts to +x
p = horn.AddLinPoly(points=[y_lr, z_lr], norm_dir='x',
                    elevation=-wg_t/2, length=wg_t, priority=10)
p.AddTransform('RotateAxis', 'y',  horn_angle)
p.AddTransform('Translate', [ a_wg/2 + wg_t/2, 0, 0])

### Coaxial pin feed
# The feed is split into two parts that together model a coaxial probe:
#
#   ┌──────┐  ← pin tip      (y = −b_wg/2 + pin_length)
#   │ PEC  │  ← metal pin body (CSX metal box, cross-section 2*pin_r × 2*pin_r)
#   │ pin  │
#   └──────┘  ← port top     (y = −b_wg/2 + port_h)
#   [lumped]  ← short port gap modelling the coaxial connector transition
#  ══════════ ← bottom wall   (y = −b_wg/2)

# Short lumped port (the coaxial connector gap, same cross-section as pin body)
start = [-pin_r, -b_wg/2,          z_pin - pin_r]
stop  = [ pin_r, -b_wg/2 + port_h, z_pin + pin_r]
port = FDTD.AddLumpedPort(1, feed_R, start, stop, 'y', 1.0, priority=5)

# Metal pin body (PEC post from port top to pin tip, realistic cross-section)
pin_metal = CSX.AddMetal('pin')
pin_metal.AddBox(priority=10,
                 start=[-pin_r, -b_wg/2 + port_h,  z_pin - pin_r],
                 stop= [ pin_r, -b_wg/2 + pin_length, z_pin + pin_r])

### Smooth mesh and create NF2FF recording box
mesh.SmoothMeshLines('all', max_res, 1.4)
nf2ff = FDTD.CreateNF2FFBox()

if show_fields:
    # the E-field at f0 as HDF5 frequency-domain dump (cell interpolation), in
    # the horn and the air in front of it, up to the PML
    Ef = CSX.AddDump('Ef', dump_type=10, file_type=1, dump_mode=2, frequency=[f0])
    pml = bc_offset*max_res
    Ef.AddBox([-(x_max - pml), -(y_max - pml), 0], [x_max - pml, y_max - pml, horn_length + z_front])

### Show the structure (see show_structure above)
if show_structure:
    view = dict(view='iso_y', render_mode='solid+edges')
    try:
        from CSXCAD.Viewer import Show
    except ImportError:
        print('Showing the structure needs vtk: pip install vtk')
    else:
        Show(CSX, **view)

### Show the metal as the mesh sees it (see show_pec above)
## A setup-only run with debug_PEC writes the mesh edges that became metal
## (PEC_dump.vtp, ParaView opens it too). Seen from the top, cut at y=0, the
## sloped side wall of the flare is a staircase of edges (black) inside its
## drawn outline (red). Rotate the view for the whole horn.
if show_pec:
    FDTD.Run(Sim_Path, cleanup=True, setup_only=True, debug_PEC=True)
    view = dict(
        view='+y',
        clip={'normal': 'y', 'position': 0},
        isolate='type:Metal',
        render_mode='edges',
        edge_color='red',
        grid={'visible': False},
        focus=[a_wg/2, horn_ax + 5, -b_wg, 0, -5, horn_length/2],   # the corner where the flare starts
    )
    try:
        from CSXCAD.Viewer import Viewer
    except ImportError:
        print('Showing the structure needs vtk: pip install vtk')
    else:
        v = Viewer(CSX, **view)
        v.AddFile(os.path.join(Sim_Path, 'PEC_dump.vtp'), color='black', line_width=1)
        v.Show()

### Run the simulation
if not post_proc_only:
    FDTD.Run(Sim_Path, cleanup=True, control=run_control)

### Post-processing
res = Results(FDTD, Sim_Path, f=np.linspace(f_start, f_stop, 401))

## Reflection coefficient S11 above the input impedance, over one frequency axis
fig = res.AddFigure('Feed point', grid=(2, 1), sharex=True, title='Reflection Coefficient and Input Impedance')
fig.AddCurve(res.S(1, 1), axes=0, style='k-', linewidth=2, label='$S_{11}$')
fig.AddHLine(-10, axes=0)
fig.SetAxes(0, ylabel='S11 (dB)', ylim=(-40, 5))
fig.AddCurve(res.Zin(1), fmt='real', axes=1, style='k-', linewidth=2, label=r'$\Re\{Z_{in}\}$')
fig.AddCurve(res.Zin(1), fmt='imag', axes=1, style='r--', linewidth=2, label=r'$\Im\{Z_{in}\}$')
fig.SetAxes(1, ylabel='Impedance (Ohm)')

## the feed port's voltage above its current, over one time axis
fig = res.AddFigure('Port signals', grid=(2, 1), sharex=True, title='port 1 voltage and current')
fig.AddCurve(res.U(1, domain='t'), axes=0, style='k-', label='$U_1$')
fig.AddCurve(res.I(1, domain='t'), axes=1, style='r-', label='$I_1$')

## Far-field radiation pattern at f0
theta = np.arange(-180.0, 180.0, 2.0)
print(f'Calculating far field at f0 = {f0/1e9:.1f} GHz ...')
Dmax = res.Dmax(nf2ff.name, f0, theta=theta, phi=[0.0, 90.0]).GetValue()
Dmax_dBi = 10.0 * np.log10(Dmax)
G_a = 4 * np.pi * A_aperture / (C0/f0)**2      # ideal aperture gain (uniform illumination)
e_a = Dmax / G_a                               # aperture efficiency
print(f'Directivity:          Dmax = {Dmax_dBi:.1f} dBi')
print(f'Aperture efficiency:  e_a  = {e_a*100:.1f} %')

fig = res.AddFigure('Pattern', title=f'Far-Field Pattern at {f0/1e9:.1f} GHz')
fig.AddCurve(res.FarFieldCut(nf2ff.name, f0, phi=0, angles=theta), style='k-', linewidth=2,
             label='E-plane  (phi=0°)')
fig.AddCurve(res.FarFieldCut(nf2ff.name, f0, phi=90, angles=theta), style='r--', linewidth=2,
             label='H-plane  (phi=90°)')

### Show the results, with the field in 3D next to the structure (see show_fields above)
## Iso-surfaces of the instantaneous E_y at f0 (the TE10 polarisation), at
## +-10 % of its peak: the wave fronts leaving the horn; press play to
## animate over the phase. In front of them the 3D far-field pattern.
v = None
if show_fields:
    # a 3D pattern needs a full theta/phi grid
    nf2ff_3D = nf2ff.CalcNF2FF(Sim_Path, f0, np.arange(0, 181, 3), np.arange(0, 361, 5), outfile='nf2ff_3D.h5')
    try:
        from CSXCAD.Viewer import Viewer
        from openEMS.Viewer import FieldIsoSurface, FarField
    except ImportError:
        print('Showing the fields needs vtk: pip install vtk')
    else:
        view = dict(
            size=(0.5, 1.219),
            transparency=0.3,
            grid={'visible': False},
            isolate=('horn',),
            camera={'position': (196.354, 192.816, 301.839), 'focal_point': (-6.08572, -9.62408, 99.3993), 'view_up': (-0.408248, 0.816497, -0.408248), 'view_angle': 30.0, 'parallel_scale': 127.005, 'parallel_projection': False},
        )
        # the field per volt of the incident port voltage at f0
        u_inc = res.U(1, part='inc').At(f0)
        # only the see-through horn, no mesh grid
        v = Viewer(CSX, **view)
        v.AddItem(FieldIsoSurface(os.path.join(Sim_Path, 'Ef.h5'), quantity='E_y', amplitude=False,
                                  levels=[-0.1, 0.1], norm=u_inc, unit='V/m/V', legend=False))
        # added after the wave fronts, the pattern is shifted along its main
        # lobe until it clears them (origin='auto')
        v.AddItem(FarField(nf2ff_3D, quantity='directivity', scale='log', size='80%', origin=[0,0,140]))
if v is None:
    res.Show()
else:
    res.AddToViewer(v)
    v.Show()
