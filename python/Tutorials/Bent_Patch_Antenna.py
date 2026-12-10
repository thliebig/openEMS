# -*- coding: utf-8 -*-
"""
 Bent Patch Antenna Tutorial

 Tested with
  - python 3.14
  - openEMS v0.37

 (c) 2016-2023 Thorsten Liebig <thorsten.liebig@gmx.de>
     04-Jan-2026: modified to use matplotlib.pyplot instead of pylab

"""

### Import Libraries
import os, tempfile
import numpy as np

from CSXCAD import CSXCAD
from CSXCAD.Viewer import Viewer, Show, HaveViewer  # early: lets the 3D view open after matplotlib figures

from openEMS.openEMS import openEMS
from openEMS.results import Results
from openEMS.physical_constants import *


### Setup the simulation
Sim_Path = os.path.join(tempfile.gettempdir(), 'Bent_Patch')

post_proc_only = False
# show the structure before simulating; set True here, or run with SHOW_STRUCTURE=1
show_structure = os.environ.get('SHOW_STRUCTURE', '0') == '1'
# show field results in 3D after simulating (needs vtk); set False here, or run with SHOW_FIELDS=0
show_fields = os.environ.get('SHOW_FIELDS', '1') == '1' and HaveViewer()
# run the simulation in the viewer window with the structure, where the results show
# up after it ('viewer'); 'window': in a window of its own, 'process': in the console,
# 'none': in this process; set it here, or run with OPENEMS_RUN_CONTROL=...
run_control = os.environ.get('OPENEMS_RUN_CONTROL', 'viewer')

unit = 1e-3 # all length in mm

f0 = 2.4e9 # center frequency, frequency of interest!
lambda0 = round(C0/f0/unit) # wavelength in mm
fc = 0.5e9 # 20 dB corner frequency

# patch width in alpha-direction
patch_width  = 32 # resonant length in alpha-direction
patch_radius = 50 # radius
patch_length = 40 # patch length in z-direction

#substrate setup
substrate_epsR   = 3.38
substrate_kappa  = 1e-3 * 2*np.pi*f0 * EPS0*substrate_epsR
substrate_width  = 80
substrate_length = 90
substrate_thickness = 1.524
substrate_cells = 4

#setup feeding
feed_pos   = -5.5  #feeding position in x-direction
feed_width = 2     #feeding port width
feed_R     = 50    #feed resistance

# size of the simulation box
SimBox_rad    = 2*100
SimBox_height = 1.5*200

### Setup FDTD parameter & excitation function
# max. timesteps (NrTS): about 3x what this setup needs to reach the end criteria; raise
# it when you change the setup, e.g. a finer mesh (openEMS warns when it stops short)
FDTD = openEMS(NrTS=30000, CoordSystem=1, EndCriteria=1e-4) # init a cylindrical FDTD
f0 = 2e9 # center frequency
fc = 1e9 # 20 dB corner frequency
FDTD.SetGaussExcite(f0, fc)
FDTD.SetBoundaryCond(['MUR', 'MUR', 'MUR', 'MUR', 'MUR', 'MUR']) # boundary conditions

### Setup the Geometry & Mesh
# init a cylindrical mesh
CSX = CSXCAD.ContinuousStructure(CoordSystem=1)
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(unit)

### Setup the geometry using cylindrical coordinates
# calculate some width as an angle in radiant
patch_ang_width = patch_width/(patch_radius+substrate_thickness)
substr_ang_width = substrate_width/patch_radius
feed_angle = feed_pos/patch_radius

# create patch
patch = CSX.AddMetal('patch') # create a perfect electric conductor (PEC)
start = [patch_radius+substrate_thickness, -patch_ang_width/2, -patch_length/2 ]
stop  = [patch_radius+substrate_thickness,  patch_ang_width/2,  patch_length/2 ]
patch.AddBox(priority=10, start=start, stop=stop) # add a box-primitive to the metal property 'patch'
FDTD.AddEdges2Grid(dirs='all', properties=patch)

# create substrate
substrate = CSX.AddMaterial('substrate', epsilon=substrate_epsR, kappa=substrate_kappa  )
start = [patch_radius                    , -substr_ang_width/2, -substrate_length/2]
stop  = [patch_radius+substrate_thickness,  substr_ang_width/2,  substrate_length/2]
substrate.AddBox(start=start, stop=stop)
FDTD.AddEdges2Grid(dirs='all', properties=substrate)

# save current density oon the patch
jt_patch = CSX.AddDump('Jt_patch', dump_type=3, file_type=1)
start = [patch_radius+substrate_thickness, -substr_ang_width/2, -substrate_length/2]
stop  = [patch_radius+substrate_thickness, +substr_ang_width/2,  substrate_length/2]
jt_patch.AddBox(start=start, stop=stop)

# create ground
gnd = CSX.AddMetal('gnd') # create a perfect electric conductor (PEC)
start = [patch_radius, -substr_ang_width/2, -substrate_length/2]
stop  = [patch_radius, +substr_ang_width/2, +substrate_length/2]
gnd.AddBox(priority=10, start=start, stop=stop)
FDTD.AddEdges2Grid(dirs='all', properties=gnd)

# apply the excitation & resist as a current source
start = [patch_radius                    ,  feed_angle, 0]
stop  = [patch_radius+substrate_thickness,  feed_angle, 0]
port = FDTD.AddLumpedPort(1 ,feed_R, start, stop, 'r', 1.0, priority=50, edges2grid='all')

### Finalize the Mesh
# add the simulation domain size
mesh.AddLine('r', patch_radius+np.array([-20, SimBox_rad]))
mesh.AddLine('a', [-0.75*np.pi, 0.75*np.pi])
mesh.AddLine('z', [-SimBox_height/2, SimBox_height/2])

# add some lines for the substrate
mesh.AddLine('r', patch_radius+np.linspace(0,substrate_thickness,substrate_cells))

# generate a smooth mesh with max. cell size: lambda_min / 20
max_res = C0 / (f0+fc) / unit / 20
max_ang = max_res/(SimBox_rad+patch_radius) # max res in radiant
mesh.SmoothMeshLines(0, max_res, 1.4)
mesh.SmoothMeshLines(1, max_ang, 1.4)
mesh.SmoothMeshLines(2, max_res, 1.4)

## Add the nf2ff recording box
nf2ff = FDTD.CreateNF2FFBox()

### Show the structure (see show_structure above)
if show_structure:
    Show(CSX, view='iso', render_mode='solid+edges')

### One window for the structure, the run and the results (see run_control above)
# (no viewer without vtk: the figures show in matplotlib windows then)
# from the front (+x, where the patch radiates), turned 39 degrees to the side and
# 25 degrees from above: the patch and the pattern in front of it; no mesh grid
viewer = Viewer(CSX, view='+x', azimuth=39, elevation=25, render_mode='solid+edges', grid=False) if HaveViewer() else None

### Run the simulation
if not post_proc_only:
    FDTD.Run(Sim_Path, cleanup=True, control=run_control, viewer=viewer)

### Postprocessing & plotting
res = Results(FDTD, Sim_Path, f=np.linspace(max(1e9,f0-fc),f0+fc,401))

# the input matching above the input impedance, over one frequency axis
fig = res.AddFigure('Feed point', grid=(2, 1), sharex=True, title='Input matching and impedance')
fig.AddCurve(res.S(1, 1), axes=0, style='k-', linewidth=2, label='dB(S11)')
fig.SetAxes(0, ylabel='S11 (dB)')
fig.AddCurve(res.Zin(1), fmt='real', axes=1, style='k-', linewidth=2, label='$\\Re(Z_{in})$')
fig.AddCurve(res.Zin(1), fmt='imag', axes=1, style='r--', linewidth=2, label='$\\Im(Z_{in})$')
fig.SetAxes(1, ylabel='Impedance ($\\Omega$)')

## the feed port's voltage above its current, over one time axis
fig = res.AddFigure('Port signals', grid=(2, 1), sharex=True, title='port 1 voltage and current')
fig.AddCurve(res.U(1, domain='t'), axes=0, style='k-', label='$U_1$')
fig.AddCurve(res.I(1, domain='t'), axes=1, style='r-', label='$I_1$')

f, s11 = res.S(1, 1).GetXY()
s11_dB = 20.0*np.log10(np.abs(s11))
idx = np.where((s11_dB<-10) & (s11_dB==np.min(s11_dB)))[0]
if not len(idx)==1:
    print('No resonance frequency found for far-field calulation')
else:
    f_res = f[idx[0]]
    theta = np.arange(-180.0, 180.0, 2.0)
    phi = theta
    center = np.array([patch_radius+substrate_thickness, 0, 0])*unit
    # the field pattern (the square root of the directivity) in the xz-
    # and the xy-plane
    fig = res.AddFigure('Pattern', kind='polar', grid=(1, 2),
                        title='Bent Patch Antenna Pattern\nFrequency: {} GHz'.format(f_res/1e9))
    fig.AddCurve(res.FarFieldCut(nf2ff.name, f_res, phi=0, angles=theta, center=center),
                 fmt='amplitude', linewidth=2, label='xz-plane')
    fig.AddCurve(res.FarFieldCut(nf2ff.name, f_res, theta=90, angles=phi, center=center),
                 fmt='amplitude', linewidth=2, label='xy-plane', axes=1)
    fig.SetAxes(0, xlabel='theta (deg)', theta_zero='N', theta_direction=-1)
    fig.SetAxes(1, xlabel='phi (deg)')

    xy = dict(theta=[90], phi=phi, center=center)
    Dmax = res.Dmax(nf2ff.name, f_res, **xy).GetValue()
    print( 'radiated power: Prad = {:.2e} Watt'.format(res.Prad(nf2ff.name, f_res, **xy).GetValue()))
    print( 'directivity:    Dmax = {:.1f} ({:.1f} dBi)'.format(Dmax, 10*np.log10(Dmax)))
    print( 'efficiency:   nu_rad = {:.1f} %'.format(100*res.Efficiency(nf2ff.name, f_res, 1, **xy).GetValue()))

    ### The current on the patch and the 3D far-field pattern next to it (see show_fields above)
    if show_fields:
        from openEMS.Viewer import FarField, FieldSlices
        # the current density on the bent substrate surface at the resonance (a
        # DFT of the time-domain dump), per volt of the incident port voltage;
        # the patch metal is hidden, it would cover it
        u_inc = res.U(1, part='inc').At(f_res)
        viewer.SetVisible('properties/materials/patch', False)
        viewer.AddItem(FieldSlices(os.path.join(Sim_Path, 'Jt_patch.h5'), domain='frequency', freq=f_res,
                                   quantity='magnitude', scale='log', dynamic_range=30, norm=u_inc, unit='A/m²/V'))
        # a 3D pattern needs a full theta/phi grid
        nf2ff_3D = nf2ff.CalcNF2FF(Sim_Path, f_res, np.arange(0, 181, 3), np.arange(0, 361, 5),
                                   center=center, outfile='nf2ff_3D.h5')
        # moved out along its main lobe until it clears the bent patch (origin='auto')
        viewer.AddItem(FarField(nf2ff_3D, quantity='directivity', scale='log', size='80%'))
        viewer.Fit()   # the patch and the pattern

res.Show(viewer=viewer)
