# -*- coding: utf-8 -*-
"""
 Tutorials / Dipole SAR + Power budget

 Tested with
  - python 3.14
  - openEMS v0.37

 (c) 2025 Thorsten Liebig <thorsten.liebig@gmx.de>

"""

### Import Libraries
import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from CSXCAD.Viewer import Viewer, Show  # early: lets the 3D view open after matplotlib figures
from openEMS import openEMS
from openEMS.results import Results
from openEMS.physical_constants import *


### General parameter setup
Sim_Path = os.path.join(tempfile.gettempdir(), 'SAR_Dipole')
print(f'{Sim_Path=}')

# switches & options...
post_proc_only = False
# show the structure before simulating; set True here, or run with SHOW_STRUCTURE=1
show_structure = os.environ.get('SHOW_STRUCTURE', '0') == '1'
# show field results in 3D after simulating; set False here, or run with SHOW_FIELDS=0
show_fields = os.environ.get('SHOW_FIELDS', '1') == '1'
# run the simulation in the viewer window with the structure, where the results show
# up after it ('viewer'); 'window': in a window of its own, 'process': in the console,
# 'none': in this process; set it here, or run with OPENEMS_RUN_CONTROL=...
run_control = os.environ.get('OPENEMS_RUN_CONTROL', 'viewer')

# setup the simulation
unit = 1e-3 # all lengths in mm

f0 = 1e9 # center frequency
lambda0 = C0/f0

f_stop = 1.5e9 # 20 dB corner frequency
lambda_min = C0/f_stop

mesh_res_air = lambda_min/20/unit
mesh_res_phantom = 2.5

feed_R = 50 # feed resistance

# dummy phantom class to attach named attributes
class phantom:
    pass

# define phantom
phantoms = []
skin = phantom()
phantoms.append(skin)
skin.name='skin'
skin.epsR = 50
skin.kappa = 0.65 # S/m
skin.density = 1100 #  kg/m^3
skin.radius = [80, 100, 100] #  ellipsoide
skin.center = [100, 0, 0]

headbone = phantom()
phantoms.append(headbone)
headbone.name='headbone'
headbone.epsR = 13
headbone.kappa = 0.1 #  S/m
headbone.density = 2000 # kg/m^3
headbone.radius = [75, 95, 95] # ellipsoide
headbone.center = [100, 0, 0]

brain = phantom()
phantoms.append(brain)
brain.name='brain'
brain.epsR = 60
brain.kappa = 0.7 # S/m
brain.density = 1040 # kg/m^3
brain.radius = [65, 85, 85] # ellipsoide
brain.center = [100, 0, 0]

### FDTD setup
## * Limit the simulation to 6k timesteps, about 3x what it needs; raise it when you
##   change the setup, e.g. a finer mesh (openEMS warns when it stops short)
## * Define a reduced end criteria of -40dB
## * Disabled advanced material cell interpolation and make sure to use an unaveraged constant cell material
## * This is less accurate but is required for SAR averaging according to IEC/IEEE 62704-1
FDTD = openEMS(NrTS=6000, EndCriteria=1e-4, CellConstantMaterial=True)
FDTD.SetGaussExcite( 0, f_stop )
FDTD.SetBoundaryCond( ['PML_8']*6 )

CSX = ContinuousStructure()
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(1e-3)

dipole_length = 0.48*lambda0/unit
print(f'Lambda-half dipole length: {dipole_length:.1f} mm')

# Dipole
dipole = CSX.AddMetal('Dipole') # create a perfect electric conductor (PEC)
dipole.AddBox([0, 0, -dipole_length/2], [0, 0, dipole_length/2], priority=1)

# mesh lines for the dipole
thirds = np.array([-1/3, 2/3])
mesh.AddLine('z', -dipole_length/2-thirds*mesh_res_phantom)
mesh.AddLine('z', dipole_length/2+thirds*mesh_res_phantom)

# add the dielectrics
for n, ph in enumerate(phantoms):
    ph_mat = CSX.AddMaterial(ph.name, epsilon=ph.epsR, kappa=ph.kappa, density=ph.density)
    sp = ph_mat.AddSphere(priority=10+n, center=[0,0,0], radius=1)  #create a unit sphere, will be scaled and translated below
    tr = sp.GetTransform()
    tr.AddTransform('Scale', ph.radius)
    tr.AddTransform('Translate', ph.center)
    for dn, d in enumerate('xyz'):
        mesh.AddLine(d, [-1*ph.radius[dn]+ph.center[dn], ph.radius[dn]+ph.center[dn]])

# apply the excitation & resist as a current source
mesh.AddLine('x', [0])
mesh.AddLine('y', [0])
port = FDTD.AddLumpedPort(port_nr=1, R=feed_R, start=[-0.1, -0.1, -mesh_res_phantom/2], stop=[0.1, 0.1, +mesh_res_phantom/2], p_dir='z', excite=True)

mesh.SmoothMeshLines('all', mesh_res_phantom, 1.4)

# add lines for the air-box
mesh.AddLine('x', [-200, 350])
mesh.AddLine('y', [-250, 250])
mesh.AddLine('z', [-250, 250])
mesh.SmoothMeshLines('all', mesh_res_air, 1.4)

# dump SAR
start = [-30, -120, -120]
stop  = [200,  120,  120]
sar_dump = CSX.AddDump('SAR', dump_type=29, frequency=[f0], file_type=1, dump_mode=2)
sar_dump.AddBox(start, stop)

# nf2ff calc for power budget calculation
nf2ff = FDTD.CreateNF2FFBox()

### Show the structure (see show_structure above)
if show_structure and not post_proc_only:
    Show(CSX, view='iso', render_mode='solid+edges')

### One window for the structure, the run and the results (see run_control above)
viewer = Viewer(CSX, view='iso')

### Run the simulation
if not post_proc_only:
    FDTD.Run(Sim_Path, cleanup=True, control=run_control, viewer=viewer)

### Post-processing and plotting
res = Results(FDTD, Sim_Path, f=np.linspace(500e6, 1500e6, 501))

# S11 above the feed point impedance, over one frequency axis
fig = res.AddFigure('Feed point', grid=(2, 1), sharex=True)
fig.AddCurve(res.S(1, 1), axes=0, style='k-', linewidth=2, label='$S_{11}$')
fig.AddCurve(res.Zin(1), fmt='real', axes=1, style='k-', linewidth=2, label=r'$\Re\{Z_{in}\}$')
fig.AddCurve(res.Zin(1), fmt='imag', axes=1, style='r--', linewidth=2, label=r'$\Im\{Z_{in}\}$')
fig.SetAxes(1, ylabel='Zin (Ohm)')

## the feed port's voltage above its current, over one time axis
fig = res.AddFigure('Port signals', grid=(2, 1), sharex=True, title='port 1 voltage and current')
fig.AddCurve(res.U(1, domain='t'), axes=0, style='k-', label='$U_1$')
fig.AddCurve(res.I(1, domain='t'), axes=1, style='r-', label='$I_1$')

Pin_f0 = res.P_acc(1).At(f0)

SAR_src = os.path.join(Sim_Path, 'SAR.h5') # calculated SAR output
SAR_fn = os.path.join(Sim_Path, 'SAR_10g.h5') # calculated SAR output
from openEMS.sar_calculation import  SAR_Calculation
if not os.path.exists(SAR_fn) or not post_proc_only:
    sar_calc = SAR_Calculation(mass=10, method='IEEE_62704')
    assert sar_calc.CalcFromHDF5(SAR_src, SAR_fn), 'SAR calculation failed'

from openEMS.sar_utils import readSAR

sar, mesh, sar_data = readSAR(SAR_fn)

max_sar = np.max(sar)

ptotal = float(sar_data['power'])
mass = float(sar_data['mass'])

theta = np.arange(0.0, 180.0, 5.0)
phi   = np.arange(0.0, 360.0, 5.0)
# The nf2ff far-field is calculated to determine the radiated power (that was not absorbed)
Prad = res.Prad(nf2ff.name, f0, theta=theta, phi=phi, center=[0,0,0]).GetValue()

print(f'max SAR: {max_sar/Pin_f0:.4g} W/kg normalized to 1 W accepted power')
print(f'whole body SAR: {ptotal/Pin_f0/mass:.4g} W/kg normalized to 1 W accepted power')
print(f'accepted power: {Pin_f0:.4g} W (100 %)')
print(f'radiated power: {Prad:.4g} W ({100*Prad / Pin_f0:.1f}%)')
print(f'absorbed power: {ptotal:.4g} W ({100*(ptotal) / Pin_f0:.1f}%)')
print(f'power budget:   {100*(Prad + ptotal) / Pin_f0:.1f} %')  # this ideally should be within 95 to 100%

### Show the results, with the SAR in 3D next to the structure (see show_fields above)
if show_fields:
    from openEMS.Viewer import FarField, FieldSlices
    viewer.SetVisible('properties', False)   # the phantoms would hide the SAR
    # per W accepted power
    viewer.AddItem(FieldSlices(SAR_fn, planes=[('z', 0), ('y', 0)], scale='log', dynamic_range=30,
                               norm=Pin_f0, unit='W/kg/W'))
    # the 3D pattern: the phantoms absorb and shadow the radiation of the dipole
    nf2ff_3D = nf2ff.CalcNF2FF(Sim_Path, f0, np.arange(0, 181, 5), np.arange(0, 361, 5), center=[0, 0, 0],
                               outfile='nf2ff_3D.h5')
    viewer.AddItem(FarField(nf2ff_3D, quantity='directivity', scale='log', size='80%'))
    viewer.Fit()
else:
    # no 3D view (show_fields off): plot SAR on a x/y and x/z-plane,
    # per W accepted power, up to the maximum of the volume
    fig = res.AddFigure('Specific Absorbtion Rate (SAR)', kind='map', grid=(1, 2))
    for axes, plane in enumerate((('z', mesh[2][len(mesh[2])//2]/unit), ('y', mesh[1][len(mesh[1])//2]/unit))):
        fig.AddMap(res.DumpSlice(SAR_fn, plane, freq=f0), norm=res.P_acc(1), axes=axes,
                   cmap='hot', clim=(None, max_sar/Pin_f0))
    fig.SetAxes(0, title='xy-plane')
    fig.SetAxes(1, title='xz-plane')

res.Show(viewer=viewer)
