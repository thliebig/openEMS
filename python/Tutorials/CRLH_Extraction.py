# -*- coding: utf-8 -*-
"""
 Tutorials / CRLH_Extraction

 Tested with
  - python 3.14
  - openEMS v0.37

 (c) 2016-2023 Thorsten Liebig <thorsten.liebig@gmx.de>
     04-Jan-2026: modified to use matplotlib.pyplot instead of pylab
"""


### Import Libraries
import os, tempfile
import numpy as np

from CSXCAD  import ContinuousStructure
from CSXCAD.Viewer import Viewer, Show, HaveViewer  # early: lets the 3D view open after matplotlib figures
from openEMS import openEMS
from openEMS.results import Results
from openEMS.physical_constants import *
from openEMS.automesh import mesh_hint_from_box

# show the structure before simulating; set True here, or run with SHOW_STRUCTURE=1
show_structure = os.environ.get('SHOW_STRUCTURE', '0') == '1'
# run the simulation in the viewer window with the structure, where the results show
# up after it ('viewer'); 'window': in a window of its own, 'process': in the console,
# 'none': in this process; set it here, or run with OPENEMS_RUN_CONTROL=...
run_control = os.environ.get('OPENEMS_RUN_CONTROL', 'viewer')

### Class to represent single CRLH unit cells
class CRLH_Cells:
    def __init__(self, LL, LW, Top, Bot, GLT, GLB, SL, SW, VR):
        self.LL  = LL   # Line length
        self.LW  = LW   # Line width
        self.Top = Top  # top signal height
        self.Bot = Bot  # bottom signal height
        self.GLT = GLT  # gap length top
        self.GLB = GLB  # gap length bottom
        self.SL  = SL   # stub length
        self.SW  = SW   # stub width
        self.VR  = VR   # via radius
        self.props = dict() # property dictionary
        self.edge_resolution = None

    def createProperties(self, CSX):
        for p in ['metal_top', 'metal_bot', 'via']:
            self.props[p] = CSX.AddMetal(p)

    def setEdgeResolution(self, res):
        self.edge_resolution = res

    def createCell(self, translate = [0,0,0]):
        mesh = [None,None,None]
        third_res = self.edge_resolution/3
        translate = np.array(translate)
        start = [-self.LL/2 , -self.LW/2, self.Top] + translate
        stop  = [-self.GLT/2,  self.LW/2, self.Top] + translate
        box = self.props['metal_top'].AddBox(start, stop, priority=10)
        mesh = mesh_hint_from_box(box, 'x', metal_edge_res=self.edge_resolution, down_dir=False, mesh=mesh)
        mesh = mesh_hint_from_box(box, 'y', metal_edge_res=self.edge_resolution, mesh=mesh)

        start = [+self.LL/2 , -self.LW/2, self.Top] + translate
        stop  = [+self.GLT/2,  self.LW/2, self.Top] + translate
        box = self.props['metal_top'].AddBox(start, stop, priority=10)
        mesh = mesh_hint_from_box(box, 'x', metal_edge_res=self.edge_resolution, up_dir=False, mesh=mesh)

        start = [-(self.LL-self.GLB)/2, -self.LW/2, self.Bot] + translate
        stop  = [+(self.LL-self.GLB)/2,  self.LW/2, self.Bot] + translate
        box = self.props['metal_bot'].AddBox(start, stop, priority=10)
        mesh = mesh_hint_from_box(box, 'x', metal_edge_res=self.edge_resolution, mesh=mesh)

        start = [-self.SW/2, -self.LW/2-self.SL, self.Bot] + translate
        stop  = [+self.SW/2,  self.LW/2+self.SL, self.Bot] + translate
        box = self.props['metal_bot'].AddBox(start, stop, priority=10)
        mesh = mesh_hint_from_box(box, 'xy', metal_edge_res=self.edge_resolution, mesh=mesh)

        start = [0, -self.LW/2-self.SL+self.SW/2, 0       ] + translate
        stop  = [0, -self.LW/2-self.SL+self.SW/2, self.Bot] + translate

        self.props['via'].AddCylinder(start, stop, radius=self.VR, priority=10)

        start[1] *= -1
        stop [1] *= -1
        self.props['via'].AddCylinder(start, stop, radius=self.VR, priority=10)

        return mesh


if __name__ == '__main__':
    ### Setup the simulation
    Sim_Path = os.path.join(tempfile.gettempdir(), 'CRLH_Extraction')
    post_proc_only = False

    unit = 1e-6 # specify everything in um

    feed_length = 30000

    substrate_thickness = [1524, 101 , 254 ]
    substrate_epsr      = [3.48, 3.48, 3.48]

    CRLH = CRLH_Cells(LL  = 14e3, LW  = 4e3, GLB = 1950, GLT = 4700, SL  = 7800, SW  = 1000, VR  = 250 , \
                      Top = sum(substrate_thickness), \
                      Bot = sum(substrate_thickness[:-1]))

    # frequency range of interest
    f_start = 0.8e9
    f_stop  = 6e9

    ### Setup FDTD parameters & excitation function
    CSX  = ContinuousStructure()
    # max. timesteps (NrTS): about 3x what this setup needs to reach the end criteria; raise
    # it when you change the setup, e.g. a finer mesh (openEMS warns when it stops short)
    FDTD = openEMS(NrTS=30000, EndCriteria=1e-5)
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(unit)

    CRLH.createProperties(CSX)

    FDTD.SetGaussExcite((f_start+f_stop)/2, (f_stop-f_start)/2 )
    BC   = {'PML_8' 'PML_8' 'MUR' 'MUR' 'PEC' 'PML_8'}
    FDTD.SetBoundaryCond( ['PML_8', 'PML_8', 'MUR', 'MUR', 'PEC', 'PML_8'] )

    ### Setup a basic mesh and create the CRLH unit cell
    resolution = C0/(f_stop*np.sqrt(max(substrate_epsr)))/unit /30 # resolution of lambda/30
    CRLH.setEdgeResolution(resolution/4)

    # deliberately no fixed line at x=0: it would pin the mesh in the middle
    # of the stub (x = +/-SW/2) between its two metal edge lines, and it does
    # not help the via either, which contributes no mesh hint of its own
    mesh.SetLines('x', [-feed_length-CRLH.LL/2, feed_length+CRLH.LL/2])
    mesh.SetLines('y', [-30000, 0, 30000])

    substratelines = np.cumsum(substrate_thickness)
    mesh.SetLines('z', [0, 20000])
    mesh.AddLine('z', np.cumsum(substrate_thickness))
    mesh.AddLine('z', np.linspace(substratelines[-2],substratelines[-1],4))

    # create the CRLH unit cell (will define additional fixed mesh lines)
    mesh_hint = CRLH.createCell()
    mesh.AddLine('x', mesh_hint[0])
    mesh.AddLine('y', mesh_hint[1])

    # Smooth the given mesh
    mesh.SmoothMeshLines('all', resolution, 1.2)

    ### Setup the substrate layer
    substratelines = [0] + substratelines.tolist()
    start, stop = mesh.GetSimArea()

    for n in range(len(substrate_thickness)):
        sub = CSX.AddMaterial( 'substrate_{}'.format(n), epsilon=substrate_epsr[n] )
        start[2] = substratelines[n]
        stop [2] = substratelines[n+1]

        sub.AddBox( start, stop )

    ### Add the feeding MSL ports
    pec = CSX.AddMetal( 'PEC' )
    port = [None, None]
    x_lines = mesh.GetLines('x')
    portstart = [ x_lines[0], -CRLH.LW/2, substratelines[-1]]
    portstop  = [ -CRLH.LL/2,  CRLH.LW/2, 0]
    port[0] = FDTD.AddMSLPort( 1,  pec, portstart, portstop, 'x', 'z', excite=-1, FeedShift=10*resolution, MeasPlaneShift=feed_length/2, priority=10)


    portstart = [ x_lines[-1], -CRLH.LW/2, substratelines[-1]]
    portstop  = [ +CRLH.LL/2 ,  CRLH.LW/2, 0]
    port[1] = FDTD.AddMSLPort( 2,  pec, portstart, portstop, 'x', 'z', MeasPlaneShift=feed_length/2, priority=10)

    ### Show the structure (see show_structure above)
    if show_structure:
        Show(CSX, view='iso', render_mode='solid+edges')

    ### One window for the structure, the run and the results (see run_control above)
    # (no viewer without vtk: the figures show in matplotlib windows then)
    viewer = Viewer(CSX, view='iso', render_mode='solid+edges') if HaveViewer() else None

    ### Run the simulation
    if not post_proc_only:
        FDTD.Run(Sim_Path, cleanup=True, control=run_control, viewer=viewer)

    ### Post-Processing
    res = Results(FDTD, Sim_Path, f=np.linspace(f_start, f_stop, 1601))
    for p in port:
        res.SetPort(p.number, ref_impedance=50, ref_plane_shift=feed_length)

    # scattering parameter
    fig = res.AddFigure('S-Parameter')
    fig.AddCurve(res.S(1, 1), style='k-', linewidth=2, label='S11')
    fig.AddCurve(res.S(2, 1), style='r--', linewidth=2, label='S21')

    ### Extract CRLH parameter form ABCD matrix
    f, s11 = res.S(1, 1).GetXY()
    s21 = res.S(2, 1).GetXY()[1]
    A = ((1+s11)*(1-s11) + s21*s21)/(2*s21)
    C = ((1-s11)*(1-s11) - s21*s21)/(2*s21) / port[1].Z_ref
    Y = C
    Z = 2*(A-1)/C

    iZ = np.imag(Z)
    iY = np.imag(Y)
    fse = np.interp(0, iZ, f)
    fsh = np.interp(0, iY, f)

    df = f[1]-f[0]
    fse_idx = np.where(f>fse)[0][0]
    fsh_idx = np.where(f>fsh)[0][0]

    LR = 0.5*(iZ[fse_idx]-iZ[fse_idx-1])/(2*np.pi*df)
    CL = 1/(2*np.pi*fse)**2/LR

    CR = 0.5*(iY[fsh_idx]-iY[fsh_idx-1])/(2*np.pi*df)
    LL = 1/(2*np.pi*fsh)**2/CR

    print(' Series tank: CL = {:.2f} pF,  LR = {:.2f} nH -> f_se = {:.2f} GHz '.format(CL*1e12, LR*1e9, fse*1e-9))
    print(' Shunt  tank: CR = {:.2f} pF,  LL = {:.2f} nH -> f_sh = {:.2f} GHz '.format(CR*1e12, LL*1e9, fsh*1e-9))

    ### Calculate analytical wave-number of an inf-array of cells
    w = 2*np.pi*f
    wse = 2*np.pi*fse
    wsh = 2*np.pi*fsh
    beta_calc = np.real(np.arccos(1-(w**2-wse**2)*(w**2-wsh**2)/(2*w**2/CR/LR)))

    # dispersion diagram: frequency over the phase per cell
    beta = -np.angle(s21)/CRLH.LL/unit
    beta_msl = res.Beta(2).GetXY()[1]
    fig = res.AddFigure('beta', xlabel=r'$|\beta| p / \pi$', ylabel='frequency (GHz)', ylim=(1, 6))
    fig.AddCurve(res.Array(np.abs(beta)*CRLH.LL*unit/np.pi, f*1e-9, domain=None),
                 style='k-', linewidth=2, label=r'$\beta_{CRLH,\ 1\ cell}$')
    fig.AddCurve(res.Array(beta_calc/np.pi, f*1e-9, domain=None),
                 style='c--', linewidth=2, label=r'$\beta_{CRLH,\ \infty\ cells}$')
    fig.AddCurve(res.Array(np.real(beta_msl)*CRLH.LL*unit/np.pi, f*1e-9, domain=None),
                 style='g-', linewidth=2, label=r'$\beta_{MSL}$')

    # show all plots
    res.Show(viewer=viewer)
