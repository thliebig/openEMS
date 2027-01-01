%
% Tutorials / Horn Antenna with a coaxial pin feed
%
% Tested with
%  - Octave 11.3
%  - openEMS v0.37+
%
% (C) 2011-2026 Thorsten Liebig <thorsten.liebig@gmx.de>

close all
clear
clc

%% Simulation Parameters
%% ---------------------
%% Define the horn antenna geometry and the frequency range of interest. The
%% feed is a standard WR-62 waveguide for 12.4 to 18 GHz, closed by a metal wall
%% at its back. The horn dimensions and opening angle control the aperture area
%% and therefore the achievable directivity. All walls are only 0.15 mm thick,
%% much thinner than a mesh cell.
physical_constants;
unit = 1e-3; % all length in mm

% feed waveguide (WR-62), width in x- and height in y-direction
horn.width  = 15.8;
horn.height = 7.9;
% length of the closed feed waveguide
horn.feed_length = 30;

% length of the horn plates, along their slope
horn.length = 50;
% horn opening angle in x, y
horn.angle = [20 20]*pi/180;

% wall thickness, needs seamless metal
horn.thickness = 0.15;

% coaxial pin feed: a first guess is a pin of half the waveguide height, a
% quarter guided wavelength (6.5 mm) from the back wall. These values are tuned
% for a 50 Ohm match over the whole band.
pin.back_short = 4.5; % distance to the back wall
pin.length     = 4.0;
pin.r          = 0.6; % half width of the square pin, not too thin, which would cost bandwidth
pin.gap        = 1.0; % height of the lumped port below the pin
feed.R         = 50;  % feed resistance

% frequency range of interest
f_start =  12e9;
f_stop  =  18e9;

% frequency of interest
f0 = 15e9;

a = horn.width;
b = horn.height;

% positions: back wall, pin and half size of the horn aperture
back.z = -horn.feed_length;
pin.z  = back.z + pin.back_short;
aperture.x = a/2 + sin(horn.angle(1))*horn.length;
aperture.y = b/2 + sin(horn.angle(2))*horn.length;
aperture.z = cos(max(horn.angle))*horn.length;

%% FDTD Solver and Excitation Setup
%% ---------------------------------
%% Configure the FDTD time-stepper and the broadband Gaussian pulse
%% excitation. IMP absorbing boundaries on five faces and a PML in front of
%% the aperture prevent outgoing waves from reflecting back and corrupting
%% the far-field result. The Gaussian pulse covers the entire frequency
%% range of interest in a single simulation run, making wideband
%% characterisation efficient.
FDTD = InitFDTD('EndCriteria', 1e-4);
FDTD = SetGaussExcite(FDTD,0.5*(f_start+f_stop),0.5*(f_stop-f_start));
BC = {'IMP' 'IMP' 'IMP' 'IMP' 'IMP' 'PML_8'}; % boundary conditions
FDTD = SetBoundaryCond( FDTD, BC );

%% CSXCAD Geometry and Mesh Initialization
%% ----------------------------------------
%% Build the Cartesian mesh that the FDTD solver will use throughout the
%% simulation. Fixed mesh lines are placed at the waveguide walls, the pin and
%% the aperture; SmoothMeshLines fills the gaps with a gradual cell-size
%% transition, keeping the maximum cell size at approximately lambda/20 to limit
%% numerical dispersion. Every wall has one line only: a second one for the
%% thickness would create very thin cells and with them a much smaller timestep.
% currently, openEMS cannot automatically generate a mesh
max_res = c0 / (f_stop) / unit / 20; % cell size: lambda/20
CSX = InitCSX();

% free space around the antenna: half a wavelength and the PML
space = c0/f0/unit/2 + 9*max_res;

mesh.x = [-aperture.x-space -aperture.x -a/2 -pin.r pin.r a/2 aperture.x aperture.x+space];
mesh.x = SmoothMeshLines( mesh.x, max_res, 1.4); % create a smooth mesh between specified fixed mesh lines

mesh.y = [-aperture.y-space -aperture.y -b/2 -b/2+pin.gap -b/2+pin.length b/2 aperture.y aperture.y+space];
mesh.y = SmoothMeshLines( mesh.y, max_res, 1.4 );

mesh.z = [back.z-space back.z pin.z-pin.r pin.z+pin.r 0 aperture.z aperture.z+space];
mesh.z = SmoothMeshLines( mesh.z, max_res, 1.4 );

CSX = DefineRectGrid( CSX, unit, mesh );

%% Horn Antenna Geometry
%% ---------------------
%% Construct the horn as a PEC metal object composed of rectangular boxes
%% (the closed feed waveguide section) and linearly-extruded polygons (the
%% four flared opening panels). Normal metal would lose the thin walls on the
%% mesh, those of the horn are tilted too, and the wave would pass through.
%% With 'Seamless' they become closed surfaces on the nearest mesh planes.
CSX = AddMetal(CSX, 'horn', 'Seamless', 1);

% horn feed rect waveguide
start = [-a/2-horn.thickness -b/2 back.z];
stop  = [-a/2                 b/2 0];
CSX = AddBox(CSX,'horn',10,start,stop);
start = [a/2+horn.thickness -b/2 back.z];
stop  = [a/2                 b/2 0];
CSX = AddBox(CSX,'horn',10,start,stop);
start = [-a/2-horn.thickness b/2+horn.thickness back.z];
stop  = [ a/2+horn.thickness b/2                0];
CSX = AddBox(CSX,'horn',10,start,stop);
start = [-a/2-horn.thickness -b/2-horn.thickness back.z];
stop  = [ a/2+horn.thickness -b/2                0];
CSX = AddBox(CSX,'horn',10,start,stop);

% back wall
start = [-a/2-horn.thickness -b/2-horn.thickness back.z-horn.thickness];
stop  = [ a/2+horn.thickness  b/2+horn.thickness back.z];
CSX = AddBox(CSX,'horn',10,start,stop);

% horn opening
p(2,1) = a/2;
p(1,1) = 0;
p(2,2) = a/2 + sin(horn.angle(1))*horn.length;
p(1,2) = horn.length;
p(2,3) = -a/2 - sin(horn.angle(1))*horn.length;
p(1,3) = horn.length;
p(2,4) = -a/2;
p(1,4) = 0;
CSX = AddLinPoly( CSX, 'horn', 10, 1, -horn.thickness/2, p, horn.thickness, 'Transform', {'Rotate_X',horn.angle(2),'Translate',['0,' num2str(-b/2-horn.thickness/2) ',0']});
CSX = AddLinPoly( CSX, 'horn', 10, 1, -horn.thickness/2, p, horn.thickness, 'Transform', {'Rotate_X',-horn.angle(2),'Translate',['0,' num2str(b/2+horn.thickness/2) ',0']});

p(1,1) = b/2+horn.thickness;
p(2,1) = 0;
p(1,2) = b/2+horn.thickness + sin(horn.angle(2))*horn.length;
p(2,2) = horn.length;
p(1,3) = -b/2-horn.thickness - sin(horn.angle(2))*horn.length;
p(2,3) = horn.length;
p(1,4) = -b/2-horn.thickness;
p(2,4) = 0;
CSX = AddLinPoly( CSX, 'horn', 10, 0, -horn.thickness/2, p, horn.thickness, 'Transform', {'Rotate_Y',-horn.angle(2),'Translate',[ num2str(-a/2-horn.thickness/2) ',0,0']});
CSX = AddLinPoly( CSX, 'horn', 10, 0, -horn.thickness/2, p, horn.thickness, 'Transform', {'Rotate_Y',+horn.angle(2),'Translate',[ num2str(a/2+horn.thickness/2) ',0,0']});

% horn aperture
A = (a + 2*sin(horn.angle(1))*horn.length)*unit * (b + 2*sin(horn.angle(2))*horn.length)*unit;

%% Coaxial Pin Feed
%% ----------------
%% The inner conductor of a coaxial connector reaches through the wide wall of
%% the waveguide and excites the TE10 mode, whose electric field is maximum in
%% the middle. The pin is a metal box, and the connector a short lumped port
%% between the waveguide wall and the pin.
start = [-pin.r -b/2         pin.z-pin.r];
stop  = [ pin.r -b/2+pin.gap pin.z+pin.r];
[CSX, port] = AddLumpedPort( CSX, 5, 1, feed.R, start, stop, [0 1 0], true);

CSX = AddMetal(CSX, 'pin');
start = [-pin.r -b/2+pin.gap    pin.z-pin.r];
stop  = [ pin.r -b/2+pin.length pin.z+pin.r];
CSX = AddBox(CSX,'pin',10,start,stop);

%% Near-Field to Far-Field Transformation Box
%% -------------------------------------------
%% Place the NF2FF recording surface a few cells inside the boundaries
%% so that it fully encloses the antenna. Only the fields at f0 are recorded;
%% without 'Frequency' it is all fields over time, 3 MB become 300 MB.
start = [mesh.x(9) mesh.y(9) mesh.z(9)];
stop  = [mesh.x(end-8) mesh.y(end-8) mesh.z(end-8)];
[CSX nf2ff] = CreateNF2FFBox(CSX, 'nf2ff', start, stop, 'Frequency', f0);

%% Simulation Output Directory
%% ---------------------------
%% Create and clean the output directory that will hold the CSXCAD XML file
%% and all field-dump results. CleanupSimPath removes any data from a previous
%% run so that post-processing never accidentally reads stale files.
Sim_Path = 'tmp_Horn_Antenna';
Sim_CSX = 'horn_ant.xml';

CleanupSimPath(Sim_Path);

%% Export CSXCAD XML
%% -----------------
%% Serialize the combined FDTD settings and geometry description to an XML
%% file that the openEMS solver reads at runtime. Separating the setup script
%% from the solver binary means the same XML can be re-run with different
%% openEMS options or submitted to a remote cluster without modification.
WriteOpenEMS([Sim_Path '/' Sim_CSX], FDTD, CSX);

%% Geometry Visualization
%% ----------------------
%% Open AppCSXCAD to render the mesh and metal surfaces interactively before
%% committing to a potentially long simulation run. Visually confirming the
%% geometry catches structural errors — misplaced walls, wrong flare angles —
%% that would otherwise only become apparent from unexpected S-parameter results.
CSXGeomPlot([Sim_Path '/' Sim_CSX]);

%% Run the FDTD Simulation
%% -----------------------
%% Launch the openEMS solver on the prepared XML file and wait for convergence.
%% The solver terminates when the remaining time-domain energy in the simulation
%% volume drops below the EndCriteria threshold, confirming that all transient
%% signals have decayed and the broadband frequency response is fully captured.
RunOpenEMS(Sim_Path, Sim_CSX);

%% S-Parameter Post-Processing
%% ----------------------------
%% Calculate the port voltages and currents over the sampled frequency range to
%% extract the input impedance and reflection coefficient S11. A low S11 across
%% the band confirms that the pin is well-matched to the 50 Ohm feed, ensuring
%% most of the input power is radiated rather than reflected back to the source.
%% The ripple comes from the reflections of the pin and the horn adding up.
freq = linspace(f_start,f_stop,201);

port = calcPort(port, Sim_Path, freq);

Zin = port.uf.tot ./ port.if.tot;
s11 = port.uf.ref ./ port.uf.inc;

plot( freq/1e9, 20*log10(abs(s11)), 'k-', 'Linewidth', 2 );
ylim([-40 0]);
grid on
title( 'reflection coefficient S_{11}' );
xlabel( 'frequency f / GHz' );
ylabel( 'reflection coefficient |S_{11}| (dB)' );

drawnow

%% Far-Field Radiation Pattern
%% ---------------------------
%% Compute the far-field directivity patterns at phi=0 and phi=90 degrees using
%% the tangential near-field data recorded on the NF2FF box. The reported Dmax
%% and aperture efficiency quantify how closely the horn approaches its
%% theoretical aperture gain. The cut at phi=0 is the H-plane, the one at phi=90
%% degrees the E-plane.

% calculate the far field at phi=0 degrees and at phi=90 degrees
thetaRange = (0:2:359) - 180;
disp( 'calculating far field at phi=[0 90] deg...' );
nf2ff = CalcNF2FF(nf2ff, Sim_Path, f0, thetaRange*pi/180, [0 90]*pi/180);

Dlog=10*log10(nf2ff.Dmax);
G_a = 4*pi*A/(c0/f0)^2;
e_a = nf2ff.Dmax/G_a;

% display some antenna parameter
disp( ['radiated power: Prad = ' num2str(nf2ff.Prad) ' Watt']);
disp( ['directivity: Dmax = ' num2str(Dlog) ' dBi'] );
disp( ['aperture efficiency: e_a = ' num2str(e_a*100) '%'] );

%% Normalized Directivity Plots
%% -----------------------------
%% Display the normalized far-field directivity versus theta for both principal
%% planes on a linear dB scale and as a polar diagram. Comparing the two cuts
%% shows the beamwidth asymmetry that arises from different E- and H-plane
%% aperture dimensions, and the polar plot gives an intuitive view of side-lobe
%% levels relative to the main beam.
% normalized directivity
figure
plotFFdB(nf2ff,'xaxis','theta','param',[1 2]);
drawnow
%   D_log = 20*log10(nf2ff.E_norm{1}/max(max(nf2ff.E_norm{1})));
%   D_log = D_log + 10*log10(nf2ff.Dmax);
%   plot( nf2ff.theta, D_log(:,1) ,'k-', nf2ff.theta, D_log(:,2) ,'r-' );

% polar plot
figure
polarFF(nf2ff,'xaxis','theta','param',[1 2],'logscale',[-40 20], 'xtics', 12);
drawnow
%   polar( nf2ff.theta, nf2ff.E_norm{1}(:,1) )

%% Three-Dimensional Far-Field Pattern
%% -------------------------------------
%% Recompute the far field over a dense angular grid covering all azimuth and
%% elevation angles to build a complete 3D radiation pattern. The finer angular
%% sampling near the main beam captures the peak directivity accurately, while
%% coarser sampling suffices in the low-gain side-lobe region, keeping the
%% computation time manageable.
phiRange = sort( unique( [-180:5:-100 -100:2.5:-50 -50:1:50 50:2.5:100 100:5:180] ) );
thetaRange = sort( unique([ 0:1:50 50:2.:100 100:5:180 ]));

disp( 'calculating 3D far field...' );
nf2ff = CalcNF2FF(nf2ff, Sim_Path, f0, thetaRange*pi/180, phiRange*pi/180, 'Verbose',2,'Outfile','nf2ff_3D.h5');

figure
plotFF3D(nf2ff);

%% VTK Far-Field Export
%% --------------------
%% Normalize the 3D E-field pattern and write it to a VTK file for
%% visualization in ParaView or similar post-processors. Scaling by 1e-3
%% converts the pattern overlay from millimetres to metres so that it renders
%% at the correct physical size relative to the antenna structure when both
%% are loaded into the same scene.
E_far_normalized = nf2ff.E_norm{1}/max(nf2ff.E_norm{1}(:));
DumpFF2VTK([Sim_Path '/Horn_Pattern.vtk'],E_far_normalized,thetaRange,phiRange,'scale',1e-3);
