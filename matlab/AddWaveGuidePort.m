function [CSX,port] = AddWaveGuidePort( CSX, prio, portnr, start, stop, dir, E_WG_func, H_WG_func, kc, exc_amp, varargin )
% function [CSX,port] = AddWaveGuidePort( CSX, prio, portnr, start, stop, dir, E_WG_func, H_WG_func, kc, exc_amp, varargin )
%
% Create a waveguide port, including an optional excitation and probes
%
% Note: - The excitation will be located at the start position in the given direction
%       - The voltage and current probes at the stop position in the given direction
%       - Only TE modes are currently supported in MATLAB/Octave
%
% parameter:
% - CSX:        complete CSX structure (must contain a mesh)
% - prio:       priority of primitives
% - start:      start coordinates of waveguide port box
% - stop:       stop  coordinates of waveguide port box
% - dir:        direction of port (0/1/2 or 'x'/'y'/'z'-direction)
% - E_WG_func:  electric field mode profile function as a string
% - H_WG_func:  magnetic field mode profile function as a string
% - kc:         cutoff wavenumber (defined by the waveguide dimensions)
% - exc_amp:    excitation amplitude (set 0 to be passive)
%
% optional (key/values):
% - varargin:   optional additional excitations options, see also AddExcitation
% - 'PortNamePrefix': a prefix to the port name
% - 'E_WG_file': Name (and path) of the E-field mode file
% - 'H_WG_file': Name (and path) of the H-field mode file
% - 'local_origin': Local coordinate origin for mode/function evaluation, as a
%                   Cartesian point for any mesh type. Either a 3-element
%                   vector [x,y,z], 'corner' (min of start/stop per axis) or
%                   'center' (midpoint). Default: no shift (global coordinates
%                   are passed unchanged). The 'corner'/'center' shorthands
%                   derive from start/stop and are Cartesian-mesh only; on a
%                   cylindrical mesh give an explicit vector ([0 0 z] keeps the
%                   mode centered on the mesh axis).
%
% output:
% - CSX:        modified CSX structure
% - port:       port structure to use with calcPort
%
% example:
%
%     % create a TE11 circular waveguide mode, using cylindircal coordinates
%     p11 = 1.841;
%     kc = p11 / radius;  % cutoff wavenumber with radius in meter
%     kc_draw = kc*unit;  % cutoff wavenumber in drawing units
%
%     % electric field mode profile
%     func_E{1} = [ num2str(-1/kc_draw^2,15) '/rho*cos(a)*j1('  num2str(kc_draw,15) '*rho)'];
%     func_E{2} = [ num2str(1/kc_draw,15) '*sin(a)*0.5*(j0('  num2str(kc_draw,15) '*rho)-jn(2,'  num2str(kc_draw,15) '*rho))'];
%     func_E{3} = 0;
%
%     % magnetic field mode profile
%     func_H{1} = [ '-1*' num2str(1/kc_draw,15) '*sin(a)*0.5*(j0('  num2str(kc_draw,15) '*rho)-jn(2,'  num2str(kc_draw,15) '*rho))'];
%     func_H{2} = [ num2str(-1/kc_draw^2,15) '/rho*cos(a)*j1('  num2str(kc_draw,15) '*rho)'];
%     func_H{3} = 0;
%
%     start=[mesh.r(1)   mesh.a(1)   0  ];
%     stop =[mesh.r(end) mesh.a(end) 100];
%     [CSX, port{1}] = AddWaveGuidePort(CSX, 0, 1, start, stop, 2, func_E, func_H, kc, 1);
%
% openEMS matlab interface
% -----------------------
% (c) 2013 Thorsten Liebig (thorsten.liebig@gmx.de)
% (c) 2023-2025 Gadi Lahav (gadi@rfwithcare.com)
%
% See also InitCSX, AddExcitation, calcWGPort, calcPort

%check mesh
if ~isfield(CSX,'RectilinearGrid')
    error 'mesh needs to be defined! Use DefineRectGrid() first!';
end

dir = DirChar2Int(dir);

port.type='WaveGuide';
port.nr=portnr;
port.kc = kc;
port.dir = dir;
port.drawingunit = CSX.RectilinearGrid.ATTRIBUTE.DeltaUnit;

PortNamePrefix = '';
E_WG_file = '';
H_WG_file = '';
LocalOrigin = [];   % empty = no shift

varargin_tmp = varargin;
idxsToDelete = [];
for n=1:2:numel(varargin_tmp)
    if strcmpi('PortNamePrefix',varargin_tmp{n})
        PortNamePrefix = varargin_tmp{n+1};
        idxsToDelete = [idxsToDelete n n+1];
    end

    if strcmpi('E_WG_file',varargin_tmp{n})
        E_WG_file = varargin_tmp{n+1};
        idxsToDelete = [idxsToDelete n n+1];
    end

    if strcmpi('H_WG_file',varargin_tmp{n})
        H_WG_file = varargin_tmp{n+1};
        idxsToDelete = [idxsToDelete n n+1];
    end

    if strcmpi('local_origin',varargin_tmp{n})
        LocalOrigin = varargin_tmp{n+1};
        idxsToDelete = [idxsToDelete n n+1];
    end
end

% Delete all used entries
varargin(idxsToDelete) = [];

% matlab addressing
dir = dir + 1;
dir_sign = sign(stop(dir) - start(dir));
if (dir_sign==0)
    dir_sign = 1;
end

port.direction = dir_sign;

% Resolve LocalOrigin shorthand. Note that start/stop are given in mesh
% coordinates, so on a cylindrical mesh their corner/midpoint is a (rho,a,z)
% triple, not the Cartesian point the origin has to be -- reject the shorthands
% there rather than silently feeding cylindrical components to the solver.
if ischar(LocalOrigin)
    if (isfield(CSX.ATTRIBUTE,'CoordSystem') && (CSX.ATTRIBUTE.CoordSystem==1))
        error('AddWaveGuidePort: local_origin ''%s'' is not supported on a cylindrical mesh; pass an explicit Cartesian [x,y,z] vector (use [0 0 z] to stay on the mesh axis)', LocalOrigin);
    end
    if strcmpi(LocalOrigin, 'corner')
        LocalOrigin = min(start, stop);
    elseif strcmpi(LocalOrigin, 'center')
        LocalOrigin = 0.5 * (start + stop);
    else
        error('AddWaveGuidePort: unknown local_origin value "%s"; use ''corner'', ''center'' or a [x,y,z] vector', LocalOrigin);
    end
end
% After this point: LocalOrigin is either [] (no shift) or a 3-element Cartesian
% vector, which both the excitation and the mode-match probe interpret alike.

% Verify there is contents in the waveguide mode functions
modeFuncIsString = (~isempty(E_WG_func) & ~isempty(H_WG_func));
modeFuncIsFile = ischar(E_WG_file) & ischar(H_WG_file);
% Sanity check - Both are invalid
if ~modeFuncIsString && ~modeFuncIsFile
    error('No mode function source was defined');
end

E_WG_func{dir} = 0;
H_WG_func{dir} = 0;

port.excite = 0;
if (exc_amp~=0)
    if (start(dir)==stop(dir))
        error 'if waveguide port is to be excited, the length in propagation direction must not be zero'
    end
    e_start = start;
    e_stop = stop;
    e_stop(dir) = e_start(dir);
    port.excite = 1;
    port.excitepos = e_start(dir);
    e_vec = [1 1 1]*exc_amp;
    e_vec(dir) = 0;
    e_propDir = [0 0 0];
    e_propDir(dir) = 1;
    exc_name = [PortNamePrefix 'port_excite_' num2str(portnr)];
    CSX = AddExcitation( CSX, exc_name, 0, e_vec, varargin{:});
    if modeFuncIsString
        CSX = SetExcitationWeight(CSX, exc_name, E_WG_func, LocalOrigin);
    else
        CSX = SetExcitationWeightFile(CSX, exc_name, E_WG_file, e_propDir, LocalOrigin);
    end
    CSX = AddBox( CSX, exc_name, prio, e_start, e_stop);
end

% voltage/current planes
m_start = start;
m_stop = stop;
m_start(dir) = stop(dir);

port.measplanepos = m_start(dir);
port.measplaneshift = abs(stop(dir) - start(dir));   % from the beginning of the port
port.U_filename = [PortNamePrefix 'port_ut' int2str(portnr)];
origin_arg = {};
if ~isempty(LocalOrigin)
    origin_arg = {'ModeOrigin', LocalOrigin};
end
if modeFuncIsString
    CSX = AddProbe(CSX, port.U_filename, 10, 'ModeFunction', E_WG_func, origin_arg{:});
else
    CSX = AddProbe(CSX, port.U_filename, 10, 'ModeFile', E_WG_file, origin_arg{:});
end
CSX = AddBox(CSX, port.U_filename, 0 ,m_start, m_stop);

port.I_filename = [PortNamePrefix 'port_it' int2str(portnr)];
if modeFuncIsString
    CSX = AddProbe(CSX, port.I_filename, 11, 'ModeFunction', H_WG_func, 'weight', dir_sign, origin_arg{:});
else
    CSX = AddProbe(CSX, port.I_filename, 11, 'ModeFile', H_WG_file, 'weight', dir_sign, origin_arg{:});
end
CSX = AddBox(CSX, port.I_filename, 0 ,m_start, m_stop);
