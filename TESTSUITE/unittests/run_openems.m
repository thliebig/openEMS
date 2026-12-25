function pass = run_openems(varargin)
%pass = run_openems(<key>, <value>, ...)
%
% Check when RunOpenEMS raises an error: not after a setup without a simulation
% (--no-simulation), but after a setup that failed.
%
% See ts_options for the accepted options.
%
% openEMS testsuite
% -----------------
%
% See also run_testsuite, ts_options

% the shared check helpers, also when this test is run on its own
addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))), 'helperscripts'));

opt = ts_options(varargin{:});

Sim_Path = ts_sim_path(mfilename('fullpath'));
Settings.LogFile = [Sim_Path '/openEMS.log'];
Settings.Silent = 1;   % the exit code gets lost when the output is shown and logged

err = run_setup(Sim_Path, 0:10, Settings);
pass = ts_check('setup without a simulation', isempty(err), 'error: "%s", expected none', err);

err = run_setup(Sim_Path, [0 1], Settings);   % too few mesh lines
pass = ts_check('failed setup', ~isempty(strfind(err, 'error-code')), 'error: "%s"', err) && pass;

pass = ts_finish(opt, mfilename, pass, Sim_Path);
end


function err = run_setup(Sim_Path, x_lines, Settings)
% the error of a run with --no-simulation, '' if there is none
FDTD = InitFDTD('NrTS', 10);
FDTD = SetGaussExcite(FDTD, 1e9, 1e9);
FDTD = SetBoundaryCond(FDTD, {'PEC','PEC','PEC','PEC','PEC','PEC'});
CSX = InitCSX();
mesh.x = x_lines;
mesh.y = 0:10;
mesh.z = 0:10;
CSX = DefineRectGrid(CSX, 1e-3, mesh);
WriteOpenEMS([Sim_Path '/setup.xml'], FDTD, CSX);
err = '';
folder = pwd;
try
    RunOpenEMS(Sim_Path, 'setup.xml', '--no-simulation', Settings);
catch e
    err = e.message;
    cd(folder);   % RunOpenEMS changed to Sim_Path
end
end
