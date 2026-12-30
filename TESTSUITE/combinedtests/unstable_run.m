function pass = unstable_run(varargin)
%pass = unstable_run(<key>, <value>, ...)
%
% A simulation whose fields overflow has to end with an error: the openEMS
% program with exit code 1, and with it RunOpenEMS, and without a message that
% the end criterion was reached. The same small box is run without the material
% with gain that makes the fields grow, too, which has to end without an error.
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
Sim_CSX  = 'unstable_run.xml';

cell_size = 1e-2;

CSX = InitCSX();
mesh.x = -5:5;
mesh.y = -5:5;
mesh.z = -5:5;
CSX = DefineRectGrid(CSX, cell_size, mesh);
CSX = AddExcitation(CSX, 'excitation', 0, [0 0 1]);
CSX = AddBox(CSX, 'excitation', 0, [0 0 -1], [0 0 1]);

Settings.LogFile = [Sim_Path '/openEMS.log'];
Settings.Silent  = 1;   % if the output is shown, too, RunOpenEMS does not see the exit code
test_path = pwd();
messages = {'', ''};
for n=1:2
    if (n==2)
        CSX = AddMaterial(CSX, 'gain');
        CSX = SetMaterialProperty(CSX, 'gain', 'Kappa', -0.5);
        CSX = AddBox(CSX, 'gain', 0, [-5 -5 -5], [5 5 5]);
    end
    FDTD = InitFDTD('NrTS', 500);
    FDTD = SetGaussExcite(FDTD, 1e9, 1e9);
    FDTD = SetBoundaryCond(FDTD, {'PEC','PEC','PEC','PEC','PEC','PEC'});
    WriteOpenEMS([Sim_Path '/' Sim_CSX], FDTD, CSX);
    try
        RunOpenEMS(Sim_Path, Sim_CSX, opt.openEMS_opts, Settings);
    catch err
        messages{n} = err.message;
    end
    cd(test_path);   % after an error RunOpenEMS leaves the simulation folder as the current one
end

pass = ts_check('stable: no error', isempty(messages{1}), 'got "%s"', messages{1});
exit_code_1 = ~isempty(regexp(messages{2}, 'error-code 1$', 'once'));
pass = ts_check('unstable: exit code 1', exit_code_1, 'got "%s"', messages{2}) && pass;
log = fileread(Settings.LogFile);   % of the last run, the unstable one
pass = ts_check('unstable: not reported as finished', isempty(strfind(log, 'reached after')), ...
                'log of %d characters', numel(log)) && pass;

pass = ts_finish(opt, mfilename, pass, Sim_Path);
end
