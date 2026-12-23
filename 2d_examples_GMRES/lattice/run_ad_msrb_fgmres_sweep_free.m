%RUN_AD_MSRB_FGMRES_SWEEP_FREE Run the complete lattice no-sweep POD workflow.
% Execute this script manually after placing training inputs in data/.
% Generate inputs first with generate_converged_snapshot_sidsa or the GMRES-DSA generator.
% Read data/*-Nx-Ny-trainN, where N = N_training_s * N_training_a below.
% workflow.txt/pdf are the latest finished run's complete MATLAB text log.
% Every run is also logged in offline-results/worklogs/ and its offline experiment folder.
% Online runs adaptive MSRB-FGMRES with optional baselines and bound diagnostics.
% Edit the settings below; rerunning the same configuration replaces its results.
% The offline stage creates the bases/operators used by the online stage
% in this same workspace. No additional basis-building script is needed.

% User settings (shared by offline training and online testing).
nosweep_workflow_config = struct();
nosweep_workflow_config.N_training_s = 11;       % Scattering samples
nosweep_workflow_config.N_training_a = 11;       % Absorption samples; total = s*a
nosweep_workflow_config.pod_tol_ini = 1e-1;      % Starting POD tolerance at every level
nosweep_workflow_config.normalize_snapshots = true; % Give each nonzero POD snapshot unit 2-norm

nosweep_workflow_config.total_aware_level = 3;   % Maximum number of aware levels
nosweep_workflow_config.residual_reduction_factor = 1e-3; % Level-1 contraction target
nosweep_workflow_config.residual_reduction_growth = 10; % tau_m = tau_1 * growth^(m-1)
nosweep_workflow_config.error_reduction_factor = 0.1;    % Multiply tol after a failed candidate

nosweep_workflow_config.N_test = 10;
nosweep_workflow_config.max_iter = 100;
nosweep_workflow_config.rho_gmres_tol = 1e-11;

nosweep_workflow_config.training_retirement_tol = 1e-11; % Relative training residual
nosweep_workflow_config.drop_converged_training = true;
nosweep_workflow_config.plot_reference_solution = false;
nosweep_workflow_config.compare_sweep = false; % Optional offline direct-defect comparison
nosweep_workflow_config.enable_projection_diagnostics = false;

% Independent online switches: true enables, false skips the corresponding work.
nosweep_workflow_config.enable_sidsa = true;             % SI-DSA baseline
nosweep_workflow_config.enable_gmres_dsa = true;         % GMRES-DSA baseline
nosweep_workflow_config.enable_bound_diagnostics = true; % Master switch for online bounds
nosweep_workflow_config.enable_nosweep_diagnostics = true; % No-sweep bounds within the master switch
nosweep_workflow_config.nosweep_reference_tol = 1e-13;
nosweep_workflow_config.nosweep_reference_max_iter = 200;

% Every level checks its target, starting the POD search at pod_tol_ini.
% Full-rank fallbacks without certification are explicitly reported.
% Converged samples leave subsequent levels; stop early when none remain.
nosweep_workflow_config.pod_selection_policy = 'all-levels-residual-reduction-v1';

nosweep_workflow_dir = fileparts(mfilename('fullpath'));
nosweep_workflow_previous_dir = pwd;
nosweep_workflow_previous_path = path;

nosweep_workflow_timer = tic;
addpath(fullfile(nosweep_workflow_dir,'rom'));
workflow_results_dir = nosweep_workflow_dir;

workflow_log_dir = fullfile(workflow_results_dir,'offline-results','worklogs');
workflow_latest_dir = workflow_log_dir;
workflow_driver = 'ad_msrb_fgmres_sweep_free';
workflow_latest_file = fullfile(workflow_results_dir,'online-results','latest_run.mat');
try
    nosweep_log_state = online_worklog('start', ...
        workflow_log_dir,workflow_driver);
catch nosweep_log_start_error
    path(nosweep_workflow_previous_path);
    rethrow(nosweep_log_start_error);
end
nosweep_log_state.latest_dir = workflow_latest_dir;
nosweep_workflow_error = [];
nosweep_stage_names = strings(0,1);
nosweep_stage_seconds = zeros(0,1);

try
    fprintf('Workflow configuration:\n');
    disp(nosweep_workflow_config);
    validateattributes(nosweep_workflow_config.N_training_s,{'numeric'}, ...
        {'real','finite','scalar','integer','>=',2});
    validateattributes(nosweep_workflow_config.N_training_a,{'numeric'}, ...
        {'real','finite','scalar','integer','>=',2});
    validateattributes(nosweep_workflow_config.pod_tol_ini,{'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1});
    validateattributes(nosweep_workflow_config.total_aware_level,{'numeric'}, ...
        {'real','finite','scalar','integer','positive'});
    nosweep_workflow_config.residual_reduction_factors = residual_reduction_schedule( ...
        nosweep_workflow_config.residual_reduction_factor, ...
        nosweep_workflow_config.residual_reduction_growth, ...
        nosweep_workflow_config.total_aware_level);
    validateattributes(nosweep_workflow_config.training_retirement_tol,{'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1});
    validateattributes(nosweep_workflow_config.drop_converged_training,{'logical'},{'scalar'});
    validateattributes(nosweep_workflow_config.error_reduction_factor,{'numeric'}, ...
        {'real','finite','scalar','>',0,'<',1});

    nosweep_log_state.pod_tol = nosweep_workflow_config.pod_tol_ini;
    nosweep_log_state.aware_level = nosweep_workflow_config.total_aware_level;
    cd(nosweep_workflow_dir);
    output_paths = create_sweep_free_experiment(workflow_results_dir,nosweep_workflow_config);
    experiment_name = output_paths.experiment_name;
    archive_dir = output_paths.offline;
    nosweep_log_state.archive_dir = archive_dir;
    nosweep_workflow_config.output_paths = output_paths;
    save(fullfile(archive_dir,'config.mat'),'nosweep_workflow_config');
    fprintf('Experiment: %s\nData: %s\nOffline: %s\nOnline: %s\n', ...
        experiment_name,output_paths.data,output_paths.offline,output_paths.online);

    % Step 1: Set up the grid and assemble the material operators.
    fprintf('\n[1/3] Set up lattice discretization and material operators.\n');

    nosweep_stage_timer = tic;
    run(fullfile(nosweep_workflow_dir,'set_up_problem_and_discretization.m'));
    nosweep_stage_names(end+1,1) = "set_up_problem_and_discretization";
    nosweep_stage_seconds(end+1,1) = toc(nosweep_stage_timer);
    nosweep_workflow_config.setup_seconds = nosweep_stage_seconds(end);

    % Step 2: Select POD tolerances adaptively and build the TAR bases and reduced operators.
    fprintf('\n[2/3] Offline TAR bases and no-sweep POD tolerance selection.\n');

    nosweep_stage_timer = tic;
    run(fullfile(nosweep_workflow_dir,'offline_msrb_fgmres.m'));
    nosweep_stage_names(end+1,1) = "offline_msrb_fgmres";
    nosweep_stage_seconds(end+1,1) = toc(nosweep_stage_timer);

    % The trainer saves the authoritative timing, storage and model archives.

    % Step 3: Test the ROM and whichever comparisons/diagnostics are enabled.
    fprintf('\n[3/3] Online adaptive MSRB-FGMRES and enabled baselines/bounds.\n');

    nosweep_stage_timer = tic;
    run(fullfile(nosweep_workflow_dir,'online_msrb_fgmres.m'));
    nosweep_stage_names(end+1,1) = "online_msrb_fgmres";
    nosweep_stage_seconds(end+1,1) = toc(nosweep_stage_timer);

    % Stage wall times include reporting and diagnostics; production totals are separate.
    nosweep_stage_timing = table(nosweep_stage_names,nosweep_stage_seconds, ...
        'VariableNames',{'stage','seconds'});
    nosweep_workflow_wall_seconds = toc(nosweep_workflow_timer);
    writetable(nosweep_stage_timing,fullfile(archive_dir,'workflow_stage_times.txt'), ...
        'Delimiter','tab');
    save(fullfile(archive_dir,'workflow_timing.mat'), ...
        'nosweep_stage_timing','nosweep_workflow_wall_seconds','offline_totals','rank_summary', ...
        'offline_time_breakdown','storage_by_level','storage_summary','write_time_by_level');

    fprintf('\nNo-sweep workflow completed in %.3f seconds.\n', ...
        toc(nosweep_workflow_timer));

    % Publish the latest completed results only after all stage writes succeed.
    latest_tmp = fullfile(archive_dir,'latest_run.tmp.mat');
    save(latest_tmp,'experiment_name');
    movefile(latest_tmp,workflow_latest_file,'f');
    fprintf('Results: %s\n',archive_dir);
catch nosweep_workflow_error
    % Finalize the diary and PDF before rethrowing the original failure.
end

fprintf('\nCompleted stage times (seconds):\n');
nosweep_stage_timing = table(nosweep_stage_names,nosweep_stage_seconds, ...
    'VariableNames',{'stage','seconds'});
disp(nosweep_stage_timing);
fprintf('Workflow wall time before log export: %.3f seconds.\n', ...
    toc(nosweep_workflow_timer));
try
    nosweep_log_state = online_worklog('finish',nosweep_log_state,nosweep_workflow_error);
catch nosweep_log_finish_error
    % Reporting must not prevent restoration or mask the original error.
    warning('nosweep:WorklogFinish','Log finalization failed: %s', ...
        nosweep_log_finish_error.message);
end

if isfield(nosweep_workflow_config,'output_paths')
    nosweep_workflow_config = rmfield(nosweep_workflow_config,'output_paths');
end
cd(nosweep_workflow_previous_dir);
path(nosweep_workflow_previous_path);
if ~isempty(nosweep_workflow_error)
    rethrow(nosweep_workflow_error);
end
