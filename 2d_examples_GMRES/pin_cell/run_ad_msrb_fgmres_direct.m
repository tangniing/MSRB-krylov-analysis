%RUN_AD_MSRB_FGMRES_DIRECT Direct-defect offline POD selection and online MSRB-FGMRES.
% Uses the same count-tagged snapshots and discretization as run_ad_msrb_fgmres_sweep_free.
% At each level draw evaluation_sample_count active parameters without replacement;
% keep this subset fixed across all candidate tolerances at that level.
% All active samples still enter snapshot generation, SVD and Arnoldi updates.
% Online uses the bases/operators trained in this run. Evaluation sweeps are offline costs.

% User settings.
epsilon_workflow_config = struct();
epsilon_workflow_config.N_training_s = 7;
epsilon_workflow_config.N_training_a = 7;
epsilon_workflow_config.normalize_snapshots = true;

epsilon_workflow_config.total_aware_level = 2;
epsilon_workflow_config.residual_reduction_factor = 1e-2;
epsilon_workflow_config.residual_reduction_growth = 1;
epsilon_workflow_config.error_reduction_factor = 0.1;
epsilon_workflow_config.evaluation_sample_count = 10; % Direct evaluation in Tables 1 and 2.
epsilon_workflow_config.evaluation_seed = 10086; % Reproducible per-level draws

epsilon_workflow_config.training_retirement_tol = 1e-11;
epsilon_workflow_config.drop_converged_training = true;

% Online settings (the same defaults as run_ad_msrb_fgmres_sweep_free).
epsilon_workflow_config.N_test = 10;
epsilon_workflow_config.max_iter = 50;
epsilon_workflow_config.rho_gmres_tol = 1e-11;
epsilon_workflow_config.plot_reference_solution = false;

epsilon_workflow_config.enable_sidsa = false;
epsilon_workflow_config.enable_gmres_dsa = false;
epsilon_workflow_config.enable_bound_diagnostics = false;
epsilon_workflow_config.enable_nosweep_diagnostics = false;
epsilon_workflow_config.enable_online_reduction_check = true; % Compare each ROM step's residual ratio with its offline target.

% Internal strategy settings.
epsilon_workflow_config.pod_selection_method = 'epsilon';
epsilon_workflow_config.pod_tol_ini = 1e-1; % Search seed; every level selects its own tolerance

epsilon_workflow_dir = fileparts(mfilename('fullpath'));
epsilon_previous_dir = pwd;
epsilon_previous_path = path;

epsilon_workflow_timer = tic;
addpath(fullfile(epsilon_workflow_dir,'rom'));
workflow_results_dir = epsilon_workflow_dir;

epsilon_log_dir = fullfile(workflow_results_dir,'offline-results','worklogs','direct');
try
    epsilon_log_state = online_worklog('start',epsilon_log_dir,'ad_msrb_fgmres_direct');
catch epsilon_start_error
    path(epsilon_previous_path);
    rethrow(epsilon_start_error);
end
epsilon_log_state.latest_dir = epsilon_log_dir;
epsilon_workflow_error = [];
try
    validateattributes(epsilon_workflow_config.N_training_s,{'numeric'}, ...
        {'scalar','integer','finite','real','>=',2});
    validateattributes(epsilon_workflow_config.N_training_a,{'numeric'}, ...
        {'scalar','integer','finite','real','>=',2});
    validateattributes(epsilon_workflow_config.pod_tol_ini,{'numeric'}, ...
        {'scalar','finite','real','>',0,'<',1});
    validateattributes(epsilon_workflow_config.error_reduction_factor,{'numeric'}, ...
        {'scalar','finite','real','>',0,'<',1});
    validateattributes(epsilon_workflow_config.evaluation_sample_count,{'numeric'}, ...
        {'scalar','integer','finite','real','positive'});
    validateattributes(epsilon_workflow_config.evaluation_seed,{'numeric'}, ...
        {'scalar','integer','finite','real','>=',0,'<=',2^32-1});
    validateattributes(epsilon_workflow_config.N_test,{'numeric'}, ...
        {'scalar','integer','finite','real','positive'});
    validateattributes(epsilon_workflow_config.enable_online_reduction_check,{'logical'},{'scalar'});
    validateattributes(epsilon_workflow_config.max_iter,{'numeric'}, ...
        {'scalar','integer','finite','real','positive'});
    validateattributes(epsilon_workflow_config.rho_gmres_tol,{'numeric'}, ...
        {'scalar','finite','real','>',0,'<',1});
    epsilon_workflow_config.residual_reduction_factors = residual_reduction_schedule( ...
        epsilon_workflow_config.residual_reduction_factor, ...
        epsilon_workflow_config.residual_reduction_growth, ...
        epsilon_workflow_config.total_aware_level);
    fprintf('Direct-defect offline/online workflow configuration:\n');
    disp(epsilon_workflow_config);
    cd(epsilon_workflow_dir);
    epsilon_paths = create_sweep_free_experiment(workflow_results_dir,epsilon_workflow_config);
    epsilon_workflow_config.output_paths = epsilon_paths;
    epsilon_log_state.archive_dir = epsilon_paths.offline;
    save(fullfile(epsilon_paths.offline,'config.mat'),'epsilon_workflow_config');
    fprintf('Experiment: %s\nOffline results: %s\nOnline results: %s\n', ...
        epsilon_paths.experiment_name,epsilon_paths.offline,epsilon_paths.online);
    [epsilon_workflow_config,epsilon_stage_timing] = run_epsilon_stages( ...
        epsilon_workflow_dir,epsilon_workflow_config);
    save(fullfile(epsilon_paths.offline,'config.mat'),'epsilon_workflow_config','-append');
    epsilon_workflow_wall_seconds = toc(epsilon_workflow_timer);
    writetable(epsilon_stage_timing,fullfile(epsilon_paths.offline,'workflow_stage_times.txt'), ...
        'Delimiter','tab');
    save(fullfile(epsilon_paths.offline,'workflow_timing.mat'), ...
        'epsilon_stage_timing','epsilon_workflow_wall_seconds');
    epsilon_paths = publish_sweep_free_experiment(epsilon_paths);
    epsilon_workflow_config.output_paths = epsilon_paths;
    epsilon_log_state.archive_dir = epsilon_paths.offline;
    experiment_name = epsilon_paths.experiment_name;
    epsilon_latest_tmp = fullfile(epsilon_paths.offline,'latest_epsilon_run.tmp.mat');
    save(epsilon_latest_tmp,'experiment_name');
    movefile(epsilon_latest_tmp,fullfile(workflow_results_dir,'online-results','latest_epsilon_run.mat'),'f');
    fprintf('\nDirect-defect offline/online workflow completed in %.3f seconds.\n',epsilon_workflow_wall_seconds);
    disp(epsilon_stage_timing);
catch epsilon_workflow_error
    % Export the log before restoring the caller's directory/path and rethrowing.
end
try
    online_worklog('finish',epsilon_log_state,epsilon_workflow_error);
catch epsilon_finish_error
    warning('epsilon:WorklogFinish','Log finalization failed: %s',epsilon_finish_error.message);
end
cd(epsilon_previous_dir);
path(epsilon_previous_path);
if ~isempty(epsilon_workflow_error)
    rethrow(epsilon_workflow_error);
end

function [config,stage_timing] = run_epsilon_stages(project_dir,config)
% Both shared scripts use the same local workspace and the freshly trained model.
fprintf('\n[1/3] Set up pin-cell discretization and material operators.\n');

stage_timer = tic;
run(fullfile(project_dir,'set_up_problem_and_discretization.m'));
epsilon_setup_seconds = toc(stage_timer);
config.setup_seconds = epsilon_setup_seconds;
nosweep_workflow_config = config; %#ok<NASGU> Read by the shared scripts below.
fprintf('\n[2/3] Offline TAR bases and direct-defect POD tolerance selection.\n');

stage_timer = tic;
run(fullfile(project_dir,'offline_msrb_fgmres.m'));
epsilon_offline_seconds = toc(stage_timer);
fprintf('\n[3/3] Online tests using the directly selected ROM bases.\n');

stage_timer = tic;
run(fullfile(project_dir,'online_msrb_fgmres.m'));
epsilon_online_seconds = toc(stage_timer);
if config.enable_online_reduction_check
    targets = config.residual_reduction_factors(1:total_aware_level_rom);
    report_online_reductions(online_dir,residual_history_gmres_tar,gmres_results.iterations,targets);
end
stage_timing = table(["set_up_problem_and_discretization"; ...
    "offline_msrb_fgmres";"online_msrb_fgmres"], ...
    [epsilon_setup_seconds;epsilon_offline_seconds;epsilon_online_seconds], ...
    'VariableNames',{'stage','seconds'});
end
