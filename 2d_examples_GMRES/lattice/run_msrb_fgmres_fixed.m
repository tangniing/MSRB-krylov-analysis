%RUN_MSRB_FGMRES_FIXED Train and test with prescribed POD tolerances.
% Edit these settings; rerunning the same configuration replaces its results.
% The full transcript is saved as workflow.txt and workflow.pdf.
% Enabled baselines use the same test parameters as fixed MSRB-FGMRES.
% Toggle SI-DSA and GMRES-DSA independently with the switches below.

fixed_rank_workflow_config = struct();
fixed_rank_workflow_config.N_training_s = 11;
fixed_rank_workflow_config.N_training_a = 11;
fixed_rank_workflow_config.pod_tolerances = [1e-2, 1e-2, 1e-2];
fixed_rank_workflow_config.normalize_snapshots = true;

% Retire converged training samples from subsequent POD levels.
fixed_rank_workflow_config.training_retirement_tol = 1e-11;
fixed_rank_workflow_config.drop_converged_training = true;

fixed_rank_workflow_config.N_test = 10;
fixed_rank_workflow_config.max_iter = 100;
fixed_rank_workflow_config.rho_gmres_tol = 1e-11;
fixed_rank_workflow_config.plot_reference_solution = false;
fixed_rank_workflow_config.compare_sweep = false;
fixed_rank_workflow_config.enable_projection_diagnostics = false;

fixed_rank_workflow_config.enable_sidsa = false;
fixed_rank_workflow_config.enable_gmres_dsa = false;

% The adaptive workflow provides both bounds for plot_figure_04_bounds.
fixed_rank_workflow_config.enable_bound_diagnostics = false;
fixed_rank_workflow_config.enable_nosweep_diagnostics = false;
fixed_rank_workflow_config.nosweep_reference_tol = 1e-13;
fixed_rank_workflow_config.nosweep_reference_max_iter = 200;

validateattributes(fixed_rank_workflow_config.pod_tolerances,{'numeric'}, ...
    {'vector','nonempty','real','finite','>',0,'<',1});

fixed_rank_workflow_config.total_aware_level = numel(fixed_rank_workflow_config.pod_tolerances);

% The shared offline and online scripts read this configuration name.
nosweep_workflow_config = fixed_rank_workflow_config;

nosweep_workflow_dir = fileparts(mfilename('fullpath'));
nosweep_workflow_previous_dir = pwd;
nosweep_workflow_previous_path = path;

nosweep_workflow_timer = tic;
addpath(fullfile(nosweep_workflow_dir,'rom'));
workflow_results_dir = nosweep_workflow_dir;

workflow_log_dir = fullfile(workflow_results_dir,'offline-results','worklogs');
workflow_latest_dir = workflow_log_dir;
workflow_driver = 'msrb_fgmres_fixed';
workflow_latest_file = fullfile(workflow_results_dir,'online-results','latest_fixed_rank.mat');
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
    validateattributes(nosweep_workflow_config.total_aware_level,{'numeric'}, ...
        {'real','finite','scalar','integer','positive'});

    nosweep_log_state.pod_tol = nosweep_workflow_config.pod_tolerances(1);
    nosweep_log_state.aware_level = nosweep_workflow_config.total_aware_level;
    cd(nosweep_workflow_dir);
    output_paths = create_sweep_free_experiment(workflow_results_dir,nosweep_workflow_config);
    experiment_name = output_paths.experiment_name;
    archive_dir = output_paths.offline;
    nosweep_log_state.archive_dir = archive_dir;
    nosweep_workflow_config.output_paths = output_paths;
    save(fullfile(archive_dir,'config.mat'),'nosweep_workflow_config','fixed_rank_workflow_config');
    fprintf('Experiment: %s\nData: %s\nOffline: %s\nOnline: %s\n', ...
        experiment_name,output_paths.data,output_paths.offline,output_paths.online);

    % Step 1: Set up the grid and assemble the material operators.
    fprintf('\n[1/3] Set up lattice discretization and material operators.\n');

    nosweep_stage_timer = tic;
    run(fullfile(nosweep_workflow_dir,'set_up_problem_and_discretization.m'));
    nosweep_stage_names(end+1,1) = "set_up_problem_and_discretization";
    nosweep_stage_seconds(end+1,1) = toc(nosweep_stage_timer);
    nosweep_workflow_config.setup_seconds = nosweep_stage_seconds(end);

    % Step 2: Use prescribed POD tolerances and build the TAR bases and reduced operators.
    fprintf('\n[2/3] Offline MSRB bases with prescribed POD tolerances.\n');

    nosweep_stage_timer = tic;
    run(fullfile(nosweep_workflow_dir,'offline_msrb_fgmres.m'));
    nosweep_stage_names(end+1,1) = "offline_msrb_fgmres";
    nosweep_stage_seconds(end+1,1) = toc(nosweep_stage_timer);

    % The trainer saves the authoritative timing, storage and model archives.

    % Step 3: Compare the enabled methods on the same online parameters.
    fprintf('\n[3/3] Online fixed MSRB-FGMRES and baseline tests.\n');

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

    fprintf('\nFixed-tolerance workflow completed in %.3f seconds.\n', ...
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
