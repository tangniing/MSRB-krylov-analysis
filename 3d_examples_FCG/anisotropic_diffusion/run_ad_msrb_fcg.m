% Adaptive-only anisotropic diffusion ROM workflow: CG, GMG-FCG, and AD-MSRB-FCG.
% No loose/tight fixed-POD training or basis loading.
% Requires compatible snapshots; run generate_snapshot_anisotropic.m separately.

%% 1. Shared experiment settings in setup_anisotropic_fcg.m
santo_root=fileparts(mfilename('fullpath'));
santo_config=setup_anisotropic_fcg();

% Optional batch overrides for this workflow.
if exist('santo_test_adaptive_overrides','var')
    santo_fields=fieldnames(santo_test_adaptive_overrides);
    for santo_k=1:numel(santo_fields)
        santo_config.(santo_fields{santo_k})=santo_test_adaptive_overrides.(santo_fields{santo_k});
    end
end

%% 2. Validate settings and create an independent output directory
addpath(santo_root,fullfile(santo_root,'solvers'), ...
    fullfile(santo_root,'spatial_discretization'),fullfile(santo_root,'materials'));

task='test_adaptive';

assert(isfolder(santo_config.snapshot_dir),'Compatible anisotropic diffusion snapshots are required.');
gmg_smoother_config(santo_config);
assert(santo_config.reference_tol<santo_config.tol);
assert(strcmp(santo_config.fine_preconditioner,'zero') && strcmp(santo_config.rank_criterion,'rom'));
assert(strcmp(santo_config.first_level_selection,'tau-rel') && strcmp(santo_config.update_mode,'adaptive'), ...
    'Paper adaptive workflows evaluate the target at every level, including Level 1.');
assert(strcmp(santo_config.rank_evaluator,'incremental'));

validateattributes(santo_config.ntest,{'numeric'},{'scalar','integer','positive'});
validateattributes(santo_config.baseline_memory,{'numeric'},{'scalar','integer','>=',1});
santo_config.offline_total_aware_level=santo_config.total_aware_level;

run_name=[mfilename '_' datestr(now,'yyyymmdd_HHMMSS_FFF')];
run_stem=run_name; run_repeat=1;
while isfolder(fullfile(santo_config.output_root,'offline-results',run_name)) || ...
        isfolder(fullfile(santo_config.output_root,'online-results',run_name))
    run_repeat=run_repeat+1; run_name=sprintf('%s_%d',run_stem,run_repeat);
end

offline_output=fullfile(santo_config.output_root,'offline-results',run_name);
output=fullfile(santo_config.output_root,'online-results',run_name);
mkdir(offline_output); mkdir(output);
save(fullfile(offline_output,'config.mat'),'santo_config');
save(fullfile(output,'config.mat'),'santo_config');

worklog=anisotropic_workflow_worklog('start',fullfile(santo_config.output_root,'offline-results','worklogs'),run_name);
worklog.archive_dirs={offline_output,output};
try
    fprintf('Adaptive targets: %s; N_w=%d; t=%d; smoother=%s\n', ...
        mat2str(santo_config.tau_rel*santo_config.tau_rel_growth.^(0:santo_config.total_aware_level-1)), ...
        santo_config.total_aware_level,santo_config.memory,santo_config.gmg_smoother);

    %% 3. Train one adaptive ROM and export its offline costs
    c=santo_config;
    c.output_dir=offline_output;
    c.basis_dir=c.output_dir;

    fprintf('\n[1/2] offline_msrb_fcg\n');
    [off,production,wall]=train_variant(santo_root,c);

    costs=off.summary(:,{'level','tau_rel_target','expansion_pod_tolerance','rank','evaluation_count', ...
        'target_checked','target_met','evaluation_seconds','svd_seconds','operator_build_seconds'});
    costs.fcg_mean_seconds=off.summary.fcg_seconds/off.training_sample_count;
    write_paper_table(costs,fullfile(c.output_dir,'table9_offline_costs'));
    disp(costs);

    if ~isempty(off.rank_benchmark)
        write_paper_table(off.rank_benchmark,fullfile(c.output_dir,'table9_cholesky_ablation'));
    end

    variants={struct('label','ROM-adaptive','config',c,'ranks',off.ranks, ...
        'basis_files',{off.basis_files},'offline_seconds',production, ...
        'offline_wall_seconds',wall,'offline_costs',costs)};
    save(fullfile(c.output_dir,'workflow_costs.mat'),'production','wall','costs');
    clear off
    result=struct('task',task,'config',santo_config,'output_dir',output,'offline_output_dir',offline_output, ...
            'online_output_dir',output,'worklog',struct('txt',worklog.txt,'pdf',worklog.pdf),'variants',{variants});

    % Retain the trained model even if reference verification stops the online stage.
    save(fullfile(offline_output,'workflow_summary.mat'),'result','-v7.3');

    %% 4. Compare CG, GMG-FCG and the adaptive ROM on shared test parameters
    % Only this ROM's bases are loaded. Iteration histories and timing are exported.
    fprintf('\n[2/2] online_msrb_fcg\n');
    santo_online_workflow=result;
    run(fullfile(santo_root,'online_msrb_fcg.m'));
    result.online=online_result;

    snapshot_costs=result.online.snapshot_costs;
    save(fullfile(offline_output,'snapshot_cost_accounting.mat'),'snapshot_costs');

    % Keep normalized offline costs with the basis and selection diagnostics.
    baseline=result.online.average_performance.total_seconds(1);
    cost_percent=costs(:,{'level','expansion_pod_tolerance','rank','evaluation_seconds', ...
        'svd_seconds','operator_build_seconds','fcg_mean_seconds'});
    cost_percent{:,4:7}=100*cost_percent{:,4:7}/baseline;
    cost_percent.Properties.VariableNames(4:7)= ...
        {'evaluation_percent','basis_percent','operator_percent','fcg_mean_percent'};
    write_paper_table(cost_percent,fullfile(offline_output,'offline_cost_percent'));
    result.offline_cost_percent=cost_percent;
    result.offline_cost_baseline_seconds=baseline;
    save(fullfile(offline_output,'offline_cost_normalization.mat'),'baseline','cost_percent');
    fprintf('Mean CG time for offline normalization: %.9f s\n',baseline);
    disp(cost_percent);

    %% Save the complete run without overwriting previous results
    save(fullfile(output,'workflow_summary.mat'),'result','-v7.3');
    print_anisotropic_online_average(result.online.average_performance);
    anisotropic_workflow_worklog('finish',worklog);
    santo_test_adaptive_result=result;
    fprintf('Saved %s workflow to %s\n',task,output);

catch santo_error
    anisotropic_workflow_worklog('finish',worklog,santo_error);
    rethrow(santo_error);
end

% Isolate the numerical stage so its script variables cannot alter this workflow.
function [off,production,wall] = train_variant(root,chapter_config)
timer=tic;
run(fullfile(root,'offline_msrb_fcg.m'));
wall=toc(timer); off=offline_result;

% Snapshot solves are charged separately by online_anisotropic_diffusion for N_BE.
% This timer measures ROM training; diagnostic replay never advances training.
production=wall-sum(off.summary.geometry_diagnostic_seconds) ...
    -sum(off.summary.rank_benchmark_seconds)-off.diagnostic_reporting_seconds;
assert(production>=0);
end
