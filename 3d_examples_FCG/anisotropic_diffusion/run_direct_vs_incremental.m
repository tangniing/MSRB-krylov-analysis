% Table 9: adaptive training and paired explicit-error / incremental Cholesky evaluation.
% Requires compatible snapshots; run generate_snapshot_anisotropic.m separately.

%% 1. Editable experiment settings
santo_root=fileparts(mfilename('fullpath'));
santo_config=struct();
santo_config.nelems=[80 80 80];       % Elements in x, y, z (512000 total).
santo_config.snapshot_dir=fullfile(anisotropic_results_dir(),'data');
santo_config.output_root=fullfile(anisotropic_results_dir(),'offline-results');

santo_config.total_aware_level=3;     % Number of learned ROM corrections, N_w.
santo_config.memory=2;               % FCG history length, t.
santo_config.baseline_memory=2;      % Keep the GMG-FCG baseline fixed.

% Adaptive rank search: targets (1e-4, 1e-3, 1e-2).
santo_config.tau_rel=1e-4;
santo_config.tau_rel_growth=10;
santo_config.eps_svd_initial=1e-1;
santo_config.alpha_svd=0.1;
santo_config.first_level_selection='tau-rel';
santo_config.update_mode='adaptive';

santo_config.validation_sample_count=10;
santo_config.validation_strategy='representative';
santo_config.active_tolerance=1e-10;

santo_config.rank_selection='auto';
santo_config.rank_criterion='rom';
santo_config.rank_evaluator='incremental';
santo_config.benchmark_repeats=3;    % Alternating order on identical frozen data.

% Settings saved with the bases for online evaluation.
santo_config.fine_preconditioner='zero';

santo_config.gmg_smoother='weighted-jacobi'; % Or 'symmetric-gauss-seidel'.
santo_config.gmg_jacobi_weight=2/3;

santo_config.ntest=30;
santo_config.test_seed=10086;
santo_config.tol=1e-10;
santo_config.maxit=1000;
santo_config.reference_tol=1e-13;
santo_config.reference_maxit=5000;
santo_config.figure_sample=1;

% Optional batch overrides; settings above remain the interactive defaults.
if exist('santo_cholesky_overrides','var')
    % Older configurations may include a sample grouping used by other workflows.
    santo_fields=setdiff(fieldnames(santo_cholesky_overrides),{'fcg_batch_size'},'stable');
    for santo_k=1:numel(santo_fields)
        santo_config.(santo_fields{santo_k})=santo_cholesky_overrides.(santo_fields{santo_k});
    end
end

%% 2. Validate the adaptive selection settings
addpath(santo_root,fullfile(santo_root,'solvers'), ...
    fullfile(santo_root,'spatial_discretization'),fullfile(santo_root,'materials'));

task='cholesky';

assert(isfolder(santo_config.snapshot_dir),'Compatible anisotropic diffusion snapshots are required.');
gmg_smoother_config(santo_config);
assert(santo_config.reference_tol<santo_config.tol);
assert(strcmp(santo_config.fine_preconditioner,'zero') && strcmp(santo_config.rank_criterion,'rom'));
assert(strcmp(santo_config.first_level_selection,'tau-rel') && strcmp(santo_config.update_mode,'adaptive'), ...
    'Paper adaptive workflows evaluate the target at every level, including Level 1.');
assert(strcmp(santo_config.rank_evaluator,'incremental'));

validateattributes(santo_config.ntest,{'numeric'},{'scalar','integer','positive'});
validateattributes(santo_config.baseline_memory,{'numeric'},{'scalar','integer','>=',1});

santo_config.compare_rank_evaluators=true;
santo_config.offline_total_aware_level=santo_config.total_aware_level;

output=fullfile(santo_config.output_root,['table_09_direct_vs_incremental_' datestr(now,'yyyymmdd_HHMMSS_FFF')]);
mkdir(output);

c=santo_config;
c.output_dir=fullfile(output,'ROM-adaptive','offline');
c.basis_dir=c.output_dir;
worklog=anisotropic_workflow_worklog('start',fullfile(output,'worklogs'),mfilename);
worklog.archive_dirs={output,c.output_dir};
try
    fprintf('Table 9 offline_msrb_fcg, %d repeats per selector.\n',c.benchmark_repeats);
    %% 3. Train one adaptive model and replay both selectors at each level
    [off,production,wall]=train_variant(santo_root,c);

    costs=off.summary(:,{'level','tau_rel_target','rank','evaluation_count', ...
        'target_checked','target_met','evaluation_seconds','svd_seconds','operator_build_seconds'});
    costs.fcg_mean_seconds=off.summary.fcg_seconds/off.training_sample_count;
    write_paper_table(costs,fullfile(c.output_dir,'table9_offline_costs'));
    disp(costs);

    if ~isempty(off.rank_benchmark)
        disp(off.rank_benchmark);
        write_paper_table(off.rank_benchmark,fullfile(c.output_dir,'table9_cholesky_ablation'));
    end

    variants={struct('label','ROM-adaptive','config',c,'ranks',off.ranks, ...
        'basis_files',{off.basis_files},'offline_seconds',production, ...
        'offline_wall_seconds',wall,'offline_costs',costs)};
    save(fullfile(c.output_dir,'workflow_costs.mat'),'production','wall','costs');
    clear off
    result=struct('task',task,'config',santo_config,'output_dir',output,'variants',{variants}, ...
        'worklog',struct('txt',worklog.txt,'pdf',worklog.pdf));

    %% Save the complete run without overwriting previous results
    save(fullfile(output,'workflow_summary.mat'),'result','-v7.3');
    santo_cholesky_result=result;
    fprintf('Saved %s workflow to %s\n',task,output);

catch santo_error
    anisotropic_workflow_worklog('finish',worklog,santo_error);
    rethrow(santo_error);
end
anisotropic_workflow_worklog('finish',worklog);

% Isolate the numerical stage: offline_msrb_fcg.m has its own script variables.
function [off,production,wall] = train_variant(root,chapter_config)
chapter_config.fcg_batch_size=1; % Advance one training sample at a time, as in the adaptive workflow.
timer=tic;
run(fullfile(root,'offline_msrb_fcg.m'));
wall=toc(timer); off=offline_result;

% Snapshot generation is external. Diagnostic replay never advances training.
production=wall-sum(off.summary.geometry_diagnostic_seconds) ...
    -sum(off.summary.rank_benchmark_seconds)-off.diagnostic_reporting_seconds;
assert(production>=0);
end
