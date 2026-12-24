% Train and test one fixed-POD MSRB-FCG model with CG and GMG-FCG baselines.
% Like isotropic diffusion run_msrb_fcg_fixed: prescribe tolerances, not basis dimensions.
% Compatible snapshots must already exist. Only one ROM is loaded online.

%% 1. Editable experiment settings
santo_root=fileparts(mfilename('fullpath'));
santo_config=struct();
santo_config.nelems=[80 80 80];
santo_config.snapshot_dir=fullfile(anisotropic_results_dir(),'data');
santo_config.output_root=anisotropic_results_dir(); % offline-results, online-results and worklogs live here.

santo_config.pod_tolerances=[1e-5,1e-5,1e-5]; % One tolerance per level; N_w follows the length.
santo_config.memory=2;
santo_config.baseline_memory=2;
santo_config.fine_preconditioner='zero';

% Match run_ad_msrb_fcg for a paired fixed/adaptive comparison.
santo_config.gmg_smoother='weighted-jacobi'; % Or 'symmetric-gauss-seidel'.
santo_config.gmg_jacobi_weight=2/3;

santo_config.validation_sample_count=10; % Energy diagnostics only; no adaptive rank search.
santo_config.validation_strategy='representative';
santo_config.active_tolerance=1e-10;
santo_config.fcg_batch_size=1;

santo_config.ntest=30;
santo_config.test_seed=10086;
santo_config.tol=1e-10;
santo_config.maxit=1000;
santo_config.reference_tol=1e-12;
santo_config.reference_maxit=5000;
santo_config.figure_sample=1;
santo_config.online_log_stride=1;

% Optional small-grid/batch settings without editing the entry.
if exist('santo_fixed_tolerance_overrides','var')
    santo_fields=fieldnames(santo_fixed_tolerance_overrides);
    for santo_k=1:numel(santo_fields)
        santo_config.(santo_fields{santo_k})=santo_fixed_tolerance_overrides.(santo_fields{santo_k});
    end
end

%% 2. Derive the fixed-POD configuration and validate before training
addpath(santo_root,fullfile(santo_root,'solvers'), ...
    fullfile(santo_root,'spatial_discretization'),fullfile(santo_root,'materials'));
validateattributes(santo_config.pod_tolerances,{'numeric'}, ...
    {'vector','nonempty','real','finite','>',0,'<',1});
santo_config.pod_tolerances=santo_config.pod_tolerances(:)';

santo_config.total_aware_level=numel(santo_config.pod_tolerances);
santo_config.offline_total_aware_level=santo_config.total_aware_level;

santo_config.update_mode='fixed';
santo_config.first_level_selection='fixed-pod';
santo_config.first_level_pod_tolerance=santo_config.pod_tolerances(1);
santo_config.eps_svd_initial=santo_config.pod_tolerances(1);
santo_config.alpha_svd=0.1; % Metadata only; fixed mode never tightens the tolerance.

santo_config.tau_rel=1e-4; % Metadata only; fixed mode does not check an energy target.
santo_config.tau_rel_growth=1;

santo_config.rank_selection='auto';
santo_config.rank_criterion='rom';
santo_config.rank_evaluator='incremental';
santo_config.compare_rank_evaluators=false;
santo_config.benchmark_repeats=1;

assert(isfolder(santo_config.snapshot_dir),'Compatible anisotropic diffusion snapshots are required.');
assert(strcmp(santo_config.fine_preconditioner,'zero'),'This entry uses pure Galerkin ROM.');

validateattributes(santo_config.nelems,{'numeric'},{'vector','numel',3,'integer','finite','>=',2});
validateattributes(santo_config.memory,{'numeric'},{'scalar','integer','finite','nonnegative'});
validateattributes(santo_config.baseline_memory,{'numeric'},{'scalar','integer','finite','>=',1});

validateattributes(santo_config.ntest,{'numeric'},{'scalar','integer','finite','positive'});
validateattributes(santo_config.maxit,{'numeric'},{'scalar','integer','finite','positive'});
validateattributes(santo_config.tol,{'numeric'},{'scalar','real','finite','>',0,'<',1});
validateattributes(santo_config.reference_tol,{'numeric'},{'scalar','real','finite','>',0,'<',santo_config.tol});
gmg_smoother_config(santo_config);
correction_rank_config(santo_config,anisotropic_fine_config(santo_config));

task='fixed_tolerance';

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
    fprintf('Fixed POD tolerances: %s; N_w=%d; t=%d; smoother=%s\n', ...
        mat2str(santo_config.pod_tolerances),santo_config.total_aware_level, ...
        santo_config.memory,santo_config.gmg_smoother);

    %% 3. Train a single fixed ROM and save offline costs and checkpoint
    c=santo_config;
    c.output_dir=offline_output;
    c.basis_dir=c.output_dir;

    fprintf('\n[1/2] offline_msrb_fcg\n');
    [off,production,wall]=train_variant(santo_root,c);

    costs=off.summary(:,{'level','fixed_pod_tolerance','rank','evaluation_count', ...
        'target_checked','target_met','evaluation_seconds','svd_seconds','operator_build_seconds'});
    costs.fcg_mean_seconds=off.summary.fcg_seconds/off.training_sample_count;
    write_paper_table(costs,fullfile(c.output_dir,'table9_offline_costs'));
    disp(costs);

    variants={struct('label','ROM-fixed','config',c,'ranks',off.ranks, ...
        'basis_files',{off.basis_files},'offline_seconds',production, ...
        'offline_wall_seconds',wall,'offline_costs',costs)};
    save(fullfile(c.output_dir,'workflow_costs.mat'),'production','wall','costs');
    clear off
    result=struct('task',task,'config',santo_config,'output_dir',output,'offline_output_dir',offline_output, ...
        'online_output_dir',output,'worklog',struct('txt',worklog.txt,'pdf',worklog.pdf),'variants',{variants});
    save(fullfile(offline_output,'workflow_summary.mat'),'result','-v7.3');

    %% 4. Online CG, GMG-FCG and fixed MSRB-FCG on shared test parameters
    % Share the measured A,b assembly. Reduced assembly/projection/solve/
    % reconstruction stay in solve time. CG failures retain actual elapsed time.
    fprintf('Online total = required GMG setup + solve. A,b assembly is reported separately.\n');
    fprintf('\n[2/2] online_msrb_fcg\n');
    santo_online_workflow=result;
    run(fullfile(santo_root,'online_msrb_fcg.m'));
    result.online=online_result;

    snapshot_costs=result.online.snapshot_costs;
    save(fullfile(offline_output,'snapshot_cost_accounting.mat'),'snapshot_costs');

    % isotropic diffusion-style per-level costs, normalized by the recorded mean CG total.
    baseline=result.online.average_performance.total_seconds(1);
    cost_percent=costs(:,{'level','fixed_pod_tolerance','rank','evaluation_seconds', ...
        'svd_seconds','operator_build_seconds','fcg_mean_seconds'});
    cost_percent{:,4:7}=100*cost_percent{:,4:7}/baseline;
    cost_percent.Properties.VariableNames(4:7)= ...
        {'evaluation_percent','basis_percent','operator_percent','fcg_mean_percent'};
    write_paper_table(cost_percent,fullfile(c.output_dir,'offline_cost_percent'));
    result.offline_cost_percent=cost_percent;
    result.offline_cost_baseline_seconds=baseline;
    save(fullfile(offline_output,'offline_cost_normalization.mat'),'baseline','cost_percent');

    save(fullfile(output,'workflow_summary.mat'),'result','-v7.3');
    fprintf('Mean CG time for offline normalization: %.9f s\n',baseline);
    disp(cost_percent);
    print_anisotropic_online_average(result.online.average_performance);
    anisotropic_workflow_worklog('finish',worklog);
    santo_fixed_tolerance_result=result;
    fprintf('Saved fixed-tolerance workflow to %s\n',output);
catch santo_error
    anisotropic_workflow_worklog('finish',worklog,santo_error);
    rethrow(santo_error);
end

% Release the offline training workspace before loading the online basis.
function [off,production,wall]=train_variant(root,chapter_config)
timer=tic;
run(fullfile(root,'offline_msrb_fcg.m'));
wall=toc(timer); off=offline_result;
production=wall-sum(off.summary.geometry_diagnostic_seconds) ...
    -sum(off.summary.rank_benchmark_seconds)-off.diagnostic_reporting_seconds;
assert(production>=0);
end
