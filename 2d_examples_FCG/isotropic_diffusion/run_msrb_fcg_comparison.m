%RUN_MSRB_FCG_COMPARISON Train/test adaptive, fixed, or both ROM configurations.
% Both mode shares assembly, GMG setup and references in one online experiment.
% Edit this block, then Run. Single modes retain the newest completed matching run.
% Both mode uses offline-results/online-results with compare- prefixed names.
% Generate compatible snapshots once, or point snapshot_dir to existing data.

adaptive_workflow_config = struct();

% Select 'adaptive', 'fixed', or 'both'. Both uses one shared online comparison.
adaptive_workflow_config.run_mode = 'both';

% Fixed mode: one POD cutoff per ROM level (standard SVD).
adaptive_workflow_config.pod_tolerances = [1e-3 1e-3];

% Both-mode timing: warm up every solver, rotate execution order, report medians.
adaptive_workflow_config.online_timing_repeats = 1;
adaptive_workflow_config.online_warmup = false;

adaptive_workflow_config.nelems = [80 80 80];

% GMG baseline and ROM fallback: 'weighted-jacobi' or 'symmetric-gauss-seidel'.
adaptive_workflow_config.gmg_smoother = 'symmetric-gauss-seidel';
adaptive_workflow_config.gmg_jacobi_weight = 2/3; % Used only for weighted-jacobi.

adaptive_workflow_config.parameter_bounds = [2 3;2 3]; % Rows: [mu1_min mu1_max; mu2_min mu2_max].

% Use snapshots generated for this same domain; this setting also controls online sampling.
adaptive_workflow_config.snapshot_dir = fullfile(isotropic_results_dir(),'data','unshifted-box2-3','grid80x80x80');

adaptive_workflow_config.total_aware_level = 2;
adaptive_workflow_config.memory = 2;

% Evaluation set for checking tau_rel at every level, including level 1.
% Select at most this many active training samples; 121 checks the full initial set.
% If fewer samples remain active, use all of them. This is separate from ntest.
adaptive_workflow_config.evaluation_sample_count = 10;
adaptive_workflow_config.validation_strategy = 'representative';

% Every level, including level 1, selects its ROM rank using tau_rel.
adaptive_workflow_config.first_level_selection = 'tau-rel';

% Tighten the POD search seed by alpha_svd until the ROM energy target passes.
adaptive_workflow_config.eps_svd_initial = 1e-1;
adaptive_workflow_config.tau_rel = 1e-4; % Level-1 target
adaptive_workflow_config.tau_rel_growth = 10; % tau_m = tau_1 * growth^(m-1)
adaptive_workflow_config.alpha_svd = 0.1;
adaptive_workflow_config.active_tolerance = 1e-10; % Relative training residual for retirement.

adaptive_workflow_config.pod_metric = 'euclidean';

% POD decomposition: 'standard' uses svd(S,'econ'); 'randomized' grows a sketch.
% Randomized mode currently supports Euclidean, pure-ROM, all-level adaptive selection.
adaptive_workflow_config.svd_method = 'standard';

% All online methods use the same parameters and 2-norm stopping rule.
adaptive_workflow_config.ntest = 30;
adaptive_workflow_config.test_seed = 10086;
adaptive_workflow_config.tol = 1e-10;
adaptive_workflow_config.maxit = 1000;
adaptive_workflow_config.reference_tol = 1e-13;
adaptive_workflow_config.reference_maxit = 5000;
adaptive_workflow_config.save_solution_fields = true; % Enable for 3-D solution plots.

% Optional batch overrides; the ordinary entry keeps its editable defaults above.
if exist('poi_adaptive_overrides','var')
    override_fields=fieldnames(poi_adaptive_overrides);
    for override_index=1:numel(override_fields)
        override_field=override_fields{override_index};
        adaptive_workflow_config.(override_field)=poi_adaptive_overrides.(override_field);
    end
end

assert(ismember(char(adaptive_workflow_config.run_mode),{'adaptive','fixed','both'}), ...
    'run_mode must be adaptive, fixed, or both.');

if strcmp(adaptive_workflow_config.run_mode,'both')
    paired_previous_path=path;
    try
        addpath(fullfile(fileparts(mfilename('fullpath')),'solvers'));
        adaptive_workflow_result=run_isotropic_paired_workflow(adaptive_workflow_config);
    catch paired_error
        path(paired_previous_path);
        rethrow(paired_error);
    end
    path(paired_previous_path);
    return;
end

adaptive_workflow_config.update_mode = char(adaptive_workflow_config.run_mode);
if strcmp(adaptive_workflow_config.update_mode,'fixed')
    adaptive_workflow_config.svd_method='standard';
end

% Complete workflow: configuration, offline/online stages, reports and retention.
% The numerical stage scripts read poi_workflow_config from this workspace.
poi_workflow_config = adaptive_workflow_config;
workflow_previous_path = path;
workflow_previous_directory = pwd;
workflow_caller_variables = who;
try
    workflow_root = fileparts(mfilename('fullpath'));
    addpath(workflow_root,fullfile(workflow_root,'solvers'), ...
        fullfile(workflow_root,'spatial_discretization'),fullfile(workflow_root,'materials'));

    poi_workflow_config.model_definition = isotropic_config_model(poi_workflow_config);
    gmg_smoother_config(poi_workflow_config);

    assert(ismember(poi_workflow_config.update_mode,{'adaptive','fixed'}), ...
        'Select adaptive or fixed mode.');
    if strcmp(poi_workflow_config.update_mode,'fixed')
        validateattributes(poi_workflow_config.pod_tolerances,{'numeric'}, ...
            {'vector','nonempty','real','finite','>',0,'<',1});
        poi_workflow_config.pod_tolerances = poi_workflow_config.pod_tolerances(:)';

        poi_workflow_config.total_aware_level = numel(poi_workflow_config.pod_tolerances);
        poi_workflow_config.eps_svd_initial = poi_workflow_config.pod_tolerances(1);
        poi_workflow_config.first_level_pod_tolerance = poi_workflow_config.pod_tolerances(1);
        poi_workflow_config.tau_rel = 1e-3; % Unused by fixed POD selection; retained in basis metadata.
        poi_workflow_config.tau_rel_growth = 1;
        poi_workflow_config.alpha_svd = 0.1;
    else
        % The origin workflow fixes level 1; the default validates every level.
        if ~isfield(poi_workflow_config,'eps_svd_initial')
            poi_workflow_config.eps_svd_initial = 1e-2;
        end
        if ~isfield(poi_workflow_config,'first_level_selection')
            poi_workflow_config.first_level_selection = 'tau-rel';
        end
        assert(ismember(poi_workflow_config.first_level_selection,{'tau-rel','fixed-pod'}), ...
            'first_level_selection must be tau-rel or fixed-pod.');
        if strcmp(poi_workflow_config.first_level_selection,'fixed-pod')
            poi_workflow_config.first_level_pod_tolerance = poi_workflow_config.eps_svd_initial;
        elseif isfield(poi_workflow_config,'first_level_pod_tolerance')
            poi_workflow_config = rmfield(poi_workflow_config,'first_level_pod_tolerance');
        end
    end

    if ~isfield(poi_workflow_config,'tau_rel_growth')
        poi_workflow_config.tau_rel_growth = 5;
    end

    poi_workflow_config.tau_rel_schedule = isotropic_tau_schedule( ...
        poi_workflow_config.tau_rel,poi_workflow_config.tau_rel_growth, ...
        poi_workflow_config.total_aware_level);
    poi_workflow_config.offline_total_aware_level = poi_workflow_config.total_aware_level;
    poi_workflow_config.fine_preconditioner = 'zero';
    validateattributes(poi_workflow_config.evaluation_sample_count,{'numeric'}, ...
        {'scalar','integer','positive','finite'});

    % Both numerical stages use this internal name for the evaluation-set size.
    poi_workflow_config.validation_sample_count = poi_workflow_config.evaluation_sample_count;

    poi_workflow_config.rank_selection = 'auto';
    poi_workflow_config.rank_criterion = 'rom';
    poi_workflow_config.rank_evaluator = 'incremental';
    poi_workflow_config.compare_rank_evaluators = false;

    % Validate decomposition and selection compatibility before creating output directories.
    workflow_svd_config = isotropic_svd_config(poi_workflow_config);
    workflow_rank_config = correction_rank_config(poi_workflow_config,isotropic_fine_config(poi_workflow_config));

    validateattributes(poi_workflow_config.nelems,{'numeric'}, ...
        {'vector','numel',3,'integer','finite','>=',2});
    validateattributes(poi_workflow_config.total_aware_level,{'numeric'}, ...
        {'scalar','integer','finite','positive'});
    validateattributes(poi_workflow_config.ntest,{'numeric'},{'scalar','integer','finite','positive'});
    validateattributes(poi_workflow_config.maxit,{'numeric'},{'scalar','integer','finite','positive'});
    validateattributes(poi_workflow_config.tol,{'numeric'},{'scalar','finite','>',0,'<',1});
    assert(poi_workflow_config.reference_tol < poi_workflow_config.tol, ...
        'The energy-history reference solve must be tighter than the solver tolerance.');

    % Use a fresh directory until completion, then prune older identical configurations.
    workflow_output_root = isotropic_results_dir();
    if isfield(poi_workflow_config,'output_root')
        workflow_output_root = poi_workflow_config.output_root;
    end
    workflow_grid_tag = sprintf('%dx%dx%d',poi_workflow_config.nelems);

    if strcmp(poi_workflow_config.update_mode,'adaptive')
        workflow_tag_format = 'auto-start%g-rel%g-growth%g';
        if strcmp(poi_workflow_config.first_level_selection,'fixed-pod')
            workflow_tag_format = 'origin-ini%g-rel%g-growth%g';
        end
        workflow_setting_tag = sprintf(workflow_tag_format, ...
            poi_workflow_config.eps_svd_initial,poi_workflow_config.tau_rel, ...
            poi_workflow_config.tau_rel_growth);
    else
        workflow_setting_tag = ['pods' sprintf('-%g',poi_workflow_config.pod_tolerances)];
    end

    workflow_stem = sprintf('%s-grid%s-Nw%d-memory%g-%s-%s', ...
        poi_workflow_config.update_mode,workflow_grid_tag,poi_workflow_config.total_aware_level, ...
        poi_workflow_config.memory,workflow_setting_tag,char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));

    workflow_name = workflow_stem;
    if isfield(poi_workflow_config,'experiment_name')
        workflow_name=char(poi_workflow_config.experiment_name);
        assert(~isempty(regexp(workflow_name,'^[A-Za-z0-9_-]+$','once')), ...
            'Use a simple folder name for experiment_name.');
    end

    poi_workflow_config.output_dir = fullfile(workflow_output_root,'offline-results',workflow_name);
    poi_workflow_config.basis_dir = poi_workflow_config.output_dir;
    poi_workflow_config.output_parent = fullfile(workflow_output_root,'online-results',workflow_name);
    mkdir(poi_workflow_config.output_dir);
    mkdir(poi_workflow_config.output_parent);
    save(fullfile(poi_workflow_config.output_dir,'config.mat'),'poi_workflow_config');
    save(fullfile(poi_workflow_config.output_parent,'config.mat'),'poi_workflow_config');

    workflow_log = workflow_worklog('start',fullfile(workflow_output_root,'offline-results','worklogs'), ...
        [poi_workflow_config.update_mode '_workflow']);
    workflow_log.archive_dir = poi_workflow_config.output_dir;
    workflow_error = [];
    workflow_clock = tic;
    workflow_stages = strings(0,1);
    workflow_seconds = zeros(0,1);

    try
        fprintf('Experiment: %s\n',workflow_name);
        disp(poi_workflow_config);
        assert(isfolder(poi_workflow_config.snapshot_dir), ...
            'Generate snapshots first, or set snapshot_dir to an existing compatible directory.');

        fprintf('\n[1/2] Offline basis construction and batch FCG trajectories.\n');
        workflow_stage_clock = tic;
        run(fullfile(workflow_root,'offline_msrb_fcg.m'));
        workflow_stages(end+1,1) = "offline";
        workflow_seconds(end+1,1) = toc(workflow_stage_clock);
        workflow_offline = offline_result;
        workflow_offline_seconds = workflow_seconds(end)- ...
            sum(workflow_offline.summary.geometry_diagnostic_seconds)- ...
            sum(workflow_offline.summary.rank_benchmark_seconds)- ...
            workflow_offline.diagnostic_reporting_seconds;

        % Release full-dimensional training arrays before the online tests.
        % Clear only variables introduced by the offline stage; preserve caller data.
        workflow_stage_variables = setdiff(who,workflow_caller_variables);
        workflow_stage_variables = workflow_stage_variables( ...
            ~startsWith(workflow_stage_variables,'workflow_') & ...
            ~ismember(workflow_stage_variables,{'poi_workflow_config','adaptive_workflow_config'}));
        if ~isempty(workflow_stage_variables), clear(workflow_stage_variables{:}); end

        fprintf('\n[2/2] Online MSRB-FCG, GMG-FCG and CG on paired test parameters.\n');
        workflow_stage_clock = tic;
        run(fullfile(workflow_root,'online_msrb_fcg.m'));
        plot_isotropic_protocol(online_result,fullfile(workflow_output_root,'plot',workflow_name));
        workflow_stages(end+1,1) = "online";
        workflow_seconds(end+1,1) = toc(workflow_stage_clock);
        workflow_stage_timing = table(workflow_stages,workflow_seconds, ...
            'VariableNames',{'stage','wall_seconds'});
        workflow_wall_seconds = toc(workflow_clock);

        % Report disjoint per-level costs. Only FCG is averaged over training samples.
        workflow_rank_summary = workflow_offline.summary;
        workflow_training_count = workflow_offline.training_sample_count;
        validateattributes(workflow_training_count,{'numeric'},{'scalar','integer','positive'});

        workflow_cg_row = strcmp(string(online_result.average_performance.method),'CG');
        assert(nnz(workflow_cg_row)==1,'Expected one CG baseline in the online average table.');
        workflow_cg_seconds = online_result.average_performance.total_seconds(workflow_cg_row);
        validateattributes(workflow_cg_seconds,{'numeric'},{'scalar','finite','positive'});

        workflow_pod_tolerance = workflow_rank_summary.fixed_pod_tolerance;
        workflow_adaptive_levels = ~isfinite(workflow_pod_tolerance);
        workflow_pod_tolerance(workflow_adaptive_levels) = ...
            workflow_rank_summary.expansion_pod_tolerance(workflow_adaptive_levels);
        workflow_cost_seconds = table(workflow_rank_summary.level,workflow_pod_tolerance, ...
            workflow_rank_summary.rank,workflow_rank_summary.evaluation_seconds, ...
            workflow_rank_summary.svd_seconds,workflow_rank_summary.operator_build_seconds, ...
            workflow_rank_summary.fcg_seconds/workflow_training_count, ...
            'VariableNames',{'level','pod_tolerance','rank','evaluation_seconds', ...
            'basis_seconds','operator_seconds','fcg_mean_seconds'});

        workflow_cost_percent = workflow_cost_seconds;
        workflow_cost_percent{:,4:7} = 100*workflow_cost_seconds{:,4:7}/workflow_cg_seconds;
        workflow_cost_percent.Properties.VariableNames(4:7) = ...
            {'evaluation_percent','basis_percent','operator_percent','fcg_mean_percent'};
        workflow_cost_normalization = struct('baseline_method','CG', ...
            'baseline_time_component','total_seconds','baseline_seconds',workflow_cg_seconds, ...
            'training_sample_count',workflow_training_count, ...
            'training_average_columns',{{'fcg_mean_seconds','fcg_mean_percent'}}, ...
            'averaged_over_levels',false, ...
            'timing_definition_version',workflow_offline.timing_definition_version);

        writetable(workflow_cost_seconds, ...
            fullfile(poi_workflow_config.output_dir,'offline_cost_seconds.txt'),'Delimiter','tab');
        writetable(workflow_cost_percent, ...
            fullfile(poi_workflow_config.output_dir,'offline_cost_percent.txt'),'Delimiter','tab');
        fprintf('\nPer-level offline costs in seconds (only FCG averaged over %d training parameters):\n', ...
            workflow_training_count);
        disp(workflow_cost_seconds);
        fprintf('Per-level offline costs as percentages of mean CG total time (%.9f s):\n', ...
            workflow_cg_seconds);
        disp(workflow_cost_percent);
        fprintf(['Operator costs include only within-level projections of the two nonzero affine components.\n' ...
            'Evaluation excludes operator construction; no cost is averaged over levels.\n']);

        % Write a paper-ready table without changing the archived numerical values.
        workflow_tolerance_labels = cell(height(workflow_cost_percent),1);
        for workflow_level = 1:height(workflow_cost_percent)
            workflow_tolerance = workflow_pod_tolerance(workflow_level);
            if ~isfinite(workflow_tolerance) || workflow_tolerance<=0
                workflow_tolerance_labels{workflow_level} = '--';
            else
                workflow_exponent = floor(log10(workflow_tolerance));
                workflow_mantissa = workflow_tolerance/10^workflow_exponent;
                if abs(workflow_mantissa-1)<=1e-12
                    workflow_tolerance_labels{workflow_level} = ...
                        ['$10^{' num2str(workflow_exponent) '}$'];
                elseif abs(workflow_mantissa-10)<=1e-11
                    workflow_tolerance_labels{workflow_level} = ...
                        ['$10^{' num2str(workflow_exponent+1) '}$'];
                else
                    workflow_tolerance_labels{workflow_level} = ...
                        ['$' sprintf('%.6g',workflow_mantissa) '\times10^{' ...
                        num2str(workflow_exponent) '}$'];
                end
            end
        end

        workflow_tex_lines = { ...
            '% Requires the booktabs package.'; ...
            '\begin{table}[!htbp]'; ...
            '\centering'; ...
            ['\caption{Basis selection and relative offline cost for the isotropic diffusion problem ' ...
            'with $N_w=' num2str(poi_workflow_config.total_aware_level) '$, $t=' ...
            num2str(poi_workflow_config.memory) '$, and first-level POD tolerance ' ...
            workflow_tolerance_labels{1} '. Costs are normalized by the average total CG time ' ...
            '($\bar T_{\mathrm{CG}}=' sprintf('%.6f',workflow_cg_seconds) '\,\mathrm{s}$). ' ...
            'Only $\bar T_{\mathrm{FCG}}$ is averaged over the ' num2str(workflow_training_count) ...
            ' training parameters; no averaging over levels is applied. ' ...
            '$T_{\mathrm{operator}}$ includes within-level reduced-operator construction ' ...
            'and is excluded from $T_{\mathrm{eva}}$.}']; ...
            ['\label{tab:poi_offline_' poi_workflow_config.update_mode '}']; ...
            '\begin{tabular}{ccccccc}'; ...
            '\toprule'; ...
            ['Level $i$ & $\epsilon_{\mathrm{svd},i}$ & $r_{\mathrm{svd},i}$ & ' ...
            '$T_{\mathrm{eva}}$ & $T_{\mathrm{basis}}$ & $T_{\mathrm{operator}}$ & ' ...
            '$\bar T_{\mathrm{FCG}}$ \\']; ...
            '\midrule'};
        workflow_tex_header_count = numel(workflow_tex_lines);
        workflow_tex_lines = [workflow_tex_lines;cell(height(workflow_cost_percent),1); ...
            {'\bottomrule';'\end{tabular}';'\end{table}'}];
        for workflow_level = 1:height(workflow_cost_percent)
            workflow_tex_row = {num2str(workflow_cost_percent.level(workflow_level)), ...
                workflow_tolerance_labels{workflow_level}, ...
                num2str(workflow_cost_percent.rank(workflow_level))};
            for workflow_column = 4:7
                workflow_tex_row{workflow_column} = ...
                    [sprintf('%.2f',workflow_cost_percent{workflow_level,workflow_column}) '\%'];
            end
            if ~workflow_rank_summary.target_checked(workflow_level)
                workflow_tex_row{4} = '--';
            end
            workflow_tex_lines{workflow_tex_header_count+workflow_level} = ...
                [strjoin(workflow_tex_row,' & ') ' \\'];
        end

        workflow_tex_file = fopen(fullfile(poi_workflow_config.output_dir,'offline_cost_table.tex'),'w');
        assert(workflow_tex_file>=0,'Could not open the offline LaTeX table for writing.');
        workflow_tex_cleanup = onCleanup(@() fclose(workflow_tex_file));
        fprintf(workflow_tex_file,'%s\n',workflow_tex_lines{:});
        clear workflow_tex_cleanup

        workflow_result = struct('experiment_name',workflow_name,'config',poi_workflow_config, ...
            'ranks',workflow_offline.ranks,'rank_summary',workflow_offline.summary, ...
            'stage_timing',workflow_stage_timing,'wall_seconds',workflow_wall_seconds, ...
            'offline_seconds',workflow_offline_seconds, ...
            'timing_definition_version',workflow_offline.timing_definition_version, ...
            'offline_cost_seconds',workflow_cost_seconds,'offline_cost_percent',workflow_cost_percent, ...
            'offline_cost_normalization',workflow_cost_normalization, ...
            'average_performance',online_result.average_performance, ...
            'online_timing_definition_version',online_result.timing_definition_version, ...
            'online_shared_geometry_seconds',online_result.gmg_geometry_seconds, ...
            'gmg_spd',online_result.gmg_spd);
        writetable(workflow_stage_timing, ...
            fullfile(poi_workflow_config.output_dir,'workflow_stage_times.txt'),'Delimiter','tab');
        save(fullfile(poi_workflow_config.output_dir,'workflow_summary.mat'),'workflow_result');
        fprintf('\nRanks: %s\nOffline production time: %.3f s.\n', ...
            mat2str(workflow_offline.ranks'),workflow_offline_seconds);
        fprintf(['Offline production time excludes snapshot generation and optional geometry/benchmark diagnostics.\n' ...
            'Online production times exclude reference solves and energy/bound diagnostics.\n' ...
            'Stage wall times include diagnostics and result writing.\n']);
        fprintf('Offline: %s\nOnline: %s\n', ...
            poi_workflow_config.output_dir,poi_workflow_config.output_parent);

        % Publish a pointer only after every numerical stage and archive write succeeds.
        workflow_latest = fullfile(poi_workflow_config.output_dir,'latest_run.tmp.mat');
        save(workflow_latest,'workflow_name','poi_workflow_config');
        movefile(workflow_latest,fullfile(workflow_output_root,'offline-results', ...
            ['latest_' poi_workflow_config.update_mode '.mat']),'f');
    catch workflow_error
        % Export the transcript on failure, then rethrow the original exception.
    end

    fprintf('Workflow wall time before log export: %.3f s.\n',toc(workflow_clock));
    try
        workflow_worklog('finish',workflow_log,workflow_error);

        if isfile(fullfile(poi_workflow_config.output_dir,'workflow.pdf'))
            copyfile(fullfile(poi_workflow_config.output_dir,'workflow.pdf'), ...
                fullfile(poi_workflow_config.output_parent,'workflow.pdf'));
        end
        copyfile(fullfile(poi_workflow_config.output_dir,'workflow.txt'), ...
            fullfile(poi_workflow_config.output_parent,'workflow.txt'));
    catch workflow_log_error
        warning('poi:WorklogExport','Log finalization failed: %s',workflow_log_error.message);
    end
    if ~isempty(workflow_error), rethrow(workflow_error); end

    % Prune only after both stages and their completion logs have been saved.
    try
        workflow_retention = prune_isotropic_results(workflow_output_root,false);
        fprintf('Result retention: removed %d older offline/online pairs.\n', ...
            numel(workflow_retention.removed));
    catch workflow_retention_error
        warning('poi:ResultRetention','New results are saved; cleanup failed: %s', ...
            workflow_retention_error.message);
    end
    adaptive_workflow_result = workflow_result;
    if strcmp(poi_workflow_config.update_mode,'fixed')
        fixed_rank_workflow_result=workflow_result;
    end
catch adaptive_workflow_error
    path(workflow_previous_path);
    cd(workflow_previous_directory);
    rethrow(adaptive_workflow_error);
end
path(workflow_previous_path);
cd(workflow_previous_directory);
