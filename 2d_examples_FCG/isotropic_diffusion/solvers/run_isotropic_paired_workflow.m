function result = run_isotropic_paired_workflow(config)
% Train both policies, then compare them on shared per-parameter setup.
root=fileparts(fileparts(mfilename('fullpath')));
oldpath=path; cleanup=onCleanup(@() path(oldpath));
addpath(root,fullfile(root,'solvers'),fullfile(root,'spatial_discretization'), ...
    fullfile(root,'materials'));

assert(isfolder(config.snapshot_dir),'Compatible snapshots are required.');
validateattributes(config.nelems,{'numeric'},{'vector','numel',3,'integer','>=',2});
validateattributes(config.ntest,{'numeric'},{'scalar','integer','positive'});
validateattributes(config.maxit,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(config.tol,{'numeric'},{'scalar','finite','>',0,'<',1});
validateattributes(config.reference_tol,{'numeric'},{'scalar','finite','>',0,'<',1});
validateattributes(config.reference_maxit,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(config.total_aware_level,{'numeric'},{'scalar','integer','positive'});
validateattributes(config.pod_tolerances,{'numeric'},{'vector','nonempty','finite','>',0,'<',1});
assert(numel(config.pod_tolerances)==config.total_aware_level, ...
    'Both mode requires one fixed POD tolerance per adaptive ROM level.');
validateattributes(config.online_timing_repeats,{'numeric'},{'scalar','integer','positive'});
validateattributes(config.online_warmup,{'logical'},{'scalar'});
validateattributes(config.evaluation_sample_count,{'numeric'},{'scalar','integer','positive'});
assert(config.reference_tol<config.tol);
gmg_smoother_config(config);

config.model_definition=isotropic_config_model(config);
config.validation_sample_count=config.evaluation_sample_count;
config.offline_total_aware_level=config.total_aware_level;
config.fine_preconditioner='zero'; config.rank_selection='auto';
config.rank_criterion='rom'; config.rank_evaluator='incremental';
config.compare_rank_evaluators=false;

configs={config,config};
configs{1}.update_mode='adaptive';
configs{1}=rmfield(configs{1},'pod_tolerances');
if strcmp(config.first_level_selection,'fixed-pod')
    configs{1}.first_level_pod_tolerance=config.eps_svd_initial;
elseif isfield(configs{1},'first_level_pod_tolerance')
    configs{1}=rmfield(configs{1},'first_level_pod_tolerance');
end

configs{2}.update_mode='fixed'; configs{2}.svd_method='standard';
configs{2}.pod_tolerances=config.pod_tolerances(:)';
configs{2}.eps_svd_initial=configs{2}.pod_tolerances(1);
configs{2}.first_level_pod_tolerance=configs{2}.pod_tolerances(1);
configs{2}.tau_rel=1e-3; configs{2}.tau_rel_growth=1;
configs{2}.alpha_svd=0.1;

for k=1:2
    configs{k}.tau_rel_schedule=isotropic_tau_schedule(configs{k}.tau_rel, ...
        configs{k}.tau_rel_growth,configs{k}.total_aware_level);
    correction_rank_config(configs{k},isotropic_fine_config(configs{k}));
    isotropic_svd_config(configs{k});
end

output_root=isotropic_results_dir();

if isfield(config,'output_root'), output_root=config.output_root; end
configs=isotropic_comparison_paths(output_root,configs,char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')));
for k=1:2
    assert(~isfolder(configs{k}.output_dir) && ~isfolder(configs{k}.output_parent), ...
        'Comparison output already exists: %s',configs{k}.output_dir);
end
output=configs{1}.output_parent;
mkdir(output);
log=workflow_worklog('start',fullfile(output_root,'offline-results','worklogs'),'run_msrb_fcg_comparison');
log.archive_dir=output;

try
    clock=tic; variants=cell(1,2);
    for k=1:2
        c=configs{k};
        mkdir(c.output_dir);
        if ~isfolder(c.output_parent), mkdir(c.output_parent); end
        poi_workflow_config=c;
        save(fullfile(c.output_dir,'config.mat'),'poi_workflow_config');
        save(fullfile(c.output_parent,'config.mat'),'poi_workflow_config');
        fprintf('\nTraining %s ROM.\n',c.update_mode);
        variants{k}=train_variant(root,c);
    end
    fprintf('\nShared online comparison over %d parameters.\n',config.ntest);
    online=online_isotropic_paired(config,variants,output);
    cg_time=online.average_performance.total_seconds(strcmp(online.average_performance.method,'CG'));
    for k=1:2
        off=variants{k}.rank_summary;
        pod=off.fixed_pod_tolerance; selected=~isfinite(pod);
        pod(selected)=off.expansion_pod_tolerance(selected);
        costs=table(off.level,pod,off.rank,off.evaluation_seconds,off.svd_seconds, ...
            off.operator_build_seconds,off.fcg_seconds/variants{k}.training_sample_count, ...
            'VariableNames',{'level','pod_tolerance','rank','evaluation_seconds', ...
            'basis_seconds','operator_seconds','fcg_mean_seconds'});
        percent=costs; percent{:,4:7}=100*costs{:,4:7}/cg_time;
        percent.Properties.VariableNames(4:7)={'evaluation_percent','basis_percent', ...
            'operator_percent','fcg_mean_percent'};
        variants{k}.offline_cost_seconds=costs; variants{k}.offline_cost_percent=percent;
        variants{k}.cg_normalization_seconds=cg_time;
        writetable(costs,fullfile(variants{k}.config.output_dir,'offline_cost_seconds.txt'),'Delimiter','tab');
        writetable(percent,fullfile(variants{k}.config.output_dir,'offline_cost_percent.txt'),'Delimiter','tab');
        fprintf('%s ranks: %s; offline production %.3f s.\n', ...
            variants{k}.config.update_mode,mat2str(variants{k}.ranks'),variants{k}.offline_seconds);
    end
    result=struct('config',config,'output_dir',output,'variants',{variants}, ...
        'online',online,'wall_seconds',toc(clock));

    % Keep the shared summary in both policies' ordinary archive locations.
    for k=1:2
        save(fullfile(configs{k}.output_dir,'workflow_summary.mat'),'result','-v7.3');
        save(fullfile(configs{k}.output_parent,'workflow_summary.mat'),'result','-v7.3');
    end
    disp(online.average_performance);
    workflow_worklog('finish',log,[]);
    copy_comparison_logs(log,configs);
catch exception
    workflow_worklog('finish',log,exception);
    copy_comparison_logs(log,configs);
    rethrow(exception);
end

for k=1:2
    fprintf('%s offline: %s\n%s online: %s\n', ...
        configs{k}.update_mode,configs{k}.output_dir,configs{k}.update_mode,configs{k}.output_parent);
end
end

function copy_comparison_logs(log,configs)
for k=1:numel(configs)
    destinations={configs{k}.output_dir,configs{k}.output_parent};
    for j=1:numel(destinations)
        if ~isfolder(destinations{j}), continue; end
        for extension={'.txt','.pdf'}
            source=fullfile(log.archive_dir,['workflow' extension{1}]);
            target=fullfile(destinations{j},['workflow' extension{1}]);
            if isfile(source) && ~strcmp(source,target), copyfile(source,target); end
        end
    end
end
end

function variant = train_variant(root,poi_workflow_config)
stage_clock=tic;
run(fullfile(root,'offline_msrb_fcg.m'));
wall=toc(stage_clock);
production=wall-sum(offline_result.summary.geometry_diagnostic_seconds) ...
    -sum(offline_result.summary.rank_benchmark_seconds)-offline_result.diagnostic_reporting_seconds;
variant=struct('config',poi_workflow_config,'ranks',offline_result.ranks, ...
    'basis_files',{offline_result.basis_files},'rank_summary',offline_result.summary, ...
    'training_sample_count',offline_result.training_sample_count, ...
    'offline_seconds',production,'offline_wall_seconds',wall);
end
