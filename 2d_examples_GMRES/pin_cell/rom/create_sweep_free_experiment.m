function paths = create_sweep_free_experiment(project_dir,config)
% Build the next result in a reusable staging directory, keeping the last
% completed experiment readable until publish_sweep_free_experiment succeeds.
train_count = config.N_training_s*config.N_training_a;
if isfield(config,'pod_selection_method') && strcmp(config.pod_selection_method,'epsilon')
    base = sprintf('train%d-epsilon%d-seed%d-ini%.15g-residualfactor%.15g', ...
        train_count,config.evaluation_sample_count,config.evaluation_seed, ...
        config.pod_tol_ini,config.residual_reduction_factor);
elseif isfield(config,'direct_rank') && config.direct_rank
    base = sprintf('train%d-direct-rank-residualfactor%.15g',train_count,config.residual_reduction_factor);
elseif isfield(config,'pod_tolerances') && ~isempty(config.pod_tolerances)
    base = sprintf('train%d-ini%.15g-residualfactorNA-fixed-tols-%s', ...
        train_count,config.pod_tolerances(1), ...
        strjoin(compose('%.15g',config.pod_tolerances),'-'));
elseif isfield(config,'fixed_ranks') && ~isempty(config.fixed_ranks)
    base = sprintf('train%d-iniNA-residualfactorNA-fixed-ranks-%s', ...
        train_count,strjoin(compose('%d',config.fixed_ranks),'-'));
else
    base = sprintf('train%d-ini%.15g-residualfactor%.15g', ...
        train_count,config.pod_tol_ini,config.residual_reduction_factor);
end
if isfield(config,'enable_projection_diagnostics') && config.enable_projection_diagnostics
    base = [base '-projection'];
end
if ~contains(base,'residualfactorNA')
    growth = 5;
    if isfield(config,'residual_reduction_growth')
        growth = config.residual_reduction_growth;
    end
    residual_reduction_schedule(config.residual_reduction_factor,growth,config.total_aware_level);
    base = sprintf('%s-growth%.15g',base,growth);
end
staging_dir = fullfile(project_dir,'offline-results','.pending',base);
if isfolder(staging_dir), rmdir(staging_dir,'s'); end
paths = sweep_free_experiment_paths(staging_dir,base);
paths.publish_project_dir = project_dir;
folders = {paths.data,paths.offline,paths.online};
if isfield(config,'offline_only') && config.offline_only
    folders = {paths.data,paths.offline};
end
for k = 1:numel(folders)
    [ok,message] = mkdir(folders{k});
    if ~ok
        error('nosweep:OutputDirectory','Cannot create %s: %s',folders{k},message);
    end
end
end
