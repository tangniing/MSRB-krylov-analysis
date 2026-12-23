function paths = create_sweep_free_experiment(project_dir,config)
% Reuse a fixed directory per configuration, replacing its previous outputs.
train_count = config.N_training_s*config.N_training_a;
adaptive = ~(isfield(config,'pod_tolerances') && ~isempty(config.pod_tolerances)) && ...
    ~(isfield(config,'fixed_ranks') && ~isempty(config.fixed_ranks));
if adaptive
    growth = 1;
    if isfield(config,'residual_reduction_growth'), growth=config.residual_reduction_growth; end
    % Validate before creating output folders.
    residual_reduction_schedule(config.residual_reduction_factor,growth,config.total_aware_level);
end
if isfield(config,'direct_rank') && config.direct_rank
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
if adaptive
    base = sprintf('%s-growth%.15g',base,growth);
end
if isfield(config,'enable_projection_diagnostics') && config.enable_projection_diagnostics
    base = [base '-projection'];
end
paths = sweep_free_experiment_paths(project_dir,base);
folders = {paths.data,paths.offline,paths.online,paths.plot};
for k = 1:numel(folders)
    % Clear only this configuration's generated outputs, never data/ itself.
    % Otherwise fewer trained levels or disabled baselines leave stale files.
    if isfolder(folders{k})
        [ok,message] = rmdir(folders{k},'s');
        if ~ok
            error('nosweep:OutputDirectory','Cannot replace %s: %s',folders{k},message);
        end
    end
    [ok,message] = mkdir(folders{k});
    if ~ok
        error('nosweep:OutputDirectory','Cannot create %s: %s',folders{k},message);
    end
end
end
