function [paths,comparison_file,config] = select_sweep_free_plot_experiment(project_dir,variant,settings)
% Match completed online archives by their saved configuration, not a POD seed.
% An explicit experiment name overrides the numeric selectors for legacy runs.
assert(ismember(variant,{'adaptive','epsilon','fixed'}),'Unknown plot variant.');
validateattributes(settings.training_count,{'numeric'},{'scalar','integer','positive','finite'});
if ismember(variant,{'adaptive','epsilon'})
    validateattributes(settings.residual_factor,{'numeric'},{'scalar','real','finite','>',0,'<',1});
    validateattributes(settings.residual_growth,{'numeric'},{'scalar','real','finite','>',0});
else
    validateattributes(settings.ini_svd,{'numeric'},{'vector','nonempty','real','finite','>',0,'<',1});
end
if strcmp(variant,'epsilon') && isfield(settings,'evaluation_count') && ...
        ~isempty(settings.evaluation_count)
    validateattributes(settings.evaluation_count,{'numeric'}, ...
        {'scalar','integer','positive','finite'});
end
explicit_run = ~isempty(settings.experiment);
if explicit_run
    paths = sweep_free_plot_paths(project_dir,settings.experiment);
    candidates = dir(fullfile(paths.online,'online_comparison-*.mat'));
else
    candidates = dir(fullfile(project_dir,'online-results','*','online_comparison-*.mat'));
end
[~,order] = sort([candidates.datenum],'descend');
candidates = candidates(order);
for candidate_index = 1:numel(candidates)
    candidate = candidates(candidate_index);
    [~,name,extension] = fileparts(candidate.folder);
    name = [name extension]; % Decimal points belong to the experiment name.
    candidate_paths = sweep_free_experiment_paths(project_dir,name);
    config_file = fullfile(candidate_paths.offline,'config.mat');
    if ~isfile(config_file), continue; end
    saved = load(config_file);
    if isfield(saved,'model_config')
        config = saved.model_config;
    elseif isfield(saved,'nosweep_workflow_config')
        config = saved.nosweep_workflow_config;
    elseif isfield(saved,'config')
        config = saved.config;
    else
        continue;
    end
    has_pod = isfield(config,'pod_tolerances') && ~isempty(config.pod_tolerances);
    has_ranks = isfield(config,'fixed_ranks') && ~isempty(config.fixed_ranks);
    is_direct = isfield(config,'direct_rank') && config.direct_rank;
    if strcmp(variant,'fixed') ~= (has_pod || has_ranks) || is_direct
        continue;
    end
    is_epsilon = isfield(config,'pod_selection_method') && ...
        strcmp(config.pod_selection_method,'epsilon');
    if strcmp(variant,'epsilon') ~= is_epsilon
        continue;
    end
    if ~explicit_run
        if ~isfield(config,'N_training_s') || ~isfield(config,'N_training_a') || ...
                config.N_training_s*config.N_training_a~=settings.training_count
            continue;
        end
        if ismember(variant,{'adaptive','epsilon'})
            selection_policy = 'all-levels-residual-reduction-v1';
            if strcmp(variant,'epsilon')
                selection_policy = 'all-levels-direct-defect-subset-v1';
                if isfield(settings,'evaluation_count') && ~isempty(settings.evaluation_count) && ...
                        (~isfield(config,'evaluation_sample_count') || ...
                         config.evaluation_sample_count~=settings.evaluation_count)
                    continue;
                end
            end
            growth = 1;
            if isfield(config,'residual_reduction_growth'), growth=config.residual_reduction_growth; end
            if ~isfield(config,'residual_reduction_factor') || ...
                    config.residual_reduction_factor~=settings.residual_factor || ...
                    growth~=settings.residual_growth || ...
                    ~isfield(config,'pod_selection_policy') || ...
                    ~strcmp(config.pod_selection_policy,selection_policy)
                continue;
            end
            drop_converged = isfield(config,'drop_converged_training') && config.drop_converged_training;
            if drop_converged~=settings.drop_converged_training, continue; end
        else
            if ~has_pod, continue; end
            expected = settings.ini_svd(:);
            if isscalar(expected), expected=repmat(expected,numel(config.pod_tolerances),1); end
            if ~isequal(config.pod_tolerances(:),expected), continue; end
        end

    end
    paths = candidate_paths;
    comparison_file = fullfile(candidate.folder,candidate.name);
    fprintf('Selected %s experiment: %s\n',variant,name);
    return;
end
error('nosweep:NoMatchingPlotExperiment', ...
    ['No completed %s online archive matches the plot settings. Check the training count, ' ...
     'reduction factor/growth (adaptive/epsilon), evaluation count (epsilon), or ini_svd (fixed); ' ...
     'alternatively specify an exact experiment name.'],variant);
end
