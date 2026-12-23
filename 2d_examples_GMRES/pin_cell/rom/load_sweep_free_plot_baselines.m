function [histories,metrics,sample_indices,source_files] = load_sweep_free_plot_baselines( ...
        project_dir,adaptive_file,reference_config,parameters,solve_tolerance,experiment,requested_methods)

% Reuse saved SI-DSA/GMRES-DSA histories for the same discrete problem and sample.
% Baselines do not depend on the ROM training count, POD tolerances or ROM levels.
labels = {'SI-DSA','GMRES-DSA'};
if nargin < 7, requested_methods = 1:2; end
history_fields = {'relative_residual_sidsa','relative_residual_gmres_dsa'};
metric_fields = {'sidsa_results','gmres_dsa_results'};
histories = cell(1,2);
metrics = cell(1,2);
sample_indices = nan(1,2);
source_files = cell(1,2);
explicit_run = ~isempty(experiment);
if explicit_run
    candidates = dir(fullfile(project_dir,'online-results',char(experiment),'online_comparison-*.mat'));
    candidates = [candidates;dir(fullfile(project_dir,'online-results',char(experiment),'baseline_*.mat'))];
    assert(~isempty(candidates),'nosweep:MissingBaselineArchive', ...
        'No online comparison or baseline cache in baseline_plot_run = %s.',char(experiment));
else
    candidates = dir(fullfile(project_dir,'online-results','*','online_comparison-*.mat'));
    candidates = [candidates;dir(fullfile(project_dir,'online-results','*','baseline_*.mat'))];
    [~,order] = sort([candidates.datenum],'descend');
    candidates = candidates(order);
end
candidate_files = arrayfun(@(item) fullfile(item.folder,item.name),candidates,'UniformOutput',false);
if ~explicit_run
    % Prefer each baseline in the selected adaptive run before looking elsewhere.
    candidate_files = unique([{adaptive_file};candidate_files(:)],'stable');
end

for candidate_index = 1:numel(candidate_files)
    candidate_file = candidate_files{candidate_index};
    saved = load(candidate_file);
    required = {'sigma_s_test','sigma_a_test','rho_gmres_tol'};
    if ~all(isfield(saved,required)) || saved.rho_gmres_tol~=solve_tolerance
        continue;
    end
    if numel(saved.sigma_s_test)~=numel(saved.sigma_a_test), continue; end
    sample_index = find(abs(saved.sigma_s_test(:)-parameters(1))<=1e-12 ...
        & abs(saved.sigma_a_test(:)-parameters(2))<=1e-12);
    if ~isscalar(sample_index), continue; end
    available = false(1,2);
    for method = requested_methods
        available(method) = isempty(metrics{method}) && isfield(saved,metric_fields{method}) ...
            && ~isempty(saved.(metric_fields{method})) && isfield(saved,history_fields{method}) ...
            && ~isempty(saved.(history_fields{method}));
    end
    if ~any(available), continue; end

    if ~strcmp(candidate_file,adaptive_file)
        % Reusing another run requires identical mesh, material, source and BC data.
        if ~isfield(reference_config,'discretization'), continue; end
        if isfield(saved,'baseline_config')
            candidate_config = saved.baseline_config;
        else
            [~,name,extension] = fileparts(fileparts(candidate_file));
            config_file = fullfile(project_dir,'offline-results',[name extension],'config.mat');
            if ~isfile(config_file) || ~isfield(reference_config,'discretization'), continue; end
            config_data = load(config_file);
            if isfield(config_data,'model_config')
                candidate_config = config_data.model_config;
            elseif isfield(config_data,'nosweep_workflow_config')
                candidate_config = config_data.nosweep_workflow_config;
            elseif isfield(config_data,'config')
                candidate_config = config_data.config;
            else
                continue;
            end
        end
        if ~isfield(candidate_config,'discretization') || ...
                ~isequaln(candidate_config.discretization,reference_config.discretization)
            continue;
        end
    end

    for method = find(available)
        candidate_metrics = saved.(metric_fields{method});
        candidate_history = saved.(history_fields{method});
        if ~istable(candidate_metrics) || ...
                ~all(ismember({'sample','iterations'},candidate_metrics.Properties.VariableNames))
            continue;
        end
        row = find(candidate_metrics.sample==sample_index);
        if ~isscalar(row), continue; end
        iterations = candidate_metrics.iterations(row);
        if ~isscalar(iterations) || ~isfinite(iterations) || iterations<0 ...
                || fix(iterations)~=iterations || size(candidate_history,1)<sample_index ...
                || size(candidate_history,2)<iterations+1
            continue;
        end
        curve = candidate_history(sample_index,1:iterations+1);
        if ~isreal(curve) || any(~isfinite(curve) | curve<0), continue; end
        histories{method} = candidate_history;
        metrics{method} = candidate_metrics;
        sample_indices(method) = sample_index;
        source_files{method} = candidate_file;
        fprintf('%s source: %s (sample %d)\n',labels{method},candidate_file,sample_index);
    end
    if all(~cellfun(@isempty,metrics(requested_methods))), break; end
end

missing = ismember(1:2,requested_methods) & cellfun(@isempty,metrics);
if any(missing)
    missing_labels = strjoin(labels(missing),', ');
    if explicit_run
        error('nosweep:IncompatibleBaselineArchive', ...
            ['No compatible %s history in baseline_plot_run = %s. Check the parameter pair, ' ...
             'discretization, stopping tolerance and saved baseline results.'],missing_labels,char(experiment));
    end
    warning('nosweep:MissingPlotBaseline', ...
        'No compatible saved %s history for (sigma_s,sigma_a) = (%.16g,%.16g); omitted from plot.', ...
        missing_labels,parameters(1),parameters(2));
end
end
