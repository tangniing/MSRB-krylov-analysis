function selected = select_completed_sweep_free_run(project_dir,variant,training_count,factor,growth,fixed_tol)
% Ignore unfinished runs and choose the newest matching online archive.
if nargin < 6, fixed_tol = 1e-5; end
configs = dir(fullfile(project_dir,'offline-results','*','config.mat'));
selected = '';
newest = -Inf;
for k = 1:numel(configs)
    saved = load(fullfile(configs(k).folder,configs(k).name));
    if ~isfield(saved,'model_config'), continue; end
    cfg = saved.model_config;
    if cfg.N_training_s*cfg.N_training_a~=training_count, continue; end
    has_tols = isfield(cfg,'pod_tolerances') && ~isempty(cfg.pod_tolerances);
    has_ranks = isfield(cfg,'fixed_ranks') && ~isempty(cfg.fixed_ranks);
    if strcmp(variant,'fixed')
        matches = has_tols && all(cfg.pod_tolerances==fixed_tol);
    else
        saved_growth = 1;
        if isfield(cfg,'residual_reduction_growth'), saved_growth=cfg.residual_reduction_growth; end
        matches = ~has_tols && ~has_ranks && ...
            ~(isfield(cfg,'direct_rank') && cfg.direct_rank) && ...
            isfield(cfg,'residual_reduction_factor') && ...
            cfg.residual_reduction_factor==factor && saved_growth==growth;
    end
    if ~matches, continue; end
    [~,name,extension] = fileparts(configs(k).folder);
    name = [name extension]; % Experiment names contain decimal points.
    if ~isfile(fullfile(configs(k).folder,'rom_model.mat')), continue; end
    files = dir(fullfile(project_dir,'online-results',name,'online_comparison-*.mat'));
    if isscalar(files) && files.datenum>newest
        selected = name;
        newest = files.datenum;
    end
end
assert(~isempty(selected), ...
    'No completed %s run matches train%d, target %g/growth %g (adaptive), POD %g (fixed).', ...
    variant,training_count,factor,growth,fixed_tol);
end
