function paths = sweep_free_experiment_paths(project_dir,experiment_name)
% Resolve the same experiment name under each top-level output folder.
paths.experiment_name = char(experiment_name);
paths.data = fullfile(project_dir,'offline-results','corrections',experiment_name);
paths.offline = fullfile(project_dir,'offline-results',experiment_name);
paths.online = fullfile(project_dir,'online-results',experiment_name);
paths.plot = fullfile(project_dir,'plot',experiment_name);
end
