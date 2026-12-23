function paths = sweep_free_plot_paths(project_dir,selection)
% Accept an experiment name, a new output folder, or an old archive path.
if nargin < 2 || isempty(selection)
    latest_file = fullfile(project_dir,'online-results','latest_run.mat');
    if isfile(latest_file)
        latest = load(latest_file,'experiment_name');
        selection = latest.experiment_name;
    else
        paths.online = fullfile(project_dir,'online-results');
        paths.plot = fullfile(project_dir,'plot');
        return;
    end
end
selection = char(selection);
if isfolder(fullfile(selection,'online-results'))
    paths.online = fullfile(selection,'online-results');
    paths.plot = fullfile(selection,'plot');
else
    [~,name,extension] = fileparts(selection);
    name = [name extension];
    paths = sweep_free_experiment_paths(project_dir,name);
end
end
