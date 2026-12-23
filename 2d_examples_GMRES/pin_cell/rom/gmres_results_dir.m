function folder = gmres_results_dir(case_dir)
% Resolve a case's data independently of the current MATLAB directory.
[parent, name] = fileparts(case_dir);
[project, family] = fileparts(parent);
if strcmp(family,'2d_examples_GMRES')
    folder = fullfile(project,'2d_example_results','GMRES',name);
else
    % Standalone copies, including test fixtures, own their local files.
    folder = case_dir;
end
end
