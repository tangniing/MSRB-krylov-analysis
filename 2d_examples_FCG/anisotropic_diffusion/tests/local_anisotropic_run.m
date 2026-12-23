function file = local_anisotropic_run(mode,tolerance)
% Locate a completed local workflow for integration checks.
root = fullfile(anisotropic_results_dir(),'online-results');
entries = dir(fullfile(root,'run_*','workflow_summary.mat'));
[~,order] = sort([entries.datenum],'descend');
for k = order
    settings = fullfile(entries(k).folder,'config.mat');
    if ~isfile(settings), continue; end
    saved = load(settings,'santo_config');
    if ~isfield(saved,'santo_config'), continue; end
    c = saved.santo_config;
    if ~strcmp(c.update_mode,mode) || ~strcmp(c.gmg_smoother,'weighted-jacobi'), continue; end
    if nargin>1 && ~isequal(c.pod_tolerances(:)',repmat(tolerance,1,3)), continue; end
    file = fullfile(entries(k).folder,entries(k).name);
    return;
end
error('santo:MissingTestInput', ...
    'No matching %s run in %s. Generate the local Table 10 inputs for this test.',mode,root);
end
