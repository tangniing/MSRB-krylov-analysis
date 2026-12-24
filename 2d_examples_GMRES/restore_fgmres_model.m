% Shared by the two online entries, after the current mesh is assembled.
% Load only the reduced operators and scalar bases for ordinary online solves.
if exist('fgmres_model_file','var') && strlength(fgmres_model_file)>0
    restored_model_file = char(fgmres_model_file);
    if ~isfile(restored_model_file)
        restored_model_file = fullfile(fgmres_case_dir,restored_model_file);
    end
else
    model_root = fullfile(fgmres_case_dir,'offline-results');
    candidates = [dir(fullfile(model_root,'rom_model.mat')); ...
        dir(fullfile(model_root,'*','rom_model.mat'))];
    if isempty(candidates)
        [~,case_name] = fileparts(fgmres_case_dir);
        archived = fullfile(fgmres_case_dir,'..','..','..','2d_example_results','GMRES',case_name,'offline-results');
        candidates = dir(fullfile(archived,'*','rom_model.mat'));
    end
    assert(~isempty(candidates),'fgmres:MissingModel', ...
        'No rom_model.mat under %s. Run offline_msrb_fgmres first.',model_root);
    [~,latest_index] = max([candidates.datenum]);
    restored_model_file = fullfile(candidates(latest_index).folder,'rom_model.mat');
end
assert(isfile(restored_model_file),'fgmres:MissingModel','Model not found: %s',restored_model_file);
fprintf('Loading trained model: %s\n',restored_model_file);
saved_model = load(restored_model_file,'model_config');
model_config = saved_model.model_config;
assert(isequaln(model_config.discretization,snapshot_discretization_config(source_vec)), ...
    'fgmres:ModelMismatch','Saved model does not match the current mesh, material or source.');
if isfield(model_config,'parameter_ranges')
    assert(isequal(model_config.parameter_ranges,[sigma_s_left,sigma_s_right; sigma_a_left,sigma_a_right]), ...
        'fgmres:ModelMismatch','Training and test parameter ranges differ.');
end
load(restored_model_file,'pod_tol_list','rho_cor_basis_gmres_tar_list', ...
    'iso_cor_basis_gmres_tar_list','reduced_*_correction*_gmres_tar_list');
nosweep_workflow_config = model_config;
% Bound reporting is an online choice, including for models trained before
% FFOM reporting became the default. Explicit online overrides below win.
nosweep_workflow_config.enable_bound_diagnostics = fgmres_defaults.enable_bound_diagnostics;
nosweep_workflow_config.enable_nosweep_diagnostics = fgmres_defaults.enable_nosweep_diagnostics;
% Apply the current iteration limit to older checkpoints. Explicit overrides win.
if isfield(model_config,'max_iter') && model_config.max_iter>fgmres_defaults.max_iter
    nosweep_workflow_config.max_iter=fgmres_defaults.max_iter;
end
if exist('fgmres_online_overrides','var')
    allowed_fields = {'N_test','max_iter','rho_gmres_tol','plot_reference_solution', ...
        'enable_sidsa','enable_gmres_dsa','enable_bound_diagnostics', ...
        'enable_nosweep_diagnostics','enable_projection_diagnostics', ...
        'nosweep_reference_tol','nosweep_reference_max_iter','enable_online_reduction_check'};
    for field = fieldnames(fgmres_online_overrides)'
        assert(ismember(field{1},allowed_fields),'fgmres:OnlineOption', ...
            'Cannot change %s in the online stage.',field{1});
        nosweep_workflow_config.(field{1}) = fgmres_online_overrides.(field{1});
    end
end
if isfield(nosweep_workflow_config,'enable_projection_diagnostics') && ...
        nosweep_workflow_config.enable_projection_diagnostics
    f_cor_basis_gmres_tar_list = cell(size(rho_cor_basis_gmres_tar_list));
    for level = 1:numel(f_cor_basis_gmres_tar_list)
        f_cor_basis_gmres_tar_list{level} = read_rom_matrix(model_config.angular_basis_files(level));
    end
end
% Replaying a model must never write into its original workflow directories.
replay_name = ['online_' datestr(now,'yyyymmdd_HHMMSS_FFF')];
nosweep_workflow_config.output_paths = sweep_free_experiment_paths(fgmres_case_dir,replay_name);
