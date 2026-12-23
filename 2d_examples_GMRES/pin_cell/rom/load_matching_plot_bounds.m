function bounds=load_matching_plot_bounds(comparison_file,online)
% Prefer current bounds. A saved table is usable only on the same trajectory.
bounds=online.bound_table;
if ~isempty(bounds) && ismember('nosweep_one_step_bound',bounds.Properties.VariableNames) ...
        && any(isfinite(bounds.nosweep_one_step_bound)), return; end
[folder,name,ext]=fileparts(comparison_file);
cache=fullfile(folder,[strrep(name,'online_comparison-','plot_bounds-') ext]);
if ~isfile(cache), return; end
previous=load(cache);
keys={'tar_variant','sigma_s_test','sigma_a_test','rho_gmres_tol','residual_history_gmres_tar'};
for i=1:numel(keys)
    if ~isequaln(online.(keys{i}),previous.(keys{i})), return; end
end
if ~isempty(bounds)
    % A newly measured direct bound must agree before using an older pair.
    cols={'sample','step','relative_residual','ffom_one_step_bound'};
    if ~isequaln(bounds(:,cols),previous.bound_table(:,cols)), return; end
end
bounds=previous.bound_table;
fprintf('Using saved residual bounds from %s\n',cache);
end
