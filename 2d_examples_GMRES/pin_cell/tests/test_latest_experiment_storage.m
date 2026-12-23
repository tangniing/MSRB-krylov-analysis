function test_latest_experiment_storage
% Replacement must retain a complete readable result on failure, retain unrelated
% files on success, rewrite paths, and preserve independently measured baselines.
project=fileparts(fileparts(mfilename('fullpath')));
previous_path=path;
addpath(fullfile(project,'rom'));
root=tempname; mkdir(root);
cleanup=onCleanup(@() finish(root,previous_path)); %#ok<NASGU>
config=struct('N_training_s',2,'N_training_a',2,'pod_tol_ini',0.1, ...
    'residual_reduction_factor',0.01,'residual_reduction_growth',1, ...
    'total_aware_level',2,'discretization',struct('Nx',4), ...
    'pod_selection_policy','all-levels-residual-reduction-v1', ...
    'drop_converged_training',true);
paths=create_sweep_free_experiment(root,config);
write_run(paths,config,true);
first=publish_sweep_free_experiment(paths);
assert(~contains(first.experiment_name,'repeat'));
assert(isfile(fullfile(first.offline,'rom_model.mat')));
assert(~isfolder(fileparts(fileparts(paths.offline))));
model=load(fullfile(first.offline,'rom_model.mat'));
assert(strcmp(model.model_config.output_paths.offline,first.offline));
assert(isequal(model.basis,eye(2)));
group=fullfile(first.online,'true-residual','samples-2');
mkdir(group);
stale=fullfile(group,'sample2.txt'); fid=fopen(stale,'w'); fprintf(fid,'retained'); fclose(fid);
comparison_name='online_comparison-test-level-2.mat';
old_file=fullfile(first.online,comparison_name);
residual_history_gmres_tar=[1 1e-12]; tar_variant="adaptive";
bound_table=table([NaN;1e-10],'VariableNames',{'nosweep_one_step_bound'});
save(old_file,'residual_history_gmres_tar','tar_variant','bound_table','-append');

paths=create_sweep_free_experiment(root,config);
assert(strcmp(first.experiment_name,paths.experiment_name));
failed=false;
try
    publish_sweep_free_experiment(paths);
catch err
    failed=strcmp(err.identifier,'nosweep:IncompleteExperiment');
end
assert(failed && isfile(stale));
write_run(paths,config,false);
bound_table=table();
save(fullfile(paths.online,comparison_name),'residual_history_gmres_tar','tar_variant','bound_table','-append');
second=publish_sweep_free_experiment(paths);
assert(strcmp(first.offline,second.offline) && strcmp(fileread(stale),'retained'));
assert(numel(dir(fullfile(second.online,'online_comparison-*.mat')))==1);
assert(isfile(fullfile(second.online,'baseline_sidsa.mat')));
current=load(old_file);
assert(isempty(current.bound_table));
reused=load_matching_plot_bounds(old_file,current);
assert(isequaln(reused.nosweep_one_step_bound,[NaN;1e-10]));
current.sigma_s_test=2;
assert(isempty(load_matching_plot_bounds(old_file,current)));
settings=struct('training_count',4,'residual_factor',0.01,'residual_growth',1, ...
    'drop_converged_training',true,'experiment','');
[~,comparison,saved_config]=select_sweep_free_plot_experiment(root,'adaptive',settings);
[histories,metrics,indices]=load_sweep_free_plot_baselines( ...
    root,comparison,saved_config,[1,2],1e-11,'');
assert(isequal(histories{1},[1,1e-12]) && metrics{1}.iterations==1 && indices(1)==1);
assert(isequal(histories{2},[1,1e-12]) && metrics{2}.iterations==1);
assert(numel(dir(fullfile(root,'offline_results','train*')))==1);
% An online filename colliding with a retained directory fails after the
% offline model has been installed. Both the old file and staged input survive.
paths=create_sweep_free_experiment(root,config);
write_run(paths,config,false);
basis=2*eye(2);
save(fullfile(paths.offline,'rom_model.mat'),'basis','-append');
fid=fopen(fullfile(paths.online,'true-residual'),'w'); fclose(fid);
failed=false;
try
    publish_sweep_free_experiment(paths);
catch err
    failed=contains(err.message,'Cannot replace a result directory');
end
assert(failed && strcmp(fileread(stale),'retained'));
old_model=load(fullfile(second.offline,'rom_model.mat'),'basis');
new_model=load(fullfile(paths.offline,'rom_model.mat'),'basis');
assert(isequal(old_model.basis,eye(2)) && isequal(new_model.basis,2*eye(2)));
fprintf('LATEST_EXPERIMENT_STORAGE_PASSED\n');
end

function write_run(paths,config,with_baselines)
model_config=config; model_config.output_paths=paths;
basis=eye(2);
save(fullfile(paths.offline,'config.mat'),'model_config');
save(fullfile(paths.offline,'rom_model.mat'),'model_config','basis');
sigma_s_test=1; sigma_a_test=2; rho_gmres_tol=1e-11;
sidsa_results=table(); gmres_dsa_results=table();
relative_residual_sidsa=[]; relative_residual_gmres_dsa=[];
if with_baselines
    sidsa_results=table(1,1,'VariableNames',{'sample','iterations'});
    gmres_dsa_results=sidsa_results;
    relative_residual_sidsa=[1,1e-12];
    relative_residual_gmres_dsa=relative_residual_sidsa;
end
save(fullfile(paths.online,'online_comparison-test-level-2.mat'), ...
    'sigma_s_test','sigma_a_test','rho_gmres_tol', ...
    'sidsa_results','gmres_dsa_results','relative_residual_sidsa','relative_residual_gmres_dsa');
end

function finish(root,previous_path)
path(previous_path);
if isfolder(root), rmdir(root,'s'); end
end
