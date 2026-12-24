function test_adaptive_workflow
% Real lattice sweeps: all-level selection, partial retirement and early stop.
root = fileparts(fileparts(mfilename('fullpath')));
sandbox = tempname;
fixture = fullfile(sandbox,'example');
mkdir(fixture);
copyfile(fullfile(root,'..','restore_fgmres_model.m'),sandbox);
mkdir(fullfile(fixture,'rom'));
old_dir = pwd;
old_path = path;
cleanup = onCleanup(@() restore_fixture(sandbox,old_dir,old_path)); %#ok<NASGU>
addpath(fullfile(root,'rom'));
setup = fileread(fullfile(root,'set_up_problem_and_discretization.m'));
setup = strrep(setup,'Nx = 50;','Nx = 5;');
setup = strrep(setup,'Ny = 50;','Ny = 5;');
setup = strrep(setup,'Ntheta = 40;','Ntheta = 4;');
setup = strrep(setup,'Nz = 6;','Nz = 2;');
folders = {'spatial_discretization','getLebedevSphere','materials', ...
    'ifem_solver','rom','solvers','fgmres'};
for k=1:numel(folders)
    folder = folders{k};
    setup = strrep(setup,sprintf('addpath("%s/")',folder),sprintf('addpath("%s")',folder));
    setup = strrep(setup,sprintf('addpath("%s")',folder), ...
        sprintf('addpath(''%s'')',strrep(fullfile(root,folder),'''','''''')));
end
write_text(fullfile(fixture,'set_up_problem_and_discretization.m'),setup);
generator = fileread(fullfile(root,'generate_converged_snapshot_sidsa.m'));
generator = strrep(generator,'N_training_s = 11;','N_training_s = 3;');
generator = strrep(generator,'N_training_a = 11;','N_training_a = 3;');
generator_file = fullfile(fixture,'generate_converged_snapshot_sidsa.m');
write_text(generator_file,generator);
run_entry(generator_file);

offline = fileread(fullfile(root,'offline_msrb_fgmres.m'));
offline = [offline newline ...
    'save(fullfile(offline_dir,''test_state.mat''),''active_training'',''fgmres_residual'',' ...
    '''bnorm'',''matrix_H'',''f_correction_snapshot_gmres_list'');' newline];
write_text(fullfile(fixture,'offline_msrb_fgmres.m'),offline);
check_standalone_offline(fixture);
copyfile(fullfile(root,'online_msrb_fgmres.m'),fullfile(fixture,'online_msrb_fgmres.m'));
entry = fileread(fullfile(root,'run_ad_msrb_fgmres_sweep_free.m'));
entry = strrep(entry,'nosweep_workflow_config = setup_lattice_fgmres(''sweep-free'');', ...
    sprintf(['nosweep_workflow_config = setup_lattice_fgmres(''sweep-free'');\n' ...
    'nosweep_workflow_config.N_training_s = 3; nosweep_workflow_config.N_training_a = 3;\n' ...
    'nosweep_workflow_config.N_test = 2; nosweep_workflow_config.total_aware_level = 3;\n' ...
    'nosweep_workflow_config.residual_reduction_factor = 1e-3;\n' ...
    'nosweep_workflow_config.residual_reduction_growth = 5;\n' ...
    'nosweep_workflow_config.drop_converged_training = true;\n' ...
    'nosweep_workflow_config.training_retirement_tol = 1e-11;\n' ...
    'nosweep_workflow_config.enable_bound_diagnostics = false;\n' ...
    'nosweep_workflow_config.enable_nosweep_diagnostics = false;']));
entry_file = fullfile(fixture,'run_ad_msrb_fgmres_sweep_free.m');

% First retain all directions to measure the actual first-level residuals.
write_text(entry_file,strrep(entry,'drop_converged_training = true;','drop_converged_training = false;'));
run_entry(entry_file);
[archive,model,state] = inspect_run(fixture);
assert(~model.drop_converged_training);
assert(numel(model.trained_ranks)==3);
assert(norm(model.residual_reduction_factors-[1e-3,5e-3,2.5e-2],inf)<1e-15);
assert(strcmp(model.pod_selection_policy,'all-levels-residual-reduction-v1'));
assert(all(state.active_training(:,1)));
for level=1:3
    files = dir(fullfile(archive,sprintf('pod_selection_%d_*.txt',level)));
    assert(numel(files)==1,'Every trained level must save its selection report.');
    report = readtable(fullfile(files.folder,files.name));
    assert(all(report.residual_reduction_factor==model.residual_reduction_factors(level)));
    if level==1
        assert(all(report.previous_ratio==0));
        assert(all(abs(report.budget-1e-3)<1e-14));
    end
end
ratios = state.fgmres_residual(1,:)'./state.bnorm;
sorted = sort(ratios);
[gap,index] = max(diff(sorted));
assert(gap>0 && all(isfinite(ratios)) && max(ratios)<0.9);
threshold = (sorted(index)+sorted(index+1))/2;

% Select a threshold between actual residuals to retire only some samples.
partial = regexprep(entry,'training_retirement_tol = [^;]+;', ...
    sprintf('training_retirement_tol = %.17g;',threshold));
write_text(entry_file,partial);
run_entry(entry_file);
[~,model,state] = inspect_run(fixture);
assert(model.drop_converged_training && model.training_retirement_tol==threshold);
expected = state.fgmres_residual(1,:)'./state.bnorm>threshold;
expected = expected & reshape(state.matrix_H(2,1,:),[],1)>0;
assert(any(expected) && any(~expected));
assert(isequal(state.active_training(:,2),expected));
assert(all(state.f_correction_snapshot_gmres_list{2}(:,~expected)==0,'all'));
assert(any(state.f_correction_snapshot_gmres_list{2}(:,expected)~=0,'all'));

% All retired: publish one completed ROM level and solve online with that model.
retiring = regexprep(entry,'training_retirement_tol = [^;]+;', ...
    'training_retirement_tol = 0.9;');
write_text(entry_file,retiring);
run_entry(entry_file);
[archive,model,state] = inspect_run(fixture);
assert(numel(model.trained_ranks)==1 && model.total_aware_level==3);
assert(~any(state.active_training(:,2:end),'all'));
assert(height(readtable(fullfile(archive,'ranks.txt')))==1);
totals = readtable(fullfile(archive,'offline_totals.txt'));
assert(totals.completed_levels==1);
assert(isfile(fullfile(archive,'workflow.txt')));
check_replay(fixture,archive,model.output_paths.online);
fprintf('LATTICE_ADAPTIVE_WORKFLOW_PASSED: all-level targets, partial retirement, early stop and online solves.\n');
end

function check_standalone_offline(fixture)
run(fullfile(fixture,'set_up_problem_and_discretization.m'));
% Only the training grid differs from the standalone Table 4 defaults.
nosweep_workflow_config.N_training_s = 3;
nosweep_workflow_config.N_training_a = 3;
run(fullfile(fixture,'offline_msrb_fgmres.m'));
assert(model_config.total_aware_level==3 && model_config.pod_tol_ini==1e-1);
assert(norm(model_config.residual_reduction_factors-[1e-3,1e-2,1e-1],inf)<1e-15);
assert(model_config.drop_converged_training && model_config.training_retirement_tol==1e-11);
assert(model_config.max_iter==50 && offline_totals.snapshot_solver=="sidsa");
breakdown=offline_time_breakdown; totals=offline_totals;
assert(all(abs(breakdown.selection_seconds-breakdown.evaluation_seconds ...
    -breakdown.operator_construction_seconds)<1e-9));
assert(abs(totals.selection_seconds-sum(breakdown.selection_seconds))<1e-9);
parts = breakdown.selection_seconds+breakdown.basis_construction_seconds ...
    +breakdown.additional_arnoldi_seconds+breakdown.additional_sweep_seconds;
assert(all(abs(breakdown.four_parts_seconds-parts)<1e-9));
assert(all(abs(breakdown.total_seconds-parts-breakdown.other_level_seconds)<1e-9));
assert(abs(totals.total_seconds-sum(parts)-totals.other_seconds)<1e-9);
assert(offline_totals.snapshot_seconds>0 && offline_totals.total_with_snapshots_seconds== ...
    offline_totals.total_seconds+offline_totals.snapshot_seconds);
assert(offline_totals.setup_seconds>0 && offline_totals.setup_seconds==model_config.setup_seconds);
assert(~isfolder(fullfile(fixture,'online-results')));
end

function [archive,model,state] = inspect_run(fixture)
latest = load(fullfile(fixture,'online-results','latest_run.mat'));
archive = fullfile(fixture,'offline-results',latest.experiment_name);
saved = load(fullfile(archive,'config.mat'));
model = saved.model_config;
state = load(fullfile(archive,'test_state.mat'));
online_dir = fullfile(fixture,'online-results',latest.experiment_name);
files = dir(fullfile(online_dir,'online_comparison-*.mat'));
assert(numel(files)==1);
online = load(fullfile(files.folder,files.name));
assert(online.total_aware_level_rom==numel(model.trained_ranks));
assert(height(online.gmres_results)==2 && all(online.gmres_results.converged));
assert(all(online.gmres_results.relative_residual_2<=model.rho_gmres_tol));
end

function run_entry(filename)
run(filename);
end

function write_text(filename,contents)
fid = fopen(filename,'w');
assert(fid>=0);
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',contents);
end

function restore_fixture(fixture,old_dir,old_path)
cd(old_dir);
path(old_path);
if isfolder(fixture), rmdir(fixture,'s'); end
end

function check_replay(fixture,archive,paired)
assert(isfile(fullfile(archive,'workflow.pdf')) && isfile(fullfile(paired,'workflow.pdf')));
assert(strcmp(fileread(fullfile(archive,'workflow.txt')),fileread(fullfile(paired,'workflow.txt'))));
% Start in a fresh workspace with a one-level model after early retirement.
clear global
fgmres_model_file = fullfile(archive,'rom_model.mat');
run(fullfile(fixture,'online_msrb_fgmres.m'));
assert(fgmres_from_disk && total_aware_level_rom==1 && ~strcmp(paired,online_dir));
filename = "online_comparison-"+result_tag+".mat";
original = load(fullfile(paired,filename));
replayed = load(fullfile(online_dir,filename));
assert(isequal(original.sigma_s_test,replayed.sigma_s_test));
assert(isequal(original.sigma_a_test,replayed.sigma_a_test));
assert(isequal(original.methods,replayed.methods));
assert(isequaln(original.residual_history_gmres_tar,replayed.residual_history_gmres_tar));
end
