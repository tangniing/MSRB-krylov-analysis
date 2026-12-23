function test_adaptive_workflow
% Real lattice sweeps: all-level selection, partial retirement and early stop.
root = fileparts(fileparts(mfilename('fullpath')));
fixture = tempname;
mkdir(fixture);
mkdir(fullfile(fixture,'rom'));
old_dir = pwd;
old_path = path;
cleanup = onCleanup(@() restore_fixture(fixture,old_dir,old_path)); %#ok<NASGU>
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
copyfile(fullfile(root,'online_msrb_fgmres.m'),fullfile(fixture,'online_msrb_fgmres.m'));
entry = fileread(fullfile(root,'run_ad_msrb_fgmres_sweep_free.m'));
entry = regexprep(entry,'N_training_s = \d+;','N_training_s = 3;');
entry = regexprep(entry,'N_training_a = \d+;','N_training_a = 3;');
entry = regexprep(entry,'N_test = \d+;','N_test = 2;');
entry = regexprep(entry,'total_aware_level = \d+;','total_aware_level = 3;');
entry = regexprep(entry,'residual_reduction_factor = [^;]+;','residual_reduction_factor = 1e-3;');
entry = regexprep(entry,'residual_reduction_growth = [^;]+;','residual_reduction_growth = 5;');
entry = strrep(entry,'enable_bound_diagnostics = true;','enable_bound_diagnostics = false;');
entry = strrep(entry,'enable_nosweep_diagnostics = true;','enable_nosweep_diagnostics = false;');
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
fprintf('LATTICE_ADAPTIVE_WORKFLOW_PASSED: all-level targets, partial retirement, early stop and online solves.\n');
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
