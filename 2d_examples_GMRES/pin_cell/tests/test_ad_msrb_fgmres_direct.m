function test_ad_msrb_fgmres_direct
% Real transport sweeps on an isolated 4 x 4 mesh, with nine training samples.
project_dir = fileparts(fileparts(mfilename('fullpath')));
fixture = tempname;
mkdir(fixture);
mkdir(fullfile(fixture,'rom'));
previous_dir = pwd;
previous_path = path;
cleanup = onCleanup(@() cleanup_fixture(fixture,previous_dir,previous_path));
addpath(fullfile(project_dir,'rom'));
setup = fileread(fullfile(project_dir,'set_up_problem_and_discretization.m'));
setup = strrep(setup,'Nx = 80;','Nx = 4;');
setup = strrep(setup,'Ny = 80;','Ny = 4;');
setup = strrep(setup,'Ntheta = 30;','Ntheta = 4;');
setup = strrep(setup,'Nz = 6;','Nz = 2;');
folders = {'spatial_discretization','getLebedevSphere','materials', ...
    'ifem_solver','rom','solvers','fgmres'};
for i = 1:numel(folders)
    setup = strrep(setup,sprintf('addpath("%s")',folders{i}), ...
        sprintf('addpath(''%s'')',strrep(fullfile(project_dir,folders{i}),'''','''''')));
end
write_text(fullfile(fixture,'set_up_problem_and_discretization.m'),setup);
generator = fileread(fullfile(project_dir,'generate_converged_snapshot_sidsa.m'));
generator = strrep(generator,'N_training_s = 7;','N_training_s = 3;');
generator = strrep(generator,'N_training_a = 7;','N_training_a = 3;');
generator_file = fullfile(fixture,'generate_converged_snapshot_sidsa.m');
write_text(generator_file,generator);
run_entry(generator_file);

% Capture independent Arnoldi defects for comparison, only in this test copy.
offline = fileread(fullfile(project_dir,'offline_msrb_fgmres.m'));
offline = [offline newline ...
    'save(fullfile(offline_dir,''test_state.mat''),''inexactness'',''v_gmres'',''training_parameters'',' ...
    '''fgmres_residual'',''rnorm'',''bnorm'',''U_cor'',''S_cor'',''active_samples'');' newline];
write_text(fullfile(fixture,'offline_msrb_fgmres.m'),offline);
copyfile(fullfile(project_dir,'online_msrb_fgmres.m'), ...
    fullfile(fixture,'online_msrb_fgmres.m'));
entry = fileread(fullfile(project_dir,'run_ad_msrb_fgmres_direct.m'));
entry = strrep(entry,'N_training_s = 7;','N_training_s = 3;');
entry = strrep(entry,'N_training_a = 7;','N_training_a = 3;');
% Keep this fixture independent of the user's current evaluation count.
entry = regexprep(entry,'epsilon_workflow_config\.evaluation_sample_count = [^;]+;', ...
    'epsilon_workflow_config.evaluation_sample_count = 5;');
entry = regexprep(entry,'epsilon_workflow_config\.N_test = [^;]+;', ...
    'epsilon_workflow_config.N_test = 3;');
entry_file = fullfile(fixture,'run_ad_msrb_fgmres_direct.m');
write_text(entry_file,entry);
experiment_name = 'preserve-nosweep-run';
mkdir(fullfile(fixture,'online-results'));
assert(isfolder(fullfile(fixture,'offline-results','worklogs')));
save(fullfile(fixture,'online-results','latest_run.mat'),'experiment_name');
write_text(fullfile(fixture,'offline-results','worklogs','workflow.txt'),'preserve-nosweep-log');
run_entry(entry_file);

latest = load(fullfile(fixture,'online-results','latest_epsilon_run.mat'));
archive = fullfile(fixture,'offline-results',latest.experiment_name);
assert(contains(latest.experiment_name,'epsilon5-seed10086'));
assert(isfolder(fullfile(fixture,'online-results',latest.experiment_name)));
previous_latest = load(fullfile(fixture,'online-results','latest_run.mat'));
assert(strcmp(previous_latest.experiment_name,'preserve-nosweep-run'));
assert(strcmp(fileread(fullfile(fixture,'offline-results','worklogs','workflow.txt')),'preserve-nosweep-log'));
assert(~isfile(fullfile(archive,'defect_comparison.txt')));
stages = readtable(fullfile(archive,'workflow_stage_times.txt'));
assert(isequal(string(stages.stage),["set_up_problem_and_discretization"; ...
    "offline_msrb_fgmres";"online_msrb_fgmres"]));
assert(all(isfinite(stages.seconds) & stages.seconds>0));
config = load(fullfile(archive,'config.mat'));
assert(strcmp(config.model_config.pod_selection_policy,'all-levels-direct-defect-subset-v1'));
assert(isfield(config,'epsilon_workflow_config'));
assert(abs(stages.seconds(1)-config.epsilon_workflow_config.setup_seconds)<1e-9, ...
    'Online per-sample setup times must not overwrite the workflow setup time.');
check_online(fullfile(fixture,'online-results',latest.experiment_name),2);
online_dir = fullfile(fixture,'online-results',latest.experiment_name);
rates = readtable(fullfile(online_dir,'online_reduction_summary.txt'));
samples = readtable(fullfile(online_dir,'online_reduction_samples.txt'));
archive_file = dir(fullfile(online_dir,'online_comparison-*.mat'));
online = load(fullfile(online_dir,archive_file.name));
assert(isequal(rates.level,[1;2]) && all(rates.target==1e-2));
for m = 1:2
    ids = find(online.gmres_results.iterations>=m);
    observed = online.residual_history_gmres_tar(ids,m+1)./online.residual_history_gmres_tar(ids,m);
    rows = samples.level==m & samples.attempted==1;
    assert(isequal(samples.sample(rows),ids) && all(abs(samples.residual_ratio(rows)-observed)<1e-12));
    assert(rates.attempted(m)==numel(ids) && rates.passed(m)==nnz(observed<=rates.target(m)));
end
state = load(fullfile(archive,'test_state.mat'));
saved_timing = dir(fullfile(archive,'offline_timing_*.mat'));
raw = load(fullfile(archive,saved_timing.name));
evaluation = readtable(fullfile(archive,'epsilon_evaluation_times.txt'));
breakdown = readtable(fullfile(archive,'offline_time_breakdown.txt'));
totals = readtable(fullfile(archive,'offline_totals.txt'));
assert(height(evaluation)==2 && all(evaluation.evaluation_samples==5));
assert(totals.variant=="adaptive-epsilon" && totals.diagnostic_seconds==0);
assert(abs(totals.evaluation_seconds-sum(evaluation.evaluation_seconds))<1e-9);
assert(max(abs(breakdown.evaluation_seconds-evaluation.evaluation_seconds))<1e-9);
assert(all(evaluation.other_seconds>=-1e-9));
assert(all(evaluation.sample_seconds>=evaluation.rom_solve_seconds+evaluation.sweep_seconds-1e-9));
assert(all(raw.offline_timing.total_sweeps== ...
    raw.offline_timing.correction_sweeps+raw.offline_timing.arnoldi_sweeps+evaluation.sweeps'));

stream = RandStream('mt19937ar','Seed',10086);
for level = 1:2
    active = find(raw.offline_timing.active_training(:,level));
    expected_ids = sort(active(randperm(stream,numel(active),5)));
    selection = readtable(fullfile(archive,sprintf('pod_selection_%d_0.1.txt',level)));
    trials = readtable(fullfile(archive,sprintf('epsilon_trials_%d.txt',level)));
    assert(isequal(selection.sample,expected_ids));
    assert(isequal(selection{:,{'sigma_s','sigma_a'}},state.training_parameters(expected_ids,:)));
    assert(all(selection.subset_certified) && all(selection.defect<=selection.budget));
    assert(max(abs(selection.defect-state.inexactness(level,expected_ids)'))<1e-10, ...
        'Acceptance defects must match those recomputed by the normal Arnoldi update.');
    if level==1
        assert(all(selection.budget==1e-2));
    else
        ratio = state.fgmres_residual(level-1,expected_ids)'./state.rnorm(expected_ids);
        assert(max(abs(selection.budget-1e-2*sqrt(1-ratio.^2)))<1e-12);
    end
    for candidate = unique(trials.candidate)'
        assert(isequal(trials.sample(trials.candidate==candidate),expected_ids));
    end
    assert(sum(trials.sweeps)==evaluation.sweeps(level));
    assert(abs(sum(trials.sweep_seconds)-evaluation.sweep_seconds(level))<1e-9);
    assert(abs(sum(trials.rom_solve_seconds)-evaluation.rom_solve_seconds(level))<1e-9);
end

% Fewer than five active samples: evaluate exactly those IDs. Also check that
% invalid contraction budgets cause an honest full-rank fallback.
cd(fixture);
run(fullfile(fixture,'set_up_problem_and_discretization.m'));
global SigmaTotal SigmaScattering
old_total = SigmaTotal;
old_scatter = SigmaScattering;
old_rng = rng;
active = state.active_samples(1:3);
Q = reshape(state.v_gmres(:,2,:),size(state.v_gmres,1),9);
[~,~,subset] = select_pod_tolerance_direct(state.U_cor,state.S_cor,Q, ...
    state.training_parameters,state.fgmres_residual,state.rnorm,state.bnorm,2, ...
    0.1,0.1,0.01,active,5,RandStream('mt19937ar','Seed',10086));
assert(isequal(subset.sample,sort(active(:))));
assert(isequal(rng,old_rng));
assert(isequal(SigmaTotal,old_total) && isequal(SigmaScattering,old_scatter));
stagnated = state.fgmres_residual;
stagnated(1,:) = state.rnorm';
lastwarn('');
[~,rank,failed,failed_trials] = select_pod_tolerance_direct(state.U_cor,state.S_cor,Q, ...
    state.training_parameters,stagnated,state.rnorm,state.bnorm,2, ...
    0.1,0.1,0.01,active,5,RandStream('mt19937ar','Seed',10086));
[~,warning_id] = lastwarn;
assert(strcmp(warning_id,'epsilon:UncertifiedPOD'));
assert(rank==numel(state.S_cor) && ~any(failed.subset_certified));
assert(numel(unique(failed_trials.rank))==numel(unique(failed_trials.candidate)));
assert(isequal(rng,old_rng));

% A loose retirement threshold must stop the workflow once all samples retire.
retiring_entry = strrep(entry,'training_retirement_tol = 1e-11;', ...
    'training_retirement_tol = 0.9;');
assert(~strcmp(retiring_entry,entry));
retiring_entry = strrep(retiring_entry,'enable_online_reduction_check = true;', ...
    'enable_online_reduction_check = false;');
write_text(entry_file,retiring_entry);
run_entry(entry_file);
retired_latest = load(fullfile(fixture,'online-results','latest_epsilon_run.mat'));
assert(strcmp(retired_latest.experiment_name,latest.experiment_name));
retired_archive = fullfile(fixture,'offline-results',retired_latest.experiment_name);
retired_ranks = readtable(fullfile(retired_archive,'ranks.txt'));
retired_times = readtable(fullfile(retired_archive,'epsilon_evaluation_times.txt'));
assert(height(retired_ranks)==1 && height(retired_times)==1);
check_online(fullfile(fixture,'online-results',retired_latest.experiment_name),1);
assert(isequaln(rates,readtable(fullfile(online_dir,'online_reduction_summary.txt'))) && ...
    isequaln(samples,readtable(fullfile(online_dir,'online_reduction_samples.txt'))));
fprintf('EPSILON_WORKFLOW_PASSED: direct defects, subsets, timing, isolation, retirement and online solves.\n');
end

function check_online(online_dir,expected_levels)
files = dir(fullfile(online_dir,sprintf('online_comparison-*-level-%d.mat',expected_levels)));
assert(isscalar(files));
saved = load(fullfile(online_dir,files.name));
assert(saved.tar_variant=="adaptive-epsilon");
assert(numel(saved.methods)==1 && contains(saved.methods{1},'direct defect'));
assert(~saved.enable_sidsa && ~saved.enable_gmres_dsa && ~saved.enable_bound_diagnostics ...
    && ~saved.enable_nosweep_diagnostics);
assert(isempty(saved.gmres_dsa_results) && isempty(saved.sidsa_results));
assert(height(saved.gmres_results)==3 && all(saved.gmres_results.converged));
assert(all(saved.gmres_results.relative_residual_2<=saved.rho_gmres_tol));
assert(saved.max_iter==50 && saved.rho_gmres_tol==1e-11);
assert(all(isfinite(saved.gmres_results.total_seconds) & saved.gmres_results.total_seconds>0));
assert(all(saved.gmres_results.nosweep_reference_sweeps==0));
assert(size(saved.residual_history_gmres_tar,1)==3);
summary = readtable(fullfile(online_dir,'online_summary.txt'),'Delimiter','\t');
assert(height(summary)==1 && summary.test_samples==3 && saved.online_summary.all_converged);
metrics = readtable(fullfile(online_dir,'all_methods.txt'),'Delimiter','\t');
assert(height(metrics)==3);
assert(~isfile(fullfile(online_dir,'nosweep_bounds.txt')) && ...
    ~isfile(fullfile(online_dir,'ffom_bounds.txt')));
end

function run_entry(filename)
run(filename);
end

function write_text(filename,contents)
fid = fopen(filename,'w');
assert(fid>=0);
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s',contents);
end

function cleanup_fixture(fixture,previous_dir,previous_path)
cd(previous_dir);
path(previous_path);
if isfolder(fixture), rmdir(fixture,'s'); end
end
