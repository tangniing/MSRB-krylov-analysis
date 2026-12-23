function test_sidsa_snapshot_generation
% Exercise convergence, iteration-limit retention, logs and genuine failures.
project_dir = fileparts(fileparts(mfilename('fullpath')));
fixture_dir = tempname;
mkdir(fixture_dir);
mkdir(fullfile(fixture_dir,'rom'));
previous_path = path;
previous_dir = pwd;
previous_diary_file = get(0,'DiaryFile');
previous_diary_state = get(0,'Diary');
cleanup = onCleanup(@() cleanup_fixture(fixture_dir,previous_dir,previous_path)); %#ok<NASGU>
addpath(fullfile(project_dir,'rom'));

setup_text = fileread(fullfile(project_dir,'set_up_problem_and_discretization.m'));
setup_text = strrep(setup_text,'Nx = 50;','Nx = 5;');
setup_text = strrep(setup_text,'Ny = 50;','Ny = 5;');
setup_text = strrep(setup_text,'Ntheta = 40;','Ntheta = 4;');
setup_text = strrep(setup_text,'Nz = 6;','Nz = 2;');
folders = {'spatial_discretization','getLebedevSphere','materials', ...
    'ifem_solver','rom','solvers','fgmres'};
for index = 1:numel(folders)
    folder = folders{index};
    setup_text = strrep(setup_text,sprintf('addpath("%s/")',folder),sprintf('addpath("%s")',folder));
    quoted_path = strrep(fullfile(project_dir,folder),'''','''''');
    setup_text = strrep(setup_text,sprintf('addpath("%s")',folder), ...
        sprintf('addpath(''%s'')',quoted_path));
end
write_text(fullfile(fixture_dir,'set_up_problem_and_discretization.m'),setup_text);

script_text = fileread(fullfile(project_dir,'generate_converged_snapshot_sidsa.m'));
script_text = strrep(script_text,'N_training_s = 11;','N_training_s = 2;');
script_text = strrep(script_text,'N_training_a = 11;','N_training_a = 2;');
script_text = regexprep(script_text,'snapshot_max_iter = \d+;', 'snapshot_max_iter = 200;');
script_file = fullfile(fixture_dir,'generate_converged_snapshot_sidsa.m');
write_text(script_file,script_text);
run_generator(script_file);

data_dir = fullfile(fixture_dir,'data');
tag = '-5-5-train4';
saved = load(fullfile(data_dir,['snapshot_timing' tag '.mat']));
dataset = saved.dataset;
samples = saved.sample_timing;
summary = saved.timing_summary;
assert(strcmp(dataset.solver,'sidsa'));
assert(dataset.all_converged && all(dataset.converged) && isempty(dataset.unconverged_samples));
assert(strcmp(dataset.unconverged_policy,'retain-final-iterate'));
assert(dataset.N_training_s==2 && dataset.N_training_a==2);
assert(isequal(dataset.training_parameters,[0.5 95;0.5 105;1.5 95;1.5 105]));
assert(height(samples)==4 && summary.training_samples==4 && summary.solver=="sidsa");
assert(all(samples.iterations>0 & samples.iterations<=dataset.max_iter));
assert(isequal(samples.solve_sweeps,samples.iterations));
phase_names = {'cross_section','rhs','dsa_setup','sidsa_solve', ...
    'true_residual_check','angular_reconstruction'};
phase_times = samples{:,phase_names};
assert(all(isfinite(phase_times),'all') && all(phase_times>=0,'all'));
assert(all(sum(phase_times,2)<=samples.sample_total+1e-6));
assert(all(samples.solve_sweep_seconds+samples.dsa_apply_seconds<=samples.sidsa_solve+1e-6));
assert(max(abs(summary{1,phase_names}-sum(phase_times,1)))<1e-9);
assert(abs(summary.samples_total-sum(samples.sample_total))<1e-9);
assert(summary.total_seconds>=summary.setup+summary.allocation+summary.samples_total+summary.save-1e-6);

residuals = readmatrix(fullfile(data_dir,['residual-snapshot' tag '.txt']));
history = readmatrix(fullfile(data_dir,['residual-history' tag '.txt']));
angular_gap = readmatrix(fullfile(data_dir,['angular-density-difference' tag '.txt']));
assert(all(isfinite(residuals) & residuals<=dataset.residual_tol));
assert(all(isfinite(angular_gap) & angular_gap<=dataset.residual_tol));
for sample = 1:4
    assert(history(sample,1)==1);
    assert(history(sample,samples.iterations(sample)+1)<=dataset.sidsa_tol);
    assert(all(isnan(history(sample,samples.iterations(sample)+2:end))));
end
rho_file = fullfile(data_dir,['rho_snapshot' tag '.mat']);
rho_before = read_rom_matrix(rho_file,4);
assert(isequal(size(rho_before),[100,4]));
angular = read_rom_matrix(fullfile(data_dir,['f_snapshot' tag '.mat']),4);
assert(isequal(size(angular),[800,4]));
assert(all(abs(dataset.true_relative_residual-residuals)<=1e-14*max(abs(residuals),realmin)));
log_file = dataset.worklog_file;
assert(contains(fileread(log_file),'All 4 snapshots saved'));
assert(contains(fileread(log_file),'Run completed.'));
assert(isfile(strrep(log_file,'.txt','.pdf')));
assert(strcmp(get(0,'DiaryFile'),previous_diary_file));
assert(strcmp(get(0,'Diary'),previous_diary_state));

% A deliberately insufficient iteration limit must retain all four samples.
limited_text = strrep(script_text,'snapshot_max_iter = 200;','snapshot_max_iter = 1;');
assert(~strcmp(limited_text,script_text));
write_text(script_file,limited_text);
run_generator(script_file);
limited = load(fullfile(data_dir,['snapshot_timing' tag '.mat']));
assert(all(limited.sample_timing.iterations==1));
assert(~limited.dataset.all_converged && ~any(limited.dataset.converged));
assert(isequal(limited.dataset.unconverged_samples,(1:4)'));
assert(all(isfinite(limited.dataset.true_relative_residual) & ...
    limited.dataset.true_relative_residual>limited.dataset.residual_tol));
convergence = readtable(fullfile(fixture_dir,limited.dataset.convergence_file));
assert(height(convergence)==4 && ~any(convergence.converged));
limited_rho = read_rom_matrix(rho_file,4);
assert(isequal(size(limited_rho),[100,4]) && all(isfinite(limited_rho),'all'));
assert(all(vecnorm(limited_rho)>0) && ~isequal(limited_rho,rho_before));
limited_angular = read_rom_matrix(fullfile(data_dir,['f_snapshot' tag '.mat']),4);
assert(isequal(size(limited_angular),[800,4]) && all(isfinite(limited_angular),'all'));
assert(all(vecnorm(limited_angular)>0));
assert(~strcmp(limited.dataset.worklog_file,log_file));
log_file = limited.dataset.worklog_file;
log_text = fileread(log_file);
assert(contains(log_text,'Retaining the final iterate and continuing.'));
assert(contains(log_text,'0 converged, 4 unconverged'));
assert(contains(log_text,'Run completed.'));
assert(strcmp(get(0,'DiaryFile'),previous_diary_file));
assert(strcmp(get(0,'Diary'),previous_diary_state));

% Nonfinite results remain genuine errors and must not replace published data.
summary_file = fullfile(data_dir,['timing-summary' tag '.txt']);
summary_before = fileread(summary_file);
failing_text = strrep(limited_text, ...
    'true_relative_residual(training_sample) = residual_norm/residual_scale;', ...
    'true_relative_residual(training_sample) = NaN;');
assert(~strcmp(failing_text,limited_text));
write_text(script_file,failing_text);
expected_failure = false;
try
    run_generator(script_file);
catch err
    assert(strcmp(err.identifier,'snapshots:SIDSANonfinite'),err.message);
    expected_failure = true;
end
assert(expected_failure,'A nonfinite sample must not be accepted.');
assert(isequal(read_rom_matrix(rho_file,4),limited_rho));
assert(strcmp(fileread(summary_file),summary_before));
assert(strcmp(pwd,previous_dir));
logs = dir(fullfile(fixture_dir,'offline-results','worklogs','snapshot_sidsa','*.txt'));
assert(numel(logs)==3,'Every invocation must preserve its own log.');
[~,last] = max([logs.datenum]);
log_file = fullfile(logs(last).folder,logs(last).name);
assert(contains(fileread(log_file),'Run failed:'));
assert(contains(fileread(log_file),'nonfinite solution or residual'));
assert(strcmp(get(0,'DiaryFile'),previous_diary_file));
assert(strcmp(get(0,'Diary'),previous_diary_state));
fprintf('PASS: SI-DSA convergence, timing, iteration-limit retention, logs and failed-run preservation.\n');
end

function run_generator(script_file)
run(script_file);
end

function write_text(filename,contents)
fid = fopen(filename,'w');
assert(fid>=0,'Cannot create test fixture.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',contents);
end

function cleanup_fixture(fixture_dir,previous_dir,previous_path)
cd(previous_dir);
path(previous_path);
if isfolder(fixture_dir), rmdir(fixture_dir,'s'); end
end
