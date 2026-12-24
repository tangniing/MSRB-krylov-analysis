function test_online_switches
% Real small-grid solves with all eight baseline/bound switch combinations.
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
generator = regexprep(generator,'N_training_s = \d+;','N_training_s = 3;');
generator = regexprep(generator,'N_training_a = \d+;','N_training_a = 3;');
write_text(fullfile(fixture,'generate_converged_snapshot_sidsa.m'),generator);
copyfile(fullfile(root,'offline_msrb_fgmres.m'),fixture);
copyfile(fullfile(root,'online_msrb_fgmres.m'),fixture);
model_file = prepare_model(fixture);

for si=[false,true]
    for gm=[false,true]
        for bounds=[false,true]
            name = sprintf('si%d-gm%d-bounds%d',si,gm,bounds);
            run_case(fixture,model_file,name,si,gm,bounds,true);
        end
    end
end
% Bounds can retain only the FFOM calculation, without reference solves.
run_case(fixture,model_file,'ffom-only',false,false,true,false);
fprintf('LATTICE_ONLINE_SWITCHES_PASSED: eight independent combinations and FFOM-only diagnostics.\n');
end

function model_file = prepare_model(fixture)
cd(fixture);
run(fullfile(fixture,'generate_converged_snapshot_sidsa.m'));
run(fullfile(fixture,'set_up_problem_and_discretization.m'));
nosweep_workflow_config = struct('N_training_s',3,'N_training_a',3, ...
    'pod_tol_ini',0.1,'total_aware_level',2,'normalize_snapshots',true, ...
    'residual_reduction_factor',1e-3,'residual_reduction_growth',1, ...
    'error_reduction_factor',0.1,'training_retirement_tol',1e-11, ...
    'drop_converged_training',true,'N_test',2,'max_iter',100, ...
    'rho_gmres_tol',1e-11,'plot_reference_solution',false, ...
    'enable_projection_diagnostics',false,'compare_sweep',false);
nosweep_workflow_config.output_paths = create_sweep_free_experiment(fixture,nosweep_workflow_config);
run(fullfile(fixture,'offline_msrb_fgmres.m'));
model_file = fullfile(nosweep_workflow_config.output_paths.offline,'rom_model.mat');
end

function run_case(fixture,model_file,name,si,gm,bounds,nosweep)
cd(fixture);
run(fullfile(fixture,'set_up_problem_and_discretization.m'));
load(model_file); % Load the actual exported bases and reduced operators.
nosweep_workflow_config = model_config;
nosweep_workflow_config.enable_sidsa = si;
nosweep_workflow_config.enable_gmres_dsa = gm;
nosweep_workflow_config.enable_bound_diagnostics = bounds;
nosweep_workflow_config.enable_nosweep_diagnostics = nosweep;
nosweep_workflow_config.output_paths.online = fullfile(fixture,'switch-results',name);
nosweep_workflow_config.output_paths.plot = fullfile(fixture,'plot',name);
run(fullfile(fixture,'online_msrb_fgmres.m'));
out = nosweep_workflow_config.output_paths.online;
files = dir(fullfile(out,'online_comparison-*.mat'));
assert(numel(files)==1);
saved = load(fullfile(files.folder,files.name));
assert(saved.enable_sidsa==si && saved.enable_gmres_dsa==gm);
assert(saved.enable_bound_diagnostics==bounds && saved.enable_nosweep_diagnostics==(bounds && nosweep));
expected = {};
if si, expected{end+1}='SIDSA'; end
if gm, expected{end+1}='GMRES-DSA'; end
expected{end+1}='AD-MSRB-FGMRES';
assert(isequal(saved.methods,expected));
assert(height(saved.online_summary)==numel(expected) && all(saved.online_summary.all_converged));
assert(height(saved.sidsa_results)==2*double(si));
assert(height(saved.gmres_dsa_results)==2*double(gm));
assert(size(saved.relative_residual_sidsa,1)==2*double(si));
assert(size(saved.relative_residual_gmres_dsa,1)==2*double(gm));
assert(height(saved.gmres_results)==2 && all(saved.gmres_results.converged));
g=saved.gmres_results;
assert(all(g.solve_seconds>=0));
assert(all(g.solve_seconds==g.solve_wall_seconds-g.bound_seconds-g.direction_capture_seconds));
assert(all(g.total_seconds==g.solve_seconds+g.dsa_setup_seconds+g.rhs_seconds+g.operator_seconds));
assert(saved.online_summary.mean_bound_seconds(end)==mean(g.bound_seconds));
assert(saved.online_summary.mean_seconds(end)==mean(g.total_seconds));
if si, assert(all(saved.sidsa_results.method=="SIDSA")); end
if gm, assert(all(saved.gmres_dsa_results.method=="GMRES-DSA")); end
assert(~isempty(dir(fullfile(out,'sidsa_metrics-*.txt')))==si);
assert(~isempty(dir(fullfile(out,'gmres_dsa_metrics-*.txt')))==gm);
assert(isfile(fullfile(out,'ffom_bounds.txt'))==bounds);
assert(isfile(fullfile(fixture,'plot',name,'ffom_bounds.png'))==bounds);
assert(isempty(saved.bound_table)==~bounds);
assert(all(saved.gmres_results.bound_seconds>0)==bounds);
assert(all(saved.gmres_results.deployment_sweeps==saved.gmres_results.iterations+1));
assert(saved.online_summary.mean_residual_inf(end)==mean(saved.gmres_results.residual_inf));
if ~bounds
    assert(all(isnan(saved.inexactness_gmres_tar),'all') && all(isnan(saved.fom_residual_gmres_tar),'all'));
    assert(all(saved.gmres_results.bound_seconds==0));
else
    assert(all(isfinite(saved.bound_table.defect(saved.bound_table.step>0))));
end
assert(isfile(fullfile(out,'nosweep_bounds.txt'))==(bounds && nosweep));
if bounds && nosweep
    assert(~isempty(saved.nosweep_diagnostics));
    assert(all(saved.gmres_results.nosweep_reference_sweeps>0));
else
    assert(isempty(saved.nosweep_diagnostics) && isempty(saved.nosweep_diagnostic_costs));
    assert(all(saved.gmres_results.nosweep_reference_sweeps==0));
    assert(all(saved.gmres_results.direction_capture_seconds==0));
end
fprintf('VERIFIED_SWITCHES %s\n',name);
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
