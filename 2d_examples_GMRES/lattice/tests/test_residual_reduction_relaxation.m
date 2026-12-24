function test_residual_reduction_relaxation
% Run in a separate MATLAB batch session: the transport fixture uses globals.
root = fileparts(fileparts(mfilename('fullpath')));
old_path = path;
work = tempname;
mkdir(work);
cleanup = onCleanup(@() restore_test(old_path,work)); %#ok<NASGU>
addpath(fullfile(root,'rom'));

offline = fileread(fullfile(root,'offline_msrb_fgmres.m'));
settings_end = strfind(offline,'case_results = fileparts(');
settings_start = strfind(offline,'offline_body_timer = tic;');
settings = offline(settings_start(1):settings_end(1)-1);
expected = [1e-3,5e-3,2.5e-2,1.25e-1];

fgmres_defaults = setup_lattice_fgmres();
nosweep_workflow_config = fgmres_defaults;
assert(strcmp(nosweep_workflow_config.pod_selection_policy,'all-levels-residual-reduction-v1'));
% User-editable entry settings must not change this regression fixture.
nosweep_workflow_config.residual_reduction_factor = 1e-3;
nosweep_workflow_config.residual_reduction_growth = 5;
nosweep_workflow_config.total_aware_level = 4;
eval(settings);
assert(norm(residual_reduction_factors-expected,inf)<1e-15);
paths = create_sweep_free_experiment(work,nosweep_workflow_config);
assert(contains(paths.experiment_name,'-growth5'));
% Reruns replace all generated outputs without touching input snapshots.
mkdir(fullfile(work,'data'));
source_marker = fullfile(work,'data','source_snapshot.mat');
save(source_marker,'expected');
folders = {paths.data,paths.offline,paths.online,paths.plot};
for folder_index = 1:numel(folders)
    mkdir(fullfile(folders{folder_index},'stale_nested'));
    save(fullfile(folders{folder_index},'stale_nested','old.mat'),'expected');
end
replacement_paths = create_sweep_free_experiment(work,nosweep_workflow_config);
assert(isequal(replacement_paths,paths));
assert(isfile(source_marker));
for folder_index = 1:numel(folders)
    assert(isfolder(folders{folder_index}));
    assert(~isfolder(fullfile(folders{folder_index},'stale_nested')));
end
nosweep_workflow_config.residual_reduction_growth = 1;
eval(settings);
assert(isequal(residual_reduction_factors,1e-3*ones(1,4)));
constant_paths = create_sweep_free_experiment(work,nosweep_workflow_config);
assert(contains(constant_paths.experiment_name,'-growth1'));
assert(isfolder(paths.offline),'Other configurations must be retained.');

% Positive growth below 1 supports progressively tighter targets.
tightening_config = nosweep_workflow_config;
tightening_config.residual_reduction_factor = 1e-1;
tightening_config.residual_reduction_growth = 1e-2;
tightening_config.total_aware_level = 2;
assert(norm(residual_reduction_schedule(1e-1,1e-2,2)-[1e-1,1e-3],inf)<1e-15);
tightening_paths = create_sweep_free_experiment(work,tightening_config);
assert(contains(tightening_paths.experiment_name,'-growth0.01'));
for invalid_growth = [0,-1]
    rejected = false;
    try
        residual_reduction_schedule(1e-1,invalid_growth,2);
    catch
        rejected = true;
    end
    assert(rejected);
end

% Accept the endpoint both in the schedule and experiment-path validation.
endpoint_config = nosweep_workflow_config;
endpoint_config.residual_reduction_factor = 1e-4;
endpoint_config.residual_reduction_growth = 100;
endpoint_config.total_aware_level = 3;
endpoint_factors = residual_reduction_schedule(1e-4,100,3);
assert(isequal(endpoint_factors,[1e-4,1e-2,1]));
endpoint_paths = create_sweep_free_experiment(work,endpoint_config);
assert(contains(endpoint_paths.experiment_name,'-growth100'));
assert(isequal(residual_reduction_schedule(1,1,3),ones(1,3)));

% Reject a target > 1 before any experiment output is created.
invalid_config = nosweep_workflow_config;
invalid_config.total_aware_level = 6;
invalid_config.residual_reduction_growth = 5;
rejected = false;
try
    create_sweep_free_experiment(fullfile(work,'invalid'),invalid_config);
catch err
    rejected = strcmp(err.identifier,'nosweep:InvalidContractionSchedule');
end
assert(rejected && ~isfolder(fullfile(work,'invalid')));

% Fixed-POD runs with many levels do not inherit the adaptive growth.
nosweep_workflow_config = struct('pod_tolerances',repmat(1e-2,1,8), ...
    'total_aware_level',8,'N_training_s',5,'N_training_a',5);
eval(settings);
assert(residual_reduction_growth==1);
fixed_paths = create_sweep_free_experiment(work,nosweep_workflow_config);
assert(~contains(fixed_paths.experiment_name,'growth'));

% Exercise the actual offline POD-selection block, including its saved budgets.
% A rank-one defect of 0.002 must fail the level-1 target 0.001 and pass
% the relaxed level-2 target 0.005. Level 1 must actually tighten its POD cutoff.
global spatial_dof Nv vel_weight vx vy
global SigmaScatteringUnit SigmaAbsorptionUnit
global DxMinus DxPlus DyMinus DyPlus
spatial_dof = 2; Nv = 1; vel_weight = 1; vx = 1; vy = 0;
DxMinus = speye(2); DxPlus = -speye(2);
DyMinus = sparse(2,2); DyPlus = sparse(2,2);
SigmaScatteringUnit = 0.5*speye(2);
SigmaAbsorptionUnit = 0.5*speye(2);
nosweep_workflow_config = struct('pod_tol_ini',0.1,'total_aware_level',4, ...
    'normalize_snapshots',false,'residual_reduction_factor',1e-3, ...
    'residual_reduction_growth',5);
eval(settings);
offline_dir = string(work);
active_samples = [1,2];
N_training = 2;
training_parameters = ones(2,2);
rnorm = ones(2,1); bnorm = ones(2,1);
fgmres_residual = [0.5;0.25;0.125;0.0625]*ones(1,2);
F = diag([1,0.002]);
f_correction_snapshot_gmres_list = repmat({F},1,4);
v_gmres = repmat(reshape(3*F,2,1,2),1,4,1);
rho_correction_snapshot_gmres_list = repmat({4*F},1,4);
chapter_prepare_rows = zeros(0,3);
chapter_defect_rows = zeros(0,9);
chapter_diagnostic_seconds = zeros(4,1);
t_evaluate_pod_tolerance = zeros(1,4);
first = strfind(offline,'svdtic = tic;');
last = strfind(offline,'f_cor_basis = U_cor(:,1:f_cor_dim);');
pod_block = offline(first(1):last(1)-1);
for aware_level = 1:4
    eval(pod_block);
    assert(chapter_detail.operator_projection_seconds>0 && chapter_detail.common_prepare_seconds>=0);
    assert(t_operator_projection(aware_level)==chapter_detail.operator_projection_seconds);
    assert(abs(t_selection_wall(aware_level)-chapter_detail.diagnostic_seconds ...
        -t_operator_projection(aware_level)-t_evaluate_pod_tolerance(1,aware_level))<1e-12);
    if aware_level==1
        assert(f_cor_dim==2 && pod_tol<pod_tol_ini, ...
            'Level 1 must reject the initial POD candidate and retain the passing rank.');
        assert(all(pod_selection.previous_ratio==0));
        assert(max(abs(pod_selection.budget-expected(aware_level)))<1e-14);
        assert(t_evaluate_pod_tolerance(1,1)>0);
    else
        assert(f_cor_dim==1 && pod_tol==pod_tol_ini);
        assert(max(abs(pod_selection.budget-expected(aware_level)*sqrt(0.75)))<1e-14);
    end
    % The returned coefficients must belong to the last candidate, even
    % after tightening the tolerance. Rebuild only the selected basis.
    retained = 1:f_cor_dim;
    assert(isequal(size(selected_alpha),[f_cor_dim,N_training]));
    assert(norm(projected.X(:,retained)*selected_alpha ...
        -diag([1,0.002*(f_cor_dim==2)]),'fro')<1e-14);
    assert(all(pod_selection.certified));
    assert(all(pod_selection.ideal_bound<=pod_selection.budget));
    saved = readtable(selection_file);
    assert(all(saved.residual_reduction_factor==expected(aware_level)));
    assert(max(abs(saved.budget-pod_selection.budget))<1e-14);
end
assert(isequal(chapter_prepare_rows(:,1),(1:4)'));
nosweep_workflow_config.residual_reduction_growth = 1;
eval(settings);
aware_level = 2;
eval(pod_block);
assert(f_cor_dim==2 && pod_tol<pod_tol_ini && all(pod_selection.certified));

% Tightening must change the actual selected rank on the next level.
nosweep_workflow_config.residual_reduction_factor = 1e-1;
nosweep_workflow_config.residual_reduction_growth = 1e-2;
eval(settings);
aware_level = 1;
eval(pod_block);
assert(f_cor_dim==1 && all(pod_selection.certified));
aware_level = 2;
eval(pod_block);
assert(f_cor_dim==2 && pod_tol<pod_tol_ini && all(pod_selection.certified));

% The endpoint must reach the actual POD-selection block at any level.
nosweep_workflow_config.residual_reduction_factor = 1;
nosweep_workflow_config.residual_reduction_growth = 1;
eval(settings);
for aware_level = [1,3]
    eval(pod_block);
    expected_budget = 1;
    if aware_level>1, expected_budget=sqrt(0.75); end
    assert(max(abs(pod_selection.budget-expected_budget))<1e-14);
    assert(f_cor_dim==1 && all(pod_selection.certified));
end

% Perturb only eta: (32) must track the supplied inverse action, even
% when the kinetic snapshot and projected right-hand side are unchanged.
rho_correction_snapshot_gmres_list{1}(2,2) = rho_correction_snapshot_gmres_list{1}(2,2)+0.02;
aware_level = 1;
eval(pod_block);
assert(abs(pod_selection.ideal_bound(2)-0.022)<1e-14);
rho_correction_snapshot_gmres_list{1} = rho_correction_snapshot_gmres_list{2};

% tau=1 must still report failure when noisy snapshots cannot certify full rank.
aware_level = 1;
v_gmres(:,1,:) = reshape(3*F+4*eye(2),2,1,2);
lastwarn('');
eval(pod_block);
[~,warning_id] = lastwarn;
assert(strcmp(warning_id,'lattice:UncertifiedPOD'));
assert(f_cor_dim==2 && ~any(pod_selection.certified));

% Prescribed tolerances retain their original level-1 behavior.
nosweep_workflow_config.pod_tolerances = 0.1*ones(1,4);
eval(settings);
clear pod_selection
t_evaluate_pod_tolerance = zeros(1,4);
eval(pod_block);
assert(f_cor_dim==1 && pod_tol==0.1 && ~exist('pod_selection','var'));
assert(t_evaluate_pod_tolerance(1,1)==0);
assert(isempty(projected) && isempty(selected_alpha));
fprintf('RESIDUAL_REDUCTION_RELAXATION_PASSED\n');
end

function restore_test(old_path,work)
path(old_path);
rmdir(work,'s');
end
