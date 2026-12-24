% Offline only. Set fgmres_strategy before running to change the workflow.
% The paired drivers have already assembled this problem.
if ~exist('source_vec','var') || ~exist('fgmres_defaults','var')
    run(fullfile(fileparts(mfilename('fullpath')),'set_up_problem_and_discretization.m'));
end
% Only standalone training needs a strategy override.
if exist('fgmres_strategy','var') && ~exist('nosweep_workflow_config','var')
    nosweep_workflow_config = setup_pin_cell_fgmres(fgmres_strategy);
elseif ~exist('nosweep_workflow_config','var')
    nosweep_workflow_config = fgmres_defaults;
end
% Time training, input loading and core exports; snapshot generation is separate.
offline_body_timer = tic;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 1: set up
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
global Nv
global local_dof
global spatial_dof
global DxMC
global DxML
global DxPC
global DxPR
global DyMC
global DyMB
global DyPC
global DyPT
global SigmaScattering 
global SigmaScattering2
global SigmaScatteringUnit1
global SigmaAbsorptionUnit
global apply_zero_initial_guess
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 1: Preparation
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Step 1.1: tolerance and other settings
offline_settings = fgmres_defaults;
offline_settings.direct_rank = false;
offline_settings.fixed_ranks = [];
offline_settings.pod_tolerances = [];
for offline_field = fieldnames(nosweep_workflow_config)'
    offline_settings.(offline_field{1}) = nosweep_workflow_config.(offline_field{1});
end
total_aware_level = offline_settings.total_aware_level;
pod_tol_ini = offline_settings.pod_tol_ini;
fixed_ranks = offline_settings.fixed_ranks;
direct_rank = offline_settings.direct_rank;
pod_tolerances = offline_settings.pod_tolerances;
normalize_snapshots = offline_settings.normalize_snapshots;
compare_sweep = offline_settings.compare_sweep;
training_solve_tol = offline_settings.rho_gmres_tol;
training_retirement_tol = offline_settings.training_retirement_tol;
drop_converged_training = offline_settings.drop_converged_training;
direct_defect_selection = isfield(offline_settings,'pod_selection_method') && ...
    strcmp(offline_settings.pod_selection_method,'epsilon');
if direct_defect_selection
    assert(~direct_rank && isempty(fixed_ranks) && isempty(pod_tolerances) && ~compare_sweep, ...
        'Direct-defect selection requires adaptive tolerances without no-sweep diagnostics.');
    epsilon_stream = RandStream('mt19937ar','Seed',nosweep_workflow_config.evaluation_seed);
end
validateattributes(drop_converged_training,{'logical'},{'scalar'});
validateattributes(training_solve_tol,{'numeric'},{'scalar','real','finite','>',0,'<',1});
validateattributes(training_retirement_tol,{'numeric'},{'scalar','real','finite','>',0,'<',1});
pod_tol_list = zeros(total_aware_level,1);
if direct_rank
    pod_run_tag = "direct-rank";
elseif ~isempty(pod_tolerances)
    validateattributes(pod_tolerances,{'numeric'}, ...
        {'vector','numel',total_aware_level,'real','>',0,'<',1});
    pod_run_tag = "fixed-tols-"+strjoin(string(pod_tolerances(:)'),"-");
elseif ~isempty(fixed_ranks)
    validateattributes(fixed_ranks,{'numeric'}, ...
        {'vector','numel',total_aware_level,'integer','positive','finite','real'});
    pod_run_tag = "fixed-ranks-"+strjoin(string(fixed_ranks),"-");
else
    pod_run_tag = string(num2str(pod_tol_ini));
end

error_reduction_factor = offline_settings.error_reduction_factor;
if ~isempty(fixed_ranks) || ~isempty(pod_tolerances)
    % The adaptive schedule is unused for a prescribed POD space.
    residual_reduction_factor = 1e-4;
    residual_reduction_growth = 1;
else
    residual_reduction_factor = offline_settings.residual_reduction_factor;
    residual_reduction_growth = offline_settings.residual_reduction_growth;
end
residual_reduction_factors = residual_reduction_schedule( ...
    residual_reduction_factor,residual_reduction_growth,total_aware_level);

case_results = fileparts(mfilename('fullpath'));
snapshot_data_dir = fullfile(case_results,'data');
% Read the shared archive only when this example has no local input dataset.
archive_data = fullfile(case_results,'..','..','..','2d_example_results','GMRES','pin_cell','data');
if isempty(dir(fullfile(snapshot_data_dir,'*_snapshot*.mat'))) && ...
        isempty(dir(fullfile(snapshot_data_dir,'snapshot_dataset-*.mat'))) && isfolder(archive_data)
    snapshot_data_dir = archive_data;
end
if isfield(nosweep_workflow_config,'output_paths')
    offline_dir = string(nosweep_workflow_config.output_paths.offline);
    correction_dir = string(nosweep_workflow_config.output_paths.data);
elseif isfield(nosweep_workflow_config,'output_dir')
    offline_dir = fullfile(nosweep_workflow_config.output_dir,"offline-results");
    correction_dir = fullfile(nosweep_workflow_config.output_dir,"data");
else
    % Keep standalone models separate, including direct and sweep-free runs
    % with identical tolerances. Do not create or clear online directories.
    standalone_name = ['offline_' datestr(now,'yyyymmdd_HHMMSS_FFF')];
    standalone_paths = sweep_free_experiment_paths(case_results,standalone_name);
    offline_dir = string(standalone_paths.offline);
    correction_dir = string(standalone_paths.data);
end
if ~isfolder(offline_dir), mkdir(offline_dir); end
if ~isfolder(correction_dir), mkdir(correction_dir); end

A_fun = @I_minus_sweep_operator;
read_data_from_file = true;
save_iter_snapshot = true;
save_basis = true;
generate_rhs = false;
read_iter_snapshot = false;

% Step 1.2: read solution snapshots
N_training_s = offline_settings.N_training_s;
N_training_a = offline_settings.N_training_a;
snapshot_dataset = [];
snapshot_dataset_file = fullfile(snapshot_data_dir,sprintf('snapshot_dataset-%d-%d-train%d.mat', ...
    Nx,Ny,N_training_s*N_training_a));
if isfile(snapshot_dataset_file)
    snapshot_dataset_data = load(snapshot_dataset_file,'dataset');
    snapshot_dataset = snapshot_dataset_data.dataset;
    assert(isequaln(snapshot_dataset.config,snapshot_discretization_config(source_vec)), ...
        'Snapshot discretization/material/source differs from this workflow. Regenerate snapshots.');
    assert(N_training_s==snapshot_dataset.N_training_s && ...
        N_training_a==snapshot_dataset.N_training_a, ...
        'Requested training grid %d x %d differs from metadata grid %d x %d in %s.', ...
        N_training_s,N_training_a,snapshot_dataset.N_training_s,snapshot_dataset.N_training_a, ...
        snapshot_dataset_file);
    fprintf('Using converged snapshot dataset: %d x %d training parameters.\n', ...
        N_training_s,N_training_a);
end
fprintf('Snapshot selection: data/*-%d-%d-train%d (grid %d x %d).\n', ...
    Nx,Ny,N_training_s*N_training_a,N_training_s,N_training_a);

sigma_s_training = linspace(sigma_s_left,sigma_s_right,N_training_s);
sigma_a_training = linspace(sigma_a_left,sigma_a_right,N_training_a);

N_training = N_training_a*N_training_s;

% The no-sweep criterion checks every active training parameter; direct-defect
% selection draws a subset only for evaluation, while training uses all active samples.
N_evaluation = N_training;
training_parameters = zeros(N_training,2);
ind_training = 0;

for i = 1:N_training_s
	for j = 1:N_training_a
		ind_training = ind_training+1;
		training_parameters(ind_training,:)	= [sigma_s_training(i) sigma_a_training(j)];
	end
end

if (read_data_from_file)
    file_name_rho = fullfile(snapshot_data_dir,'rho_snapshot.mat');    
    rho_snapshot = read_rom_matrix(file_name_rho,N_training);
end

assert(isequal(size(rho_snapshot),[spatial_dof,N_training]), ...
    'rho snapshot dimensions do not match the discretization/training set.');
if isempty(snapshot_dataset)
    validate_training_parameters(training_parameters,snapshot_data_dir);
else
    assert(isequal(size(training_parameters),size(snapshot_dataset.training_parameters)) && ...
        norm(training_parameters-snapshot_dataset.training_parameters,'fro')<1e-12, ...
        'Snapshot training parameters/order differ from the current parameter range.');
end

% Step 1.3: allocate memory for vector or matrix  
bnorm = zeros(N_training,1);
active_training = false(N_training,total_aware_level);
local_rhs = zeros(local_dof,1);
v_gmres = zeros(spatial_dof, total_aware_level+1, N_training);
z = zeros(spatial_dof, total_aware_level,N_training);

%sum_matrix_H_rho_correction = zeros(spatial_dof,1,N_training);

t_prepare_rhs = zeros(N_training, total_aware_level);
t_transport_sweep = zeros(N_training, total_aware_level);

t_update_operator = zeros(1,total_aware_level);
t_operator_projection = zeros(1,total_aware_level);
t_selection_wall = zeros(1,total_aware_level);
t_save_basis = zeros(1,total_aware_level);
t_save_snapshot = zeros(1,total_aware_level);
t_save_operator = zeros(1,total_aware_level);
t_allocate_basis = zeros(1,total_aware_level);
t_allocate_operator = zeros(1,total_aware_level);
t_cor_basis = zeros(1,total_aware_level);
t_cor_operator = zeros(1,total_aware_level);
t_apply_preconditioner = zeros(N_training,total_aware_level);
t_evaluate_pod_tolerance = zeros(N_evaluation,total_aware_level);
chapter_defect_rows=zeros(0,9);
chapter_prepare_rows=zeros(0,3);
chapter_diagnostic_seconds=zeros(total_aware_level,1);
epsilon_timing = table();
epsilon_evaluation_sweeps = zeros(1,total_aware_level);
t_arnoldi = zeros(N_training,total_aware_level);
t_arnoldi_sweep = zeros(N_training,total_aware_level);
reused_arnoldi_sweep = false(N_training,total_aware_level);
t_aware_level = zeros(1,total_aware_level);
t_average_aware_level = zeros(1,total_aware_level);

singular_values_second_snapshot = [];

matrix_H = zeros(total_aware_level+1, total_aware_level,N_training);
fgmres_residual = nan(total_aware_level,N_training);
fom_residual = nan(total_aware_level,N_training);
inexactness = nan(total_aware_level,N_training);
f_correction_snapshot_gmres_list = {};

rho_correction_snapshot_gmres_list = {};
f_cor_basis_gmres_tar_list = {};
rho_cor_basis_gmres_tar_list = {};
iso_cor_basis_gmres_tar_list = {};
reduced_transport_correction_gmres_tar_list = {};
reduced_absorption_correction_gmres_tar_list = {};
reduced_scattering_f_correction1_gmres_tar_list = {};
reduced_scattering_rho_correction1_gmres_tar_list = {};
reduced_scattering_f_correction2_gmres_tar_list = {};
reduced_scattering_rho_correction2_gmres_tar_list = {};
f_cor_dim_gmres_tar_list = num2cell(zeros(1,total_aware_level));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 2: generate RHS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
if (generate_rhs)
    tic;
    scattered_residual_snapshot = zeros(spatial_dof,N_training);
    rhs_vec_snapshot = zeros(spatial_dof,N_training);

    for training_sample = 1:N_training
	    current_parameters = training_parameters(training_sample,:);
	    sigma_s = current_parameters(1);
	    sigma_a = current_parameters(2);

	    SigmaScattering = sigma_s*SigmaScatteringUnit1...
	                     +SigmaScattering2;
	    SigmaAbsorption = sigma_a*SigmaAbsorptionUnit;
	    SigmaTotal = SigmaScattering+SigmaAbsorption;

	    % Compute RHS
	    rhs_vec_snapshot(:,training_sample) = transport_sweep_rhs(...
                        rho_record,...
                        source_vec,...
                        local_rhs,...
                        DxMC,DxML,... 
                        DxPC,DxPR,... 
                        DyMC,DyMB,...
                        DyPC,DyPT,...
                        SigmaTotal,...
                        vx,vy, ...
                        lbc_vec,rbc_vec,...
                        bbc_vec,tbc_vec);
    end
    t_rhs = toc;
    fprintf("Assembling RHS time: %e\n",t_rhs);
    file_name_rhs_snapshot = fullfile(correction_dir,"rhs_vec_snapshot.mat");
	write_rom_matrix(file_name_rhs_snapshot,rhs_vec_snapshot);
else
    rhs_read_timer = tic;
	rhs_vec_snapshot = read_rom_matrix(fullfile(snapshot_data_dir,'rhs_vec_snapshot.mat'),N_training);
	t_rhs = toc(rhs_read_timer);
    fprintf("Loading RHS time: %e\n",t_rhs);
end

assert(isequal(size(rhs_vec_snapshot),[spatial_dof,N_training]), ...
    'RHS snapshot dimensions do not match the discretization/training set.');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Step 3: Preconditioner Genration
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% With a zero initial guess r0 = b, including the already solved zero-RHS case.
apply_zero_initial_guess = true;

for training_sample = 1:N_training
    bnorm(training_sample) = norm(rhs_vec_snapshot(:,training_sample));
end
rnorm = bnorm;
active_training(:,1) = bnorm > 0;
adaptive_training = isempty(fixed_ranks) && isempty(pod_tolerances);
if normalize_snapshots
    fprintf('POD uses correction snapshots normalized by column 2-norm.\n');
else
    fprintf('POD uses correction snapshots at their original column scales.\n');
end

for aware_level = 1:total_aware_level
    aware_level_tic = tic;

    active_samples = find(active_training(:,aware_level))';
    fprintf('Aware level %d: %d/%d active POD samples.\n', ...
        aware_level,numel(active_samples),N_training);
    if adaptive_training || compare_sweep
        fprintf('Aware level %d: residual reduction target = %.6g.\n', ...
            aware_level,residual_reduction_factors(aware_level));
    end
    if ~isempty(fixed_ranks) && numel(active_samples)<fixed_ranks(aware_level)
        error('nosweep:FixedRankUnavailable', ...
            'Level %d requires rank %d but only %d active training snapshots remain.', ...
            aware_level,fixed_ranks(aware_level),numel(active_samples));
    end
    if isempty(active_samples)
        fprintf('No active training samples remain; stopping after %d completed ROM levels.\n', ...
            numel(rho_cor_basis_gmres_tar_list));
        break;
    end

    rho_correction_snapshot_gmres_list{aware_level} = zeros(spatial_dof,N_training);

    % Preserve original sample IDs in the snapshot files; skipped columns stay zero.
    f_correction_snapshot_gmres_list{aware_level} = zeros(spatial_dof*Nv,N_training);

    for training_sample = active_samples
        fprintf("Aware level %d training sample %d\n",aware_level,training_sample);

        current_parameters = training_parameters(training_sample,:);
	    sigma_s = current_parameters(1);
	    sigma_a = current_parameters(2);

	    SigmaScattering = sigma_s*SigmaScatteringUnit1...
	                     +SigmaScattering2;
	    SigmaAbsorption = sigma_a*SigmaAbsorptionUnit;
	    SigmaTotal = SigmaScattering+SigmaAbsorption;

        if aware_level == 1
            fprintf("Initial RHS norm: %e\n",bnorm(training_sample));
            fprintf("Initial residual norm (relative): %e\n",rnorm(training_sample)/bnorm(training_sample));
            v_gmres(:,1,training_sample) = ...
                rhs_vec_snapshot(:,training_sample)/rnorm(training_sample);
        end

        % Step 3.5: generate begining
        preparetic = tic;
        if (aware_level==1)
            rho_correction_snapshot_gmres_list{aware_level}(:,training_sample)  = ...
                rho_snapshot(:,training_sample)/rnorm(training_sample);
        else
            sum_matrix_H_rho_correction = zeros(spatial_dof,1);
            for k = 1:aware_level-1
                sum_matrix_H_rho_correction = sum_matrix_H_rho_correction + ...
                    matrix_H(k,aware_level-1,training_sample) * rho_correction_snapshot_gmres_list{k}(:,training_sample);
            end
            rho_correction_snapshot_gmres_list{aware_level}(:,training_sample)  = ...
                (z(:,aware_level-1,training_sample) - sum_matrix_H_rho_correction)/matrix_H(aware_level,aware_level-1,training_sample);
        end
        t_prepare_rhs(training_sample, aware_level) = toc(preparetic);

    	midsweeptic = tic;
		f_correction_snapshot_gmres_list{aware_level}(:,training_sample) = transport_sweep_gmres(...
					f_correction_snapshot_gmres_list{aware_level}(:,training_sample),...
                    SigmaScattering*rho_correction_snapshot_gmres_list{aware_level}(:,training_sample),...
					source_vec,...
                    local_rhs,...
                    DxMC,DxML,... 
                    DxPC,DxPR,...
                    DyMC,DyMB,...
                    DyPC,DyPT,...
                    SigmaTotal,...
                    vx,vy, ...
                    lbc_vec,rbc_vec,...
                    bbc_vec,tbc_vec);
		t_transport_sweep(training_sample,aware_level) = toc(midsweeptic);
        fprintf("Time for compute correction through transport sweep: %e\n",t_transport_sweep(training_sample,aware_level));
    end

    % Step 3.6: SVD for matrix F_correction
    svdtic = tic;
    active_snapshots = f_correction_snapshot_gmres_list{aware_level}(:,active_samples);
    snapshot_column_scale = 1;
    if normalize_snapshots
        snapshot_column_scale = vecnorm(active_snapshots,2,1);
        snapshot_column_scale(snapshot_column_scale==0) = 1;
        active_snapshots = active_snapshots./snapshot_column_scale;
    end
    if direct_rank
        [U_cor,S_cor,V_cor] = svd(active_snapshots,'econ','vector');
    else
        [U_cor,S_cor] = svd(active_snapshots,'econ','vector');
    end
    clear active_snapshots;
    svd_time = toc(svdtic);
    t_cor_basis(aware_level) = svd_time;

    if aware_level == 2
        singular_values_second_snapshot = S_cor;
    end

    level_residual_reduction_factor = residual_reduction_factors(aware_level);
    % A cache belongs to a single level and its final candidate only.
    projected = [];
    selected_alpha = [];
    if direct_rank
        selection_tic = tic;
        [f_cor_dim,rank_report,rank_trials] = select_direct_rank( ...
            U_cor,S_cor,V_cor,snapshot_column_scale, ...
            reshape(v_gmres(:,aware_level,:),spatial_dof,N_training),training_parameters, ...
            fgmres_residual,rnorm,bnorm,aware_level,level_residual_reduction_factor,active_samples);
        t_selection_wall(aware_level) = toc(selection_tic);
        t_evaluate_pod_tolerance(1,aware_level) = t_selection_wall(aware_level);
        writetable(rank_report,fullfile(offline_dir,sprintf('rank_selection_%d.txt',aware_level)), ...
            'Delimiter','tab');
        writetable(rank_trials,fullfile(offline_dir,sprintf('rank_trials_%d.txt',aware_level)), ...
            'Delimiter','tab');
    elseif ~isempty(fixed_ranks)
        f_cor_dim = fixed_ranks(aware_level);
        if numel(S_cor)<f_cor_dim || S_cor(f_cor_dim)==0
            error('nosweep:FixedRankUnavailable', ...
                'Level %d has too few nonzero POD modes for the requested rank %d.', ...
                aware_level,f_cor_dim);
        end
    elseif ~isempty(pod_tolerances)
        pod_tol = pod_tolerances(aware_level);
    else
        selection_tic = tic;
        if direct_defect_selection
            [pod_tol,f_cor_dim,pod_selection,epsilon_trials,epsilon_level_timing,projected,direct_actions] = ...
                select_pod_tolerance_direct(U_cor,S_cor, ...
                reshape(v_gmres(:,aware_level,:),spatial_dof,N_training),training_parameters, ...
                fgmres_residual,rnorm,bnorm,aware_level,pod_tol_ini,error_reduction_factor, ...
                level_residual_reduction_factor,active_samples, ...
                nosweep_workflow_config.evaluation_sample_count,epsilon_stream);
            t_selection_wall(aware_level) = toc(selection_tic);
            t_operator_projection(aware_level) = epsilon_level_timing.operator_projection_seconds;
            t_evaluate_pod_tolerance(1,aware_level) = ...
                t_selection_wall(aware_level)-t_operator_projection(aware_level);
            epsilon_level_timing.evaluation_seconds = t_evaluate_pod_tolerance(1,aware_level);
            epsilon_level_timing.other_seconds = epsilon_level_timing.evaluation_seconds ...
                -epsilon_level_timing.prepare_seconds-epsilon_level_timing.rom_solve_seconds ...
                -epsilon_level_timing.sweep_seconds;
            epsilon_timing = [epsilon_timing;epsilon_level_timing];
            epsilon_evaluation_sweeps(aware_level) = epsilon_level_timing.sweeps;
            writetable(epsilon_trials,fullfile(offline_dir,sprintf('epsilon_trials_%d.txt',aware_level)), ...
                'Delimiter','tab');
        else
            [pod_tol,f_cor_dim,pod_selection,projected,selected_alpha] = select_pod_tolerance_sweep_free( ...
                U_cor,S_cor,rho_correction_snapshot_gmres_list{aware_level}, ...
                reshape(v_gmres(:,aware_level,:),spatial_dof,N_training),training_parameters, ...
                fgmres_residual, rnorm, bnorm, aware_level, ...
                pod_tol_ini,error_reduction_factor,level_residual_reduction_factor, ...
                active_samples,compare_sweep);
            chapter_detail=pod_selection.Properties.UserData;
            chapter_prepare_rows(end+1,:)=[aware_level,chapter_detail.common_prepare_seconds,chapter_detail.bound_prepare_seconds];
            chapter_defect_rows=[chapter_defect_rows;chapter_detail.defect_comparison];
            chapter_diagnostic_seconds(aware_level)=chapter_detail.diagnostic_seconds;
            t_selection_wall(aware_level) = toc(selection_tic);
            t_operator_projection(aware_level) = chapter_detail.operator_projection_seconds;
            t_evaluate_pod_tolerance(1,aware_level) = t_selection_wall(aware_level) ...
                -chapter_detail.diagnostic_seconds-t_operator_projection(aware_level);
        end
        selection_file = offline_dir+"/pod_selection_"+num2str(aware_level)+ ...
            "_"+num2str(pod_tol_ini)+".txt";
        writetable(pod_selection,selection_file,'Delimiter','tab');
    end

    basistic = tic;
    if ~direct_rank && isempty(fixed_ranks) && ~isempty(pod_tolerances)
        f_cor_dim = decide_svd_dim(S_cor,pod_tol);
    end

    % Adaptive selection already evaluated its optional diagnostics at every level.
    if compare_sweep && (~isempty(pod_tolerances) || ...
            (aware_level==1 && (direct_rank || ~isempty(fixed_ranks))))
        t_cor_basis(aware_level) = t_cor_basis(aware_level)+toc(basistic);

        diagnostic_timer=tic;
        [check_candidate,check_samples]=prepare_sweep_free_rank_check( ...
            U_cor,rho_correction_snapshot_gmres_list{aware_level}, ...
            reshape(v_gmres(:,aware_level,:),spatial_dof,N_training),training_parameters, ...
            fgmres_residual,rnorm,bnorm,aware_level,level_residual_reduction_factor,active_samples,true);
        preparation=check_samples.Properties.UserData;
        chapter_prepare_rows(end+1,:)=[aware_level,preparation.common_prepare_seconds,preparation.bound_prepare_seconds];
        [~,~,~,detail]=check_candidate(f_cor_dim);
        chapter_defect_rows=[chapter_defect_rows;detail];
        chapter_diagnostic_seconds(aware_level)=toc(diagnostic_timer);
        basistic=tic;
    end
    f_cor_basis = U_cor(:,1:f_cor_dim);

    % Charge the matrix projection once, to operator construction. Only
    % prescribed bases project here, inside the basis timer.
    basis_projection_seconds = 0;
    if isempty(projected)
        [projected,basis_projection_seconds] = project_correction_basis(f_cor_basis);
        t_operator_projection(aware_level) = basis_projection_seconds;
    end
    retained = 1:f_cor_dim;
    rho_cor_basis = projected.X(:,retained);
    iso_cor_basis = projected.JTU(:,retained);
    t_cor_basis(aware_level) = t_cor_basis(aware_level)+toc(basistic)-basis_projection_seconds;

    update_operator_tic = tic;
    reduced_transport_correction = projected.KT(retained,retained);
    reduced_scattering_rho_correction1 = projected.KSrho1(retained,retained);
    reduced_scattering_rho_correction2 = projected.KSrho2(retained,retained);
    reduced_scattering_f_correction1 = projected.KSf1(retained,retained);
    reduced_scattering_f_correction2 = projected.KSf2(retained,retained);
    reduced_absorption_correction = projected.KA(retained,retained);
    t_update_operator(aware_level) = t_operator_projection(aware_level)+toc(update_operator_tic);
    clear projected

    if direct_rank
        fprintf("Aware level %d: selected rank %d, certified=%d\n", ...
            aware_level,f_cor_dim,rank_trials.certified(end));
    elseif ~isempty(fixed_ranks)
        fprintf("**** Aware level %d: fixed POD rank = %d ****\n",aware_level,f_cor_dim);
    else
        pod_tol_list(aware_level) = pod_tol;
        if isempty(pod_tolerances)
            fprintf("**** Aware level %d: selected pod_tol = %e, f_cor_dim = %d ****\n", ...
                aware_level,pod_tol,f_cor_dim);
        else
            fprintf("**** Aware level %d: prescribed pod_tol = %e, f_cor_dim = %d ****\n", ...
                aware_level,pod_tol,f_cor_dim);
        end
    end

    % Step 3.9: save the result for current level
    % Save basis
    allocate_basis_tic = tic;
    f_cor_basis_gmres_tar_list{aware_level} = f_cor_basis;
    f_cor_dim_gmres_tar_list{aware_level}   = f_cor_dim;
    rho_cor_basis_gmres_tar_list{aware_level} = rho_cor_basis;
    iso_cor_basis_gmres_tar_list{aware_level} = iso_cor_basis;
    t_allocate_basis(aware_level) = toc(allocate_basis_tic);

    % Save operators
    allocate_operator_tic = tic;
    reduced_transport_correction_gmres_tar_list{aware_level} = reduced_transport_correction;
    reduced_absorption_correction_gmres_tar_list{aware_level} = reduced_absorption_correction;
    reduced_scattering_rho_correction1_gmres_tar_list{aware_level} = reduced_scattering_rho_correction1;
    reduced_scattering_rho_correction2_gmres_tar_list{aware_level} = reduced_scattering_rho_correction2;
    reduced_scattering_f_correction1_gmres_tar_list{aware_level} = reduced_scattering_f_correction1;
    reduced_scattering_f_correction2_gmres_tar_list{aware_level} = reduced_scattering_f_correction2;
    t_cor_operator(aware_level) = toc(allocate_operator_tic)+t_update_operator(aware_level);
    fprintf("Aware level %d selection including reduced operator: %e seconds\n", ...
        aware_level,sum(t_evaluate_pod_tolerance(:,aware_level))+t_cor_operator(aware_level));

    % Advance Arnoldi using the accepted candidate wherever available.
    for training_sample = active_samples
        arnoldi_tic = tic;
        if direct_defect_selection && direct_actions.index(training_sample)>0
            % Both operations were timed and counted in direct evaluation.
            slot = direct_actions.index(training_sample);
            z(:,aware_level,training_sample) = direct_actions.z(:,slot);
            w = direct_actions.Az(:,slot);
            reused_arnoldi_sweep(training_sample,aware_level) = true;
        else
            current_parameters = training_parameters(training_sample,:);
            sigma_s = current_parameters(1);
            sigma_a = current_parameters(2);

            SigmaScattering = sigma_s*SigmaScatteringUnit1...
                             +SigmaScattering2;
            SigmaAbsorption = sigma_a*SigmaAbsorptionUnit;
            SigmaTotal = SigmaScattering+SigmaAbsorption;

            applytic = tic;
            if size(selected_alpha,2)>0
                % Reconstruct z from the accepted Galerkin solve (also for rank zero).
                z(:,aware_level,training_sample) = v_gmres(:,aware_level,training_sample) ...
                    +rho_cor_basis*selected_alpha(:,training_sample);
            else
                pod_cor_operator = reduced_transport_correction...
                    +sigma_a*reduced_absorption_correction...
                    +sigma_s*reduced_scattering_f_correction1...
                    -sigma_s*reduced_scattering_rho_correction1...
                    +reduced_scattering_f_correction2...
                    -reduced_scattering_rho_correction2;
                z(:,aware_level,training_sample) = M_preconditioner_inverse(...
                    v_gmres(:,aware_level,training_sample),...
                    pod_cor_operator,...
                    rho_cor_basis,...
                    iso_cor_basis);
            end
            t_apply_preconditioner(training_sample,aware_level) = toc(applytic);
            fprintf("Aware level %d Training sample %d apply preconditioner with %e seconds\n",aware_level,training_sample,t_apply_preconditioner(training_sample,aware_level));

            arnoldi_sweep_tic = tic;
            w = A_fun(z(:,aware_level,training_sample));
            t_arnoldi_sweep(training_sample,aware_level) = toc(arnoldi_sweep_tic);
        end

        % compute inexactness
        inexactness(aware_level,training_sample) = norm(w-v_gmres(:,aware_level,training_sample),2);
        fprintf("==============================\n");
        fprintf("Aware level %d Training sample %d inexactness: %e\n",aware_level,training_sample,inexactness(aware_level,training_sample));

        for k = 1:aware_level
            matrix_H(k,aware_level,training_sample) = w'*v_gmres(:,k,training_sample);
            w = w - matrix_H(k,aware_level,training_sample)*v_gmres(:,k,training_sample);
        end

        next_direction_norm = norm(w);
        matrix_H(aware_level+1, aware_level, training_sample) = next_direction_norm;

        % residual for fgmres and ffom
        current_matrix_H = matrix_H(1:aware_level+1,1:aware_level,training_sample);
        [fgmres_residual(aware_level,training_sample),fom_residual(aware_level,training_sample)] = ...
            compute_flexible_residual(current_matrix_H,rnorm(training_sample));

        fgmres_residual_relative = fgmres_residual(aware_level,training_sample)/bnorm(training_sample);

        % Retire converged samples before normalizing their next Arnoldi direction.
        % Other adaptive entries can retain the legacy continuation policy.
        if aware_level < total_aware_level && next_direction_norm > 0 && ...
                ((adaptive_training && ~drop_converged_training) || ...
                 fgmres_residual_relative > training_retirement_tol)
            v_gmres(:,aware_level+1,training_sample) = w/next_direction_norm;
            active_training(training_sample,aware_level+1) = true;
        end
        fom_residual_relative = fom_residual(aware_level,training_sample)/bnorm(training_sample);
        t_arnoldi(training_sample,aware_level) = toc(arnoldi_tic);

        %fprintf("Aware level %d FGMRES residual: %e, FOM residual: %e\n",...
        %        aware_level,fgmres_residual(aware_level),fom_residual(aware_level));
        fprintf("Aware level %d Training sample %d FGMRES residual (relative): %e, FOM residual (relative): %e\n",...
                aware_level,training_sample,fgmres_residual_relative,fom_residual_relative);
        fprintf("==============================\n");

    end

    clear selected_alpha direct_actions

    % save files
    if (save_iter_snapshot)
        tic;
        file_name_f_cor = correction_dir+"/f_gmres_correction_snapshot_iter_"+num2str(aware_level)+"_"+pod_run_tag+".mat";
        write_rom_matrix(file_name_f_cor,f_correction_snapshot_gmres_list{aware_level});
        t_save_snapshot(aware_level) = toc;
        fprintf("Save correction snapshots for iterations %d done with %e seconds\n",aware_level,t_save_snapshot(aware_level));
    end

    if (save_basis)
		tic;
		file_f_cor_basis = correction_dir+"/f_cor_basis_gmres_tar_"+num2str(aware_level)+"_"+pod_run_tag+".mat";
		write_rom_matrix(file_f_cor_basis,f_cor_basis_gmres_tar_list{aware_level});
		t_save_basis(aware_level) = toc;
		fprintf("Save basis done with %e seconds\n",t_save_basis(aware_level));
    end

    t_aware_level(aware_level) = toc(aware_level_tic);
    t_average_aware_level(aware_level) = ...
        t_aware_level(aware_level)/N_training;
end

% Preserve raw timings before the legacy mean-only exports below.
% Arnoldi includes its operator sweep and ROM application; do not sum
% overlapping columns to obtain wall time.
offline_timing.evaluation_seconds=sum(t_evaluate_pod_tolerance,1)';
offline_timing.diagnostic_seconds=chapter_diagnostic_seconds;
offline_timing.production_level_seconds=t_aware_level(:)-chapter_diagnostic_seconds;
if direct_defect_selection
    offline_timing.epsilon_evaluation = epsilon_timing;
    writetable(epsilon_timing,fullfile(offline_dir,'epsilon_evaluation_times.txt'),'Delimiter','tab');
else
    chapter_defect_table=array2table(chapter_defect_rows,'VariableNames', ...
        {'level','rank','sample','exact_defect','ellipsoid_bound','triangle_bound', ...
        'delta_evaluation_seconds','direct_evaluation_seconds','diagnostic_sweep_seconds'});
    writetable(chapter_defect_table,fullfile(offline_dir,'defect_comparison.txt'),'Delimiter','tab');
    chapter_prepare_table=array2table(chapter_prepare_rows, ...
        'VariableNames',{'level','common_prepare_seconds','bound_prepare_seconds'});
    writetable(chapter_prepare_table,fullfile(offline_dir,'evaluation_preparation.txt'),'Delimiter','tab');
end
offline_timing.basis_seconds = t_cor_basis;
offline_timing.operator_seconds = t_cor_operator;
% Evaluation excludes projection. Include the complete reduced operator once,
% including block extraction and storage after the candidate search.
offline_timing.selection_seconds = offline_timing.evaluation_seconds + t_cor_operator(:);
offline_timing.arnoldi_seconds = t_arnoldi;
offline_timing.correction_sweep_seconds = t_transport_sweep;
offline_timing.arnoldi_sweep_seconds = t_arnoldi_sweep;
offline_timing.level_seconds = t_aware_level;
offline_timing.active_training = active_training;
offline_timing.iterations = sum(active_training,1);
offline_timing.correction_sweeps = offline_timing.iterations;
offline_timing.reused_arnoldi_sweeps = sum(reused_arnoldi_sweep,1);
offline_timing.arnoldi_sweeps = offline_timing.iterations-offline_timing.reused_arnoldi_sweeps;
offline_timing.total_sweeps = offline_timing.correction_sweeps ...
    +offline_timing.arnoldi_sweeps;
if direct_defect_selection
    offline_timing.evaluation_sweeps = epsilon_evaluation_sweeps;
    offline_timing.total_sweeps = offline_timing.total_sweeps+epsilon_evaluation_sweeps;
end
offline_timing.rhs_sweeps = N_training*double(generate_rhs);
offline_timing.rhs_seconds = t_rhs;
offline_timing.basis_save_seconds = t_save_basis;
offline_timing.snapshot_save_seconds = t_save_snapshot;
offline_tag = num2str(total_aware_level)+"_"+pod_run_tag;
offline_summary = table((1:total_aware_level)', ...
    t_cor_basis(:),t_cor_operator(:),sum(t_arnoldi,1)', ...
    sum(t_transport_sweep,1)',sum(t_arnoldi_sweep,1)', ...
    offline_timing.iterations',offline_timing.total_sweeps', ...
    'VariableNames',{'level','basis_seconds','operator_seconds', ...
    'arnoldi_seconds','correction_sweep_seconds','arnoldi_sweep_seconds', ...
    'iterations','total_sweeps'});
offline_summary.evaluation_seconds=offline_timing.evaluation_seconds;
offline_summary.selection_seconds=offline_timing.selection_seconds;
if direct_defect_selection
    offline_summary.evaluation_sweeps=epsilon_evaluation_sweeps';
    offline_summary.arnoldi_sweeps=offline_timing.arnoldi_sweeps';
    offline_summary.reused_arnoldi_sweeps=offline_timing.reused_arnoldi_sweeps';
end
offline_summary.diagnostic_seconds=offline_timing.diagnostic_seconds;
offline_summary.production_level_seconds=offline_timing.production_level_seconds;
writetable(offline_summary,offline_dir+"/offline_metrics_"+offline_tag+".txt", ...
    'Delimiter','tab');

% Save timing results
t_prepare_rhs = mean(mean(t_prepare_rhs),2);
t_allocate_basis = mean(t_allocate_basis);
t_apply_preconditioner = mean(mean(t_apply_preconditioner),2);

% Additional transport-sweep time: total over all training parameters and
% the corresponding per-parameter average at each aware level.
t_transport_sweep_total = sum(t_transport_sweep,1);
t_transport_sweep_average = t_transport_sweep_total/N_training;
transport_sweep_t_name = offline_dir+"/t_gmres_transport_sweep_"+offline_tag+".txt";
writematrix(t_transport_sweep_total,transport_sweep_t_name);
transport_sweep_average_t_name = offline_dir+"/t_gmres_average_transport_sweep_"+offline_tag+".txt";
writematrix(t_transport_sweep_average,transport_sweep_average_t_name);

% basis time
t_cor_basis_name = offline_dir+"/t_gmres_correction_basis_"+offline_tag+".txt";
writematrix(t_cor_basis,t_cor_basis_name);

% operator time
t_cor_operator_name = offline_dir+"/t_gmres_correction_operator_"+offline_tag+".txt";
writematrix(t_cor_operator,t_cor_operator_name);

% POD-tolerance evaluation time, accumulated over every evaluation
% parameter and every adaptive tolerance trial at each aware level.
% Adaptive selection includes level 1; prescribed POD/rank runs have zero
% evaluation time, but still incur operator construction in selection_seconds.
t_evaluate_pod_tolerance = sum(t_evaluate_pod_tolerance,1);
t_evaluate_pod_tolerance_name = offline_dir+"/t_gmres_evaluate_pod_tolerance_"+offline_tag+".txt";
writematrix(t_evaluate_pod_tolerance,t_evaluate_pod_tolerance_name);

% One complete Arnoldi process for every training parameter.  Save both
% the all-parameter total and per-parameter average for each aware level.
t_arnoldi_total = sum(t_arnoldi,1);
t_arnoldi_average = t_arnoldi_total/N_training;
t_arnoldi_name = offline_dir+"/t_gmres_arnoldi_"+offline_tag+".txt";
writematrix(t_arnoldi_total,t_arnoldi_name);
t_arnoldi_average_name = offline_dir+"/t_gmres_average_arnoldi_"+offline_tag+".txt";
writematrix(t_arnoldi_average,t_arnoldi_average_name);

% Complete level wall time including result writes.
t_aware_level_name = offline_dir+"/t_gmres_aware_level_"+offline_tag+".txt";
writematrix(t_aware_level,t_aware_level_name);
t_average_aware_level_name = offline_dir+"/t_gmres_average_aware_level_"+offline_tag+".txt";
writematrix(t_average_aware_level,t_average_aware_level_name);

% Consolidated per-aware-level timing record.  Stages that traverse every
% training parameter include both their total and per-parameter average.
aware_level_timing = table((1:total_aware_level)', ...
    t_cor_basis(:),t_cor_operator(:),t_evaluate_pod_tolerance(:), ...
    t_transport_sweep_total(:),t_transport_sweep_average(:), ...
    t_arnoldi_total(:),t_arnoldi_average(:), ...
    t_aware_level(:),t_average_aware_level(:), ...
    'VariableNames',{'aware_level','construct_basis', ...
    'construct_operator','evaluate_svd_tolerance', ...
    'additional_transport_sweep_total', ...
    'additional_transport_sweep_average','arnoldi_total', ...
    'arnoldi_average','aware_level_total','aware_level_average'});
aware_level_timing.selection_seconds = offline_timing.selection_seconds;
aware_level_timing_name = offline_dir+"/t_gmres_aware_level_breakdown_"+offline_tag+".txt";
writetable(aware_level_timing,aware_level_timing_name,'Delimiter','tab');

% Singular values of the active correction snapshots at aware level 2.
singular_values_second_snapshot_name = offline_dir+"/singular_values_gmres_snapshot_2_"+pod_run_tag+".txt";
writematrix(singular_values_second_snapshot,singular_values_second_snapshot_name);

if (~read_iter_snapshot)
	file_name_t_correction = offline_dir+"/t_gmres_correction_"+offline_tag+".txt";
	t_initialization = [t_prepare_rhs; t_allocate_basis; t_apply_preconditioner];
	writematrix(t_initialization,file_name_t_correction);
end

file_f_cor_dim = offline_dir+"/f_cor_gmres_dim_"+offline_tag+".txt";
writecell(f_cor_dim_gmres_tar_list,file_f_cor_dim);

% The four disjoint stages are the ones used in the paper. The operator
% sweep in Arnoldi is distinct from the correction-snapshot sweep.
offline_stage_names = {'selection_seconds','basis_construction_seconds', ...
    'additional_arnoldi_seconds','additional_sweep_seconds'};
offline_time_breakdown = table((1:total_aware_level)',offline_timing.selection_seconds, ...
    t_cor_basis(:),t_arnoldi_total(:),t_transport_sweep_total(:), ...
    'VariableNames',[{'level'},offline_stage_names]);
offline_time_breakdown.four_parts_seconds = sum(offline_time_breakdown{:,offline_stage_names},2);
offline_time_breakdown.other_level_seconds = offline_timing.production_level_seconds ...
    -offline_time_breakdown.four_parts_seconds;
offline_time_breakdown.total_seconds = offline_timing.production_level_seconds;
offline_time_breakdown.diagnostic_seconds = chapter_diagnostic_seconds;
offline_time_breakdown.wall_seconds = t_aware_level(:);
offline_time_breakdown.additional_arnoldi_per_parameter_seconds = t_arnoldi_average(:);
offline_time_breakdown.additional_sweep_per_parameter_seconds = t_transport_sweep_average(:);
% Audit only. The selector timer excludes final block extraction and may
% include optional diagnostics, so it is not the reported selection cost.
offline_time_breakdown.evaluation_seconds = offline_timing.evaluation_seconds;
offline_time_breakdown.operator_construction_seconds = t_cor_operator(:);
offline_time_breakdown.operator_projection_seconds = t_operator_projection(:);
offline_time_breakdown.selection_wall_seconds = t_selection_wall(:);
writetable(offline_time_breakdown,fullfile(offline_dir,'offline_time_breakdown.txt'),'Delimiter','tab');

% Save a deployable model for every strategy, alongside the angular basis files.
model_config = offline_settings;
if ~isempty(fixed_ranks) || ~isempty(pod_tolerances)
    model_config = rmfield(model_config,'pod_selection_policy');
end
model_config.residual_reduction_factor = residual_reduction_factor;
model_config.residual_reduction_growth = residual_reduction_growth;
model_config.residual_reduction_factors = residual_reduction_factors;
model_config.drop_converged_training = drop_converged_training;
model_config.training_solve_tol = training_solve_tol;
model_config.training_retirement_tol = training_retirement_tol;
if ~direct_rank && isempty(fixed_ranks) && isempty(pod_tolerances)
    if direct_defect_selection
        model_config.pod_selection_policy = 'all-levels-direct-defect-subset-v1';
    else
        model_config.pod_selection_policy = 'all-levels-residual-reduction-v1';
    end
end
model_config.discretization = snapshot_discretization_config(source_vec);
model_config.parameter_ranges = [sigma_s_left,sigma_s_right; sigma_a_left,sigma_a_right];
model_config.angular_basis_files = strings(numel(f_cor_basis_gmres_tar_list),1);
for model_level = 1:numel(f_cor_basis_gmres_tar_list)
    model_config.angular_basis_files(model_level) = fullfile(correction_dir, ...
        "f_cor_basis_gmres_tar_"+model_level+"_"+pod_run_tag+".mat");
end
model_config.trained_ranks = cellfun(@(basis) size(basis,2),rho_cor_basis_gmres_tar_list);

% Each manual run retains the effective settings and its completed POD levels.
save(fullfile(offline_dir,'config.mat'),'model_config','nosweep_workflow_config');
completed_levels = numel(model_config.trained_ranks);
selected_tolerances = pod_tol_list(1:completed_levels);
if direct_rank || ~isempty(fixed_ranks)
    selected_tolerances(:) = NaN;
end
rank_summary = table((1:completed_levels)',model_config.trained_ranks(:), ...
    selected_tolerances(:),'VariableNames',{'level','rank','pod_tolerance'});
if adaptive_training
    rank_summary.residual_reduction_factor = residual_reduction_factors(1:completed_levels)';
end
writetable(rank_summary,fullfile(offline_dir,'ranks.txt'),'Delimiter','tab');

model_file = fullfile(offline_dir,'rom_model.mat');
save(model_file,'model_config','pod_tol_list', ...
    'rho_cor_basis_gmres_tar_list','iso_cor_basis_gmres_tar_list', ...
    'reduced_transport_correction_gmres_tar_list','reduced_absorption_correction_gmres_tar_list', ...
    'reduced_scattering_rho_correction1_gmres_tar_list','reduced_scattering_rho_correction2_gmres_tar_list', ...
    'reduced_scattering_f_correction1_gmres_tar_list','reduced_scattering_f_correction2_gmres_tar_list', ...
    '-v7.3');

% Keep numeric payload sizes separate from MAT-file sizes and snapshot checkpoints.
storage_rows = zeros(numel(f_cor_basis_gmres_tar_list),7);
for storage_level = 1:size(storage_rows,1)
    angular_bytes = 8*numel(f_cor_basis_gmres_tar_list{storage_level});
    scalar_bytes = 8*(numel(rho_cor_basis_gmres_tar_list{storage_level}) ...
        +numel(iso_cor_basis_gmres_tar_list{storage_level}));
    operator_bytes = 8*(numel(reduced_transport_correction_gmres_tar_list{storage_level}) ...
        +numel(reduced_absorption_correction_gmres_tar_list{storage_level}) ...
        +numel(reduced_scattering_rho_correction1_gmres_tar_list{storage_level}) ...
        +numel(reduced_scattering_rho_correction2_gmres_tar_list{storage_level}) ...
        +numel(reduced_scattering_f_correction1_gmres_tar_list{storage_level}) ...
        +numel(reduced_scattering_f_correction2_gmres_tar_list{storage_level}));
    basis_listing = dir(fullfile(correction_dir,"f_cor_basis_gmres_tar_"+storage_level+"_"+pod_run_tag+".mat"));
    snapshot_listing = dir(fullfile(correction_dir,"f_gmres_correction_snapshot_iter_"+storage_level+"_"+pod_run_tag+".mat"));
    storage_rows(storage_level,:) = [storage_level,model_config.trained_ranks(storage_level), ...
        angular_bytes,scalar_bytes,operator_bytes,sum([basis_listing.bytes]),sum([snapshot_listing.bytes])];
end
storage_by_level = array2table(storage_rows,'VariableNames',{'level','rank', ...
    'angular_basis_bytes','scalar_basis_bytes','reduced_operator_bytes', ...
    'angular_basis_file_bytes','correction_snapshot_file_bytes'});
writetable(storage_by_level,fullfile(offline_dir,'storage_by_level.txt'),'Delimiter','tab');
model_listing = dir(model_file);
storage_summary = table(sum(storage_rows(:,2)),sum(storage_rows(:,3)), ...
    sum(storage_rows(:,4)+storage_rows(:,5)),sum(storage_rows(:,6)),model_listing.bytes, ...
    sum(storage_rows(:,6))+model_listing.bytes,sum(storage_rows(:,7)), ...
    'VariableNames',{'basis_vectors','angular_basis_bytes','online_model_payload_bytes', ...
    'angular_basis_file_bytes','online_model_file_bytes','model_disk_bytes','correction_snapshot_file_bytes'});
writetable(storage_summary,fullfile(offline_dir,'storage_summary.txt'),'Delimiter','tab');

% Totals include setup when supplied by the driver. Final summary serialization
% and worklog/PDF publication are outside this timing boundary.
offline_setup_seconds = 0;
if isfield(model_config,'setup_seconds')
    offline_setup_seconds = model_config.setup_seconds;
end
offline_variant = "adaptive";
if direct_defect_selection
    offline_variant = "adaptive-epsilon";
elseif direct_rank
    offline_variant = "direct-rank";
elseif ~isempty(pod_tolerances)
    offline_variant = "fixed-pod";
elseif ~isempty(fixed_ranks)
    offline_variant = "fixed-rank";
end
offline_wall_seconds = offline_setup_seconds+toc(offline_body_timer);
offline_diagnostic_seconds = sum(chapter_diagnostic_seconds);
offline_total_seconds = offline_wall_seconds-offline_diagnostic_seconds;
offline_stage_totals = sum(offline_time_breakdown{:,offline_stage_names},1);
offline_totals = table(offline_variant,N_training,numel(model_config.trained_ranks), ...
    offline_total_seconds,offline_wall_seconds,offline_diagnostic_seconds,offline_setup_seconds, ...
    'VariableNames',{'variant','training_samples','completed_levels','total_seconds', ...
    'wall_seconds','diagnostic_seconds','setup_seconds'});
offline_totals = [offline_totals,array2table(offline_stage_totals,'VariableNames',offline_stage_names)];
offline_totals.four_parts_seconds = sum(offline_stage_totals);
offline_totals.other_seconds = offline_total_seconds-offline_totals.four_parts_seconds;
offline_totals.evaluation_seconds = sum(offline_timing.evaluation_seconds);
offline_totals.operator_construction_seconds = sum(t_cor_operator(:));
offline_timing.totals = offline_totals;
offline_timing.four_part_breakdown = offline_time_breakdown;
offline_timing.storage = storage_summary;
writetable(offline_totals,fullfile(offline_dir,'offline_totals.txt'),'Delimiter','tab');
save(offline_dir+"/offline_timing_"+offline_tag+".mat", ...
    'offline_timing','offline_time_breakdown','offline_totals', ...
    'storage_by_level','storage_summary','rank_summary');

% Both standalone workflows record these tables in their command-window logs.
% Reporting occurs after the offline production timer has stopped.
fprintf('\nOffline variant: %s\n',offline_variant);
fprintf('\nRetained ranks and POD tolerances:\n');
disp(rank_summary);
fprintf('\nOffline timing by level (seconds):\n');
disp(removevars(offline_time_breakdown,{'evaluation_seconds','operator_construction_seconds', ...
    'operator_projection_seconds','selection_wall_seconds'}));
fprintf('\nOffline totals (seconds):\n');
disp(removevars(offline_totals,{'evaluation_seconds','operator_construction_seconds'}));
fprintf('\nStorage summary (bytes):\n');
disp(storage_summary);
fprintf('Offline results: %s\n',offline_dir);
