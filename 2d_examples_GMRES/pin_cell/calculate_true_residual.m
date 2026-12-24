%CALCULATE_TRUE_RESIDUAL Check selected samples from a saved online experiment.
% Reuse the original MSRB-FGMRES trajectory, then evaluate b-A*x_m explicitly.
% Save sample diagnostics separately. For adaptive runs with missing bounds,
% replay the ROM directions and compute their bounds at the archived solver settings.

% User settings.
residual_factor = 1e-2;
residual_growth = 1;
drop_converged_training = true;
training_count = 49;
test_indices = 2;       % Original test-set indices; also accepts [2 5].
experiment_override = ''; % Optional exact archive name; overrides automatic selection, including fixed/epsilon runs.
solve_tolerance = [];                 % Empty: use the saved online stopping tolerance.
iteration_limit = [];                % Empty: use the saved online iteration limit.
replay_missing_bounds = true;          % Compute missing adaptive bounds for the selected samples.
check_ffom = true;                    % Also check the FFOM iterate at every step.
save_krylov_state = false;            % Optional large arrays for further analysis.

project_dir = fileparts(mfilename('fullpath'));
previous_dir = pwd;
previous_path = path;

run_timer = tic;
log_state = [];
diagnostic_error = [];
addpath(fullfile(project_dir,'rom'));
results_dir = project_dir;

try
    validateattributes(residual_factor,{'numeric'},{'scalar','real','finite','>',0,'<',1});
    validateattributes(residual_growth,{'numeric'},{'scalar','real','finite','>',0});
    validateattributes(drop_converged_training,{'logical'},{'scalar'});
    validateattributes(training_count,{'numeric'},{'scalar','integer','positive','finite'});
    validateattributes(test_indices,{'numeric'},{'vector','nonempty','integer','positive','finite'});
    validateattributes(replay_missing_bounds,{'logical'},{'scalar'});
    validateattributes(check_ffom,{'logical'},{'scalar'});
    validateattributes(save_krylov_state,{'logical'},{'scalar'});
    test_indices = unique(test_indices(:).','stable');

    if isempty(experiment_override)
        % Match plot_figure_02_bounds: use archived metadata and completed online results.
        % The POD search seed is not a selected first-level SVD tolerance.
        experiment_settings = struct('training_count',training_count, ...
            'residual_factor',residual_factor,'residual_growth',residual_growth, ...
            'drop_converged_training',drop_converged_training,'experiment','');
        selected_paths = select_sweep_free_plot_experiment(results_dir,'adaptive',experiment_settings);
        experiment_name = selected_paths.experiment_name;
    else
        experiment_name = char(experiment_override);
    end

    offline_dir = fullfile(results_dir,'offline-results',experiment_name);
    online_dir = fullfile(results_dir,'online-results',experiment_name);
    model_file = fullfile(offline_dir,'rom_model.mat');
    comparison_files = dir(fullfile(online_dir,'online_comparison-*.mat'));
    assert(isfile(model_file),'trueResidual:MissingModel', ...
        'No saved model: %s',model_file);
    assert(~isempty(comparison_files),'trueResidual:MissingComparison', ...
        'Expected an online_comparison-*.mat in %s; found %d.',online_dir,numel(comparison_files));
    [~,newest] = max([comparison_files.datenum]);
    comparison_files = comparison_files(newest);
    comparison_file = fullfile(online_dir,comparison_files(1).name);
    saved_online = load(comparison_file);
    if isfield(saved_online,'bound_table')
        saved_online.bound_table = load_matching_plot_bounds(comparison_file,saved_online);
    end
    model = load(model_file);

    % Use the archived test pairs, without regenerating or shortening the test set.
    assert(numel(saved_online.sigma_s_test)==numel(saved_online.sigma_a_test), ...
        'trueResidual:ParameterCount','Saved parameter arrays have different lengths.');
    assert(all(test_indices<=numel(saved_online.sigma_s_test)), ...
        'trueResidual:SampleIndex','Test indices must lie between 1 and %d.', ...
        numel(saved_online.sigma_s_test));
    if isempty(solve_tolerance), solve_tolerance = saved_online.rho_gmres_tol; end
    if isempty(iteration_limit), iteration_limit = saved_online.max_iter; end
    validateattributes(solve_tolerance,{'numeric'},{'scalar','real','finite','>',0,'<',1});
    validateattributes(iteration_limit,{'numeric'},{'scalar','integer','positive','finite'});
    if isfield(saved_online,'total_aware_level_rom')
        total_aware_level_rom = saved_online.total_aware_level_rom;
    else
        % Pin-cell archives encode the level count in their filename.
        level_tag = regexp(comparison_files(1).name,'-level-(\d+)\.mat$','tokens','once');
        assert(~isempty(level_tag),'trueResidual:MissingLevels', ...
            'No online ROM level count is stored in this archive or its filename.');
        total_aware_level_rom = str2double(level_tag{1});
    end
    validateattributes(total_aware_level_rom,{'numeric'},{'scalar','integer','nonnegative','finite'});
    assert(total_aware_level_rom<=numel(model.rho_cor_basis_gmres_tar_list), ...
        'trueResidual:MissingLevels','The model does not contain the saved online ROM levels.');

    sample_tag = strjoin(cellstr(string(test_indices)),'-');
    result_dir = fullfile(online_dir,'true-residual',['samples-' sample_tag]);
    if ~isfolder(result_dir), mkdir(result_dir); end
    log_state = online_worklog('start',result_dir,'calculate_true_residual');
    log_state.archive_dir = result_dir;
    fprintf('Experiment: %s\nModel: %s\nOnline archive: %s\n', ...
        experiment_name,model_file,comparison_file);
    fprintf('Selected test indices: %s\nOutput: %s\n',mat2str(test_indices),result_dir);
    fprintf('Stop on computed residual <= %.3e; at most %d iterations.\n', ...
        solve_tolerance,iteration_limit);
    fprintf('Explicit FFOM checks: %d. Verification does not affect stopping.\n',check_ffom);

    % Rebuild the same full operator and reject incompatible saved models.
    cd(project_dir);

    setup_timer = tic;
    set_up_problem_and_discretization;
    discretization_setup_seconds = toc(setup_timer);
    assert(isequaln(model.model_config.discretization,snapshot_discretization_config(source_vec)), ...
        'trueResidual:Discretization','The current discretization, materials or source differ from the model.');
    if isfield(model.model_config,'parameter_ranges')
        assert(isequaln(model.model_config.parameter_ranges, ...
            [sigma_s_left,sigma_s_right; sigma_a_left,sigma_a_right]), ...
            'trueResidual:ParameterRanges','The current parameter ranges differ from the model.');
    end

    run_config = struct('experiment_name',experiment_name,'test_indices',test_indices, ...
        'solve_tolerance',solve_tolerance,'iteration_limit',iteration_limit, ...
        'replay_missing_bounds',replay_missing_bounds,'check_ffom',check_ffom,'save_krylov_state',save_krylov_state, ...
        'total_aware_level',total_aware_level_rom,'model_file',model_file, ...
        'comparison_file',comparison_file,'result_dir',result_dir, ...
        'discretization_setup_seconds',discretization_setup_seconds, ...
        'method',saved_online.tar_variant);
    save(fullfile(result_dir,'config.mat'),'run_config');
    residual_tables = cell(numel(test_indices),1);
    summary_rows = cell(numel(test_indices),1);

    for selected_index = 1:numel(test_indices)
        test_sample = test_indices(selected_index);
        sigma_s = saved_online.sigma_s_test(test_sample);
        sigma_a = saved_online.sigma_a_test(test_sample);
        fprintf('\n========== Sample %d | sigma_s = %.16g, sigma_a = %.16g ==========\n', ...
            test_sample,sigma_s,sigma_a);
        SigmaScattering = sigma_s*SigmaScatteringUnit1+SigmaScattering2;
        SigmaTotal = SigmaScattering+sigma_a*SigmaAbsorptionUnit;

        setup_timer = tic;
        diffusion_operator = DSA_diffusion_operator( ...
            SigmaScattering,SigmaTotal,[],DxMinus,DxPlus,DyMinus,DyPlus,true);
        dsa_setup_seconds = toc(setup_timer);

        rhs_timer = tic;
        local_rhs = zeros(local_dof,1);
        rhs_vec = transport_sweep_rhs( ...
            rho_record,source_vec,local_rhs,DxMC,DxML,DxPC,DxPR, ...
            DyMC,DyMB,DyPC,DyPT,SigmaTotal,vx,vy, ...
            lbc_vec,rbc_vec,bbc_vec,tbc_vec);
        rhs_seconds = toc(rhs_timer);
        b_norm = norm(rhs_vec,2);
        assert(b_norm>0 && isfinite(b_norm),'trueResidual:ZeroRHS', ...
            'This diagnostic expects a finite nonzero RHS.');

        operator_timer = tic;
        reduced_operators = cell(1,total_aware_level_rom);

        for aware_level = 1:total_aware_level_rom
            reduced_operators{aware_level} = ...
                model.reduced_transport_correction_gmres_tar_list{aware_level} ...
                +sigma_a*model.reduced_absorption_correction_gmres_tar_list{aware_level} ...
                +sigma_s*model.reduced_scattering_f_correction1_gmres_tar_list{aware_level} ...
                -sigma_s*model.reduced_scattering_rho_correction1_gmres_tar_list{aware_level} ...
                +model.reduced_scattering_f_correction2_gmres_tar_list{aware_level} ...
                -model.reduced_scattering_rho_correction2_gmres_tar_list{aware_level};
        end
        operator_seconds = toc(operator_timer);

        % Capture the small systems and bases without inserting verification sweeps.
        apply_zero_initial_guess = true;

        solve_timer = tic;
        [rho_final,computed_history,~,defects,computed_ffom,iterations,~, ...
            direction_capture_seconds,iteration_state] = msrb_fgmres_analysis( ...
            @I_minus_sweep_operator,rhs_vec,zeros(spatial_dof,1), ...
            solve_tolerance,iteration_limit,[],@apply_dsa_preconditioner, ...
            reduced_operators,model.rho_cor_basis_gmres_tar_list, ...
            model.iso_cor_basis_gmres_tar_list,total_aware_level_rom);
        replay_seconds = toc(solve_timer);
        computed_history = computed_history(1:iterations+1);
        computed_ffom = computed_ffom(1:iterations+1);

        % Keep original archived bounds separate from this new residual measurement.
        archived_bound_table = table();
        if isfield(saved_online,'bound_table') && ~isempty(saved_online.bound_table)
            archived_bound_table = saved_online.bound_table( ...
                saved_online.bound_table.sample==test_sample,:);
        end
        archived_history = saved_online.residual_history_gmres_tar(test_sample,:).';
        archived_history = archived_history(isfinite(archived_history));
        same_iteration_count = numel(archived_history)==iterations+1;
        common_count = min(numel(archived_history),iterations+1);
        archive_history_max_difference = max(abs( ...
            computed_history(1:common_count)-archived_history(1:common_count)));
        fprintf('Archive replay: same iteration count = %d, max history difference = %.3e.\n', ...
            same_iteration_count,archive_history_max_difference);

        % Recover missing plot diagnostics from this sample's verified ROM trajectory.
        replayed_bound_table = table();
        has_sweep_free = ismember('nosweep_one_step_bound',archived_bound_table.Properties.VariableNames) ...
            && any(isfinite(archived_bound_table.nosweep_one_step_bound));
        same_history = same_iteration_count && all(abs(computed_history-archived_history) ...
            <=1e-8*max(abs(archived_history),realmin));
        if replay_missing_bounds && strcmp(saved_online.tar_variant,'adaptive') && ~has_sweep_free && same_history && ...
                solve_tolerance==saved_online.rho_gmres_tol && iteration_limit==saved_online.max_iter
            reference_tol = 1e-13;
            reference_max_iter = 200;
            if isfield(model.model_config,'nosweep_reference_tol')
                reference_tol = model.model_config.nosweep_reference_tol;
            end
            if isfield(model.model_config,'nosweep_reference_max_iter')
                reference_max_iter = model.model_config.nosweep_reference_max_iter;
            end
            evaluate_collision_bound = prepare_online_collision_bound(SigmaTotal,SigmaScattering);
            sweep_free = nan(iterations+1,1);

            for level = 1:min(iterations,total_aware_level_rom)
                [reference,reference_stats] = solve_online_method('gmres-dsa',iteration_state.V(:,level), ...
                    reference_tol,reference_max_iter,{},{},{});
                delta = evaluate_collision_bound(reference-iteration_state.Z(:,level));
                sweep_free(level+1) = (delta+reference_stats.residual_2)*computed_ffom(level);
            end
            direct = [computed_history(1); defects(1:iterations).*computed_ffom(1:iterations)];
            replayed_bound_table = table(repmat(test_sample,iterations+1,1),(0:iterations)', ...
                computed_history,direct,sweep_free,'VariableNames',{'sample','step','relative_residual', ...
                'ffom_one_step_bound','nosweep_one_step_bound'});
        end

        true_history = nan(iterations+1,1);
        true_absolute = nan(iterations+1,1);
        true_inf = nan(iterations+1,1);
        vector_gap = nan(iterations+1,1);
        true_ffom = nan(iterations+1,1);
        ffom_vector_gap = nan(iterations+1,1);
        fgmres_check_seconds = zeros(iterations+1,1);
        ffom_check_seconds = zeros(iterations+1,1);
        verification_sweeps = 0;

        % At m=0 the initial solution is zero, so r_0=b requires no extra sweep.
        true_history(1) = 1;
        true_absolute(1) = b_norm;
        true_inf(1) = norm(rhs_vec,inf);
        vector_gap(1) = 0;
        if check_ffom
            true_ffom(1) = 1;
            ffom_vector_gap(1) = 0;
        end
        fprintf('\nStep       Computed FGMRES          True FGMRES            True FFOM\n');
        fprintf('%4d  %22.14e  %22.14e  %22.14e\n', ...
            0,computed_history(1),true_history(1),true_ffom(1));

        verification_timer = tic;
        for step = 1:iterations
            check_timer = tic;

            % Later Givens rotations leave these leading blocks unchanged.
            R_step = iteration_state.R(1:step,1:step);
            if R_step(step,step)==0
                % Match the solver's rank-deficient terminal step.
                coefficients = zeros(step,1);
                if step>1
                    coefficients(1:end-1)=R_step(1:end-1,1:end-1)\iteration_state.rotated_rhs(1:step-1);
                end
            else
                coefficients=R_step\iteration_state.rotated_rhs(1:step);
            end
            rho_step = iteration_state.initial_solution ...
                +iteration_state.Z(:,1:step)*coefficients;
            true_residual = rhs_vec-I_minus_sweep_operator(rho_step);
            verification_sweeps = verification_sweeps+1;
            true_absolute(step+1) = norm(true_residual,2);
            true_history(step+1) = true_absolute(step+1)/b_norm;
            true_inf(step+1) = norm(true_residual,inf);

            small_rhs = zeros(step+1,1);
            small_rhs(1) = iteration_state.r_norm;
            arnoldi_residual = iteration_state.V(:,1:step+1)*(small_rhs ...
                -iteration_state.H(1:step+1,1:step)*coefficients);
            vector_gap(step+1) = norm(true_residual-arnoldi_residual,2)/b_norm;
            fgmres_check_seconds(step+1) = toc(check_timer);

            if check_ffom
                check_timer = tic;
                ffom_matrix = iteration_state.H(1:step,1:step);
                if rcond(ffom_matrix)>eps(class(ffom_matrix))
                    ffom_coefficients = ffom_matrix\small_rhs(1:step);
                    rho_ffom = iteration_state.initial_solution ...
                        +iteration_state.Z(:,1:step)*ffom_coefficients;
                    ffom_true_residual = rhs_vec-I_minus_sweep_operator(rho_ffom);
                    verification_sweeps = verification_sweeps+1;
                    true_ffom(step+1) = norm(ffom_true_residual,2)/b_norm;
                    ffom_arnoldi_residual = iteration_state.V(:,1:step+1)*(small_rhs ...
                        -iteration_state.H(1:step+1,1:step)*ffom_coefficients);
                    ffom_vector_gap(step+1) = norm(ffom_true_residual-ffom_arnoldi_residual,2)/b_norm;
                else
                    warning('trueResidual:SingularFFOM', ...
                        'FFOM is undefined at step %d; its true residual is NaN.',step);
                end
                ffom_check_seconds(step+1) = toc(check_timer);
            end
            fprintf('%4d  %22.14e  %22.14e  %22.14e\n', ...
                step,computed_history(step+1),true_history(step+1),true_ffom(step+1));
        end
        verification_seconds = toc(verification_timer);

        % Scalar norm difference and vector gap are different diagnostics.
        residual_table = table(repmat(test_sample,iterations+1,1),(0:iterations).', ...
            computed_history,true_history,true_absolute,true_inf, ...
            abs(true_history-computed_history),vector_gap,computed_ffom,true_ffom, ...
            abs(true_ffom-computed_ffom),ffom_vector_gap,[NaN; defects(1:iterations)], ...
            fgmres_check_seconds,ffom_check_seconds, ...
            'VariableNames',{'sample','step','computed_relative_residual', ...
            'true_relative_residual','true_residual_2','true_residual_inf', ...
            'relative_norm_difference','relative_vector_gap','computed_ffom_residual', ...
            'true_ffom_residual','ffom_relative_norm_difference','ffom_relative_vector_gap', ...
            'defect','fgmres_check_seconds','ffom_check_seconds'});
        sample_info = struct('sample',test_sample,'sigma_s',sigma_s,'sigma_a',sigma_a, ...
            'b_norm',b_norm,'iterations',iterations,'dsa_setup_seconds',dsa_setup_seconds, ...
            'rhs_seconds',rhs_seconds,'operator_seconds',operator_seconds, ...
            'replay_seconds',replay_seconds,'direction_capture_seconds',direction_capture_seconds, ...
            'verification_seconds',verification_seconds,'rhs_sweeps',1, ...
            'solve_sweeps',iterations,'verification_sweeps',verification_sweeps, ...
            'computed_converged',computed_history(end)<=solve_tolerance, ...
            'true_converged',true_history(end)<=solve_tolerance, ...
            'same_iteration_count',same_iteration_count, ...
            'archive_history_max_difference',archive_history_max_difference);
        sample_stem = fullfile(result_dir,sprintf('sample%d',test_sample));
        save([sample_stem '.mat'],'run_config','sample_info','residual_table', ...
            'rho_final','archived_history','archived_bound_table','replayed_bound_table');
        if save_krylov_state
            save([sample_stem '.mat'],'iteration_state','-append'); %#ok<UNRCH>
        end
        writetable(residual_table,[sample_stem '.txt'],'Delimiter','tab');
        residual_tables{selected_index} = residual_table;
        summary_rows{selected_index} = struct2table(sample_info);
        fprintf('Replay: %.3f s; verification: %.3f s (%d additional full sweeps).\n', ...
            replay_seconds,verification_seconds,verification_sweeps);
        fprintf('Final true relative residual: %.16e; meets tolerance: %d.\n', ...
            true_history(end),sample_info.true_converged);
        fprintf('Saved: %s.mat / .txt\n',sample_stem);
    end

    residuals = vertcat(residual_tables{:});
    sample_summary = vertcat(summary_rows{:});
    wall_seconds = toc(run_timer);
    save(fullfile(result_dir,'true_residual.mat'),'run_config','residuals', ...
        'sample_summary','wall_seconds');
    writetable(residuals,fullfile(result_dir,'true_residual.txt'),'Delimiter','tab');
    writetable(sample_summary,fullfile(result_dir,'sample_summary.txt'),'Delimiter','tab');
    fprintf('\nWorkflow wall time before log export: %.3f s.\n',wall_seconds);
    fprintf('These diagnostic timings do not replace the saved online timings.\n');
catch diagnostic_error
    % Finish the diagnostic worklog even when a sample fails.
end

if ~isempty(log_state)
    try
        log_state = online_worklog('finish',log_state,diagnostic_error);
    catch log_error
        warning('trueResidual:Worklog','Worklog finalization failed: %s',log_error.message);
    end
end
cd(previous_dir);
path(previous_path);
if ~isempty(diagnostic_error), rethrow(diagnostic_error); end
