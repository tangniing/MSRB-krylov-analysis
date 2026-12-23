% Generate pin-cell snapshots with SI-DSA and record convergence and costs.
% Edit the training grid here; workflow selects data/*-Nx-Ny-trainN by count.
% Finite unconverged iterates are retained; publish after all samples finish.
N_training_s = 7;
N_training_a = 7;
snapshot_residual_tol = 1e-12; % Independently checked true relative 2-norm
snapshot_sidsa_tol = 1e-12;   % SI-DSA stopping criterion (true residual at every step)
snapshot_max_iter = 100;      % SI-DSA may need more iterations than GMRES-DSA

snapshot_script_dir = fileparts(mfilename('fullpath'));
snapshot_previous_dir = pwd;
snapshot_previous_path = path;
snapshot_log_state = [];
snapshot_error = [];
try
    addpath(fullfile(snapshot_script_dir,'rom'));
    snapshot_root = gmres_results_dir(snapshot_script_dir);
    snapshot_log_state = online_worklog('start', ...
        fullfile(snapshot_root,'worklogs','snapshot_sidsa'), ...
        'generate_converged_snapshot_sidsa');
    validateattributes(N_training_s,{'numeric'},{'scalar','integer','>=',2,'finite'});
    validateattributes(N_training_a,{'numeric'},{'scalar','integer','>=',2,'finite'});
    validateattributes(snapshot_residual_tol,{'numeric'},{'scalar','real','>',0,'<',1,'finite'});
    validateattributes(snapshot_sidsa_tol,{'numeric'}, ...
        {'scalar','real','>',0,'<=',snapshot_residual_tol,'finite'});
    validateattributes(snapshot_max_iter,{'numeric'},{'scalar','integer','positive','finite'});

    snapshot_total_timer = tic;
    cd(snapshot_script_dir);

    snapshot_setup_timer = tic;
    set_up_problem_and_discretization;
    apply_dsa = true;
    apply_zero_initial_guess = true;
    max_iter = snapshot_max_iter;
    local_rhs = zeros(local_dof,1);
    sigma_s_training = linspace(sigma_s_left,sigma_s_right,N_training_s);
    sigma_a_training = linspace(sigma_a_left,sigma_a_right,N_training_a);
    N_training = N_training_s*N_training_a;
    training_parameters = zeros(N_training,2);
    for i = 1:N_training_s
        for j = 1:N_training_a
            training_parameters((i-1)*N_training_a+j,:) = ...
                [sigma_s_training(i),sigma_a_training(j)];
        end
    end
    snapshot_setup_seconds = toc(snapshot_setup_timer);

    % No RHS cache: recompute with this discretization, source and parameters.
    snapshot_allocation_timer = tic;
    rho_snapshot = zeros(spatial_dof,N_training);
    rhs_vec_snapshot = zeros(spatial_dof,N_training);
    f_snapshot = zeros(spatial_dof*Nv,N_training);
    iter_snapshot = zeros(N_training,1);
    true_relative_residual = zeros(N_training,1);
    snapshot_converged = false(N_training,1);
    angular_density_difference = zeros(N_training,1);
    residual_history = nan(N_training,max_iter+1);
    time_cross_section = zeros(N_training,1);
    time_rhs = zeros(N_training,1);
    time_dsa = zeros(N_training,1);
    time_solve = zeros(N_training,1);
    time_check = zeros(N_training,1);
    time_reconstruct = zeros(N_training,1);
    time_sample_total = zeros(N_training,1);
    solve_sweeps = zeros(N_training,1);
    solve_sweep_seconds = zeros(N_training,1);
    dsa_apply_seconds = zeros(N_training,1);
    snapshot_allocation_seconds = toc(snapshot_allocation_timer);

    fprintf('SI-DSA snapshots: %d samples (%d x %d), stop %.3e, convergence %.3e, max_iter %d.\n', ...
        N_training,N_training_s,N_training_a,snapshot_sidsa_tol,snapshot_residual_tol,max_iter);
    fprintf('Finite unconverged snapshots will be saved and flagged; generation continues.\n');

    for training_sample = 1:N_training
        sample_timer = tic;
        sigma_s = training_parameters(training_sample,1);
        sigma_a = training_parameters(training_sample,2);
        fprintf('\nSI-DSA snapshot %d/%d: sigma_s=%g, sigma_a=%g\n', ...
            training_sample,N_training,sigma_s,sigma_a);

        phase_timer = tic;
        SigmaScattering = sigma_s*SigmaScatteringUnit1+SigmaScattering2;
        SigmaAbsorption = sigma_a*SigmaAbsorptionUnit;
        SigmaTotal = SigmaScattering+SigmaAbsorption;
        time_cross_section(training_sample) = toc(phase_timer);

        phase_timer = tic;
        rhs_vec = transport_sweep_rhs(rho_record,source_vec,local_rhs, ...
            DxMC,DxML,DxPC,DxPR,DyMC,DyMB,DyPC,DyPT,SigmaTotal, ...
            vx,vy,lbc_vec,rbc_vec,bbc_vec,tbc_vec);
        rhs_vec_snapshot(:,training_sample) = rhs_vec;
        time_rhs(training_sample) = toc(phase_timer);

        phase_timer = tic;
        diffusion_operator = DSA_diffusion_operator(SigmaScattering,SigmaTotal, ...
            [],DxMinus,DxPlus,DyMinus,DyPlus,true);
        time_dsa(training_sample) = toc(phase_timer);

        phase_timer = tic;
        rhs_norm = norm(rhs_vec,2);

        % Reuse the online SI-DSA implementation: rho <- rho + M_DSA^{-1}(b-A*rho).
        % It checks the true residual after every correction and handles zero RHS.
        [rho,sidsa_stats,sample_history] = solve_online_method( ...
            'sidsa',rhs_vec,snapshot_sidsa_tol,max_iter,{},{},{});
        time_solve(training_sample) = toc(phase_timer);
        sample_iter = sidsa_stats.iterations;
        iter_snapshot(training_sample) = sample_iter;
        solve_sweeps(training_sample) = sidsa_stats.solve_sweeps;
        solve_sweep_seconds(training_sample) = sidsa_stats.sweep_seconds;
        dsa_apply_seconds(training_sample) = sidsa_stats.dsa_apply_seconds;
        residual_history(training_sample,1:sample_iter+1) = ...
            reshape(sample_history(1:sample_iter+1),1,[]);

        phase_timer = tic;
        residual_norm = norm(rhs_vec-I_minus_sweep_operator(rho),2);
        residual_scale = rhs_norm;
        if residual_scale==0, residual_scale=1; end
        true_relative_residual(training_sample) = residual_norm/residual_scale;
        time_check(training_sample) = toc(phase_timer);
        if any(~isfinite(rho)) || ~isfinite(true_relative_residual(training_sample))
            error('snapshots:SIDSANonfinite', ...
                'Sample %d contains nonfinite solution or residual values.',training_sample);
        end
        snapshot_converged(training_sample) = ...
            true_relative_residual(training_sample)<=snapshot_residual_tol;
        if ~snapshot_converged(training_sample)
            warning('snapshots:SIDSAUnconverged', ...
                ['Sample %d did not converge: true residual=%g, tolerance=%g, ' ...
                 'iterations=%d. Retaining the final iterate and continuing.'], ...
                training_sample,true_relative_residual(training_sample), ...
                snapshot_residual_tol,sample_iter);
        end
        rho_snapshot(:,training_sample) = rho;

        phase_timer = tic;
        f = transport_sweep(zeros(spatial_dof*Nv,1),SigmaScattering*rho, ...
            source_vec,local_rhs,DxMC,DxML,DxPC,DxPR,DyMC,DyMB,DyPC,DyPT, ...
            SigmaTotal,vx,vy,lbc_vec,rbc_vec,bbc_vec,tbc_vec);
        assert(all(isfinite(f)),'Angular reconstruction contains nonfinite values.');
        f_snapshot(:,training_sample) = f;
        rho_from_f = zeros(spatial_dof,1);
        for v_ind = 1:Nv
            rows = (v_ind-1)*spatial_dof+(1:spatial_dof);
            rho_from_f = rho_from_f+vel_weight(v_ind)*f(rows);
        end

        % P*f-rho equals the density equation residual (up to roundoff).
        angular_density_difference(training_sample) = norm(rho_from_f-rho)/residual_scale;
        time_reconstruct(training_sample) = toc(phase_timer);
        time_sample_total(training_sample) = toc(sample_timer);
        fprintf(['Iterations=%d, true relative residual=%e, sample time=%.3f s, ' ...
            'elapsed=%.3f s\n'],sample_iter,true_relative_residual(training_sample), ...
            time_sample_total(training_sample),toc(snapshot_total_timer));
        fprintf(['  cross section %.3f s; RHS %.3f s; DSA setup %.3f s; solve %.3f s; ' ...
            'check %.3f s; reconstruction %.3f s\n'],time_cross_section(training_sample), ...
            time_rhs(training_sample),time_dsa(training_sample),time_solve(training_sample), ...
            time_check(training_sample),time_reconstruct(training_sample));
    end

    % All samples have finished. Write flat, count-tagged files in data/.
    % Different sample counts coexist; repeating the same tag replaces that set.
    snapshot_save_timer = tic;
    snapshot_run_dir = fullfile(snapshot_root,'data');
    if ~isfolder(snapshot_run_dir), mkdir(snapshot_run_dir); end
    % Keep paths in dataset metadata relative to the case results folder.
    tag = sprintf('-%d-%d-train%d',Nx,Ny,N_training);
    dataset = struct();
    dataset.solver = 'sidsa';
    dataset.N_training_s = N_training_s;
    dataset.N_training_a = N_training_a;
    dataset.training_parameters = training_parameters;
    dataset.config = snapshot_discretization_config(source_vec);
    dataset.residual_tol = snapshot_residual_tol;
    dataset.sidsa_tol = snapshot_sidsa_tol;
    dataset.max_iter = snapshot_max_iter;
    dataset.converged = snapshot_converged;
    dataset.all_converged = all(snapshot_converged);
    dataset.unconverged_samples = find(~snapshot_converged);
    dataset.true_relative_residual = true_relative_residual;
    dataset.unconverged_policy = 'retain-final-iterate';
    dataset.worklog_file = snapshot_log_state.txt;
    dataset.convergence_file = fullfile('data',['convergence-snapshot' tag '.txt']);
    dataset.rho_file = fullfile('data',['rho_snapshot' tag '.mat']);
    dataset.rhs_file = fullfile('data',['rhs_vec_snapshot' tag '.mat']);
    dataset.f_file = fullfile('data',['f_snapshot' tag '.mat']);
    dataset.parameters_file = fullfile('data',['training-parameters' tag '.txt']);
    dataset.timing_file = fullfile('data',['time-snapshot' tag '.txt']);
    dataset.timing_summary_file = fullfile('data',['timing-summary' tag '.txt']);
    dataset.timing_archive_file = fullfile('data',['snapshot_timing' tag '.mat']);
    write_rom_matrix(fullfile(snapshot_root,dataset.rho_file),rho_snapshot);
    write_rom_matrix(fullfile(snapshot_root,dataset.rhs_file),rhs_vec_snapshot);
    write_rom_matrix(fullfile(snapshot_root,dataset.f_file),f_snapshot);
    writematrix(training_parameters,fullfile(snapshot_root,dataset.parameters_file));
    writematrix(iter_snapshot,fullfile(snapshot_run_dir,['iter-snapshot' tag '.txt']));
    writematrix(true_relative_residual,fullfile(snapshot_run_dir,['residual-snapshot' tag '.txt']));
    writematrix(residual_history,fullfile(snapshot_run_dir,['residual-history' tag '.txt']));
    writematrix(angular_density_difference, ...
        fullfile(snapshot_run_dir,['angular-density-difference' tag '.txt']));
    snapshot_convergence = table((1:N_training)',training_parameters(:,1), ...
        training_parameters(:,2),iter_snapshot,true_relative_residual,snapshot_converged, ...
        'VariableNames',{'sample','sigma_s','sigma_a','iterations','true_relative_residual','converged'});
    writetable(snapshot_convergence,fullfile(snapshot_root,dataset.convergence_file),'Delimiter','tab');

    % The six main phase times do not overlap. Sweep/DSA application times below
    % are subcomponents of sidsa_solve, so must not be added to it again.
    sample_timing = table((1:N_training)',training_parameters(:,1),training_parameters(:,2), ...
        iter_snapshot,time_cross_section,time_rhs,time_dsa,time_solve,time_check,time_reconstruct, ...
        time_sample_total,solve_sweeps,solve_sweep_seconds,dsa_apply_seconds, ...
        'VariableNames',{'sample','sigma_s','sigma_a','iterations','cross_section','rhs', ...
        'dsa_setup','sidsa_solve','true_residual_check','angular_reconstruction','sample_total', ...
        'solve_sweeps','solve_sweep_seconds','dsa_apply_seconds'});
    writetable(sample_timing,fullfile(snapshot_run_dir,['time-snapshot' tag '.txt']), ...
        'Delimiter','tab');
    save(fullfile(snapshot_run_dir,['snapshot_dataset' tag '.mat']),'dataset','-v7.3');
    snapshot_save_seconds = toc(snapshot_save_timer);

    % Includes setup, allocation, all samples, verification, reconstruction and
    % writing the snapshot dataset. Only the final timing-report exports follow.
    snapshot_total_seconds = toc(snapshot_total_timer);
    timing_summary = table("sidsa",N_training,snapshot_setup_seconds,snapshot_allocation_seconds, ...
        sum(time_cross_section),sum(time_rhs),sum(time_dsa),sum(time_solve),sum(time_check), ...
        sum(time_reconstruct),sum(time_sample_total),snapshot_save_seconds,snapshot_total_seconds, ...
        'VariableNames',{'solver','training_samples','setup','allocation','cross_section','rhs', ...
        'dsa_setup','sidsa_solve','true_residual_check','angular_reconstruction','samples_total', ...
        'save','total_seconds'});
    writetable(timing_summary,fullfile(snapshot_run_dir,['timing-summary' tag '.txt']), ...
        'Delimiter','tab');
    save(fullfile(snapshot_run_dir,['snapshot_timing' tag '.mat']), ...
        'dataset','sample_timing','timing_summary','-v7.3');
    fprintf('\nAll %d snapshots saved to %s (%d converged, %d unconverged).\n', ...
        N_training,snapshot_run_dir,nnz(snapshot_converged),nnz(~snapshot_converged));
    if any(~snapshot_converged)
        fprintf('Unconverged sample IDs: %s\n',mat2str(find(~snapshot_converged)'));
    end
    fprintf('Snapshot generation total: %.6f s (including checks, reconstruction and dataset writes).\n', ...
        snapshot_total_seconds);
    fprintf('Use timing-summary%s.txt: total_seconds for the snapshot cost in break-even counts.\n',tag);
    fprintf('Next: set the workflow training grid to match train%d, then run_ad_msrb_fgmres_sweep_free.\n',N_training);
catch snapshot_error
    % Finalize the log before restoring state and propagating a genuine error.
end
if ~isempty(snapshot_log_state)
    try
        snapshot_log_state = online_worklog('finish',snapshot_log_state,snapshot_error);
    catch snapshot_log_error
        warning('snapshots:WorklogFinish','Log finalization failed: %s',snapshot_log_error.message);
    end
end
cd(snapshot_previous_dir);
path(snapshot_previous_path);
if ~isempty(snapshot_error)
    rethrow(snapshot_error);
end
