% Generate converged lattice snapshots with right-preconditioned FGMRES-DSA.
% Edit the training grid here; workflow selects data/*-Nx-Ny-trainN by count.
N_training_s = 11;
N_training_a = 11;
snapshot_residual_tol = 1e-12; % Independently checked true relative 2-norm
snapshot_gmres_tol = 1e-13;    % Slightly tighter internal stopping criterion
snapshot_max_iter = 50;

validateattributes(N_training_s,{'numeric'},{'scalar','integer','>=',2,'finite'});
validateattributes(N_training_a,{'numeric'},{'scalar','integer','>=',2,'finite'});
validateattributes(snapshot_residual_tol,{'numeric'},{'scalar','real','>',0,'<',1,'finite'});
validateattributes(snapshot_gmres_tol,{'numeric'}, ...
    {'scalar','real','>',0,'<=',snapshot_residual_tol,'finite'});
validateattributes(snapshot_max_iter,{'numeric'},{'scalar','integer','positive','finite'});

snapshot_script_dir = fileparts(mfilename('fullpath'));
snapshot_previous_dir = pwd;
snapshot_previous_path = path;

snapshot_total_timer = tic;
try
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
    rho_snapshot = zeros(spatial_dof,N_training);
    rhs_vec_snapshot = zeros(spatial_dof,N_training);
    f_snapshot = zeros(spatial_dof*Nv,N_training);
    iter_snapshot = zeros(N_training,1);
    true_relative_residual = zeros(N_training,1);
    angular_density_difference = zeros(N_training,1);
    residual_history = nan(N_training,max_iter+1);
    time_cross_section = zeros(N_training,1);
    time_rhs = zeros(N_training,1);
    time_dsa = zeros(N_training,1);
    time_solve = zeros(N_training,1);
    time_check = zeros(N_training,1);
    time_reconstruct = zeros(N_training,1);

    for training_sample = 1:N_training
        sample_timer = tic;
        sigma_s = training_parameters(training_sample,1);
        sigma_a = training_parameters(training_sample,2);
        fprintf('\nGMRES-DSA snapshot %d/%d: sigma_s=%g, sigma_a=%g\n', ...
            training_sample,N_training,sigma_s,sigma_a);

        phase_timer = tic;
        SigmaScattering = sigma_s*SigmaScatteringUnit;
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
        rho_initial = zeros(spatial_dof,1);
        if rhs_norm==0
            % Avoid the original solver's zero-RHS normalization.
            rho = rho_initial;
            sample_history = 0;
            sample_iter = 0;
        else
            [rho,sample_history,~,sample_iter] = my_fgmres( ...
                @I_minus_sweep_operator,rhs_vec,rho_initial, ...
                snapshot_gmres_tol,max_iter,@apply_dsa_preconditioner);
        end
        time_solve(training_sample) = toc(phase_timer);
        iter_snapshot(training_sample) = sample_iter;
        residual_history(training_sample,1:sample_iter+1) = ...
            sample_history(1:sample_iter+1).';

        phase_timer = tic;
        residual_norm = norm(rhs_vec-I_minus_sweep_operator(rho),2);
        residual_scale = rhs_norm;
        if residual_scale==0, residual_scale=1; end
        true_relative_residual(training_sample) = residual_norm/residual_scale;
        time_check(training_sample) = toc(phase_timer);
        if any(~isfinite(rho)) || ~isfinite(true_relative_residual(training_sample)) || ...
                true_relative_residual(training_sample)>snapshot_residual_tol
            error('snapshots:GMRESDSAUnconverged', ...
                ['Sample %d did not converge: true residual=%g, tolerance=%g, ' ...
                 'iterations=%d. No new snapshot dataset has been published.'], ...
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
        fprintf('Iterations=%d, true relative residual=%e, sample time=%.3f s\n', ...
            sample_iter,true_relative_residual(training_sample),toc(sample_timer));
    end

    % All samples have converged. Write flat, count-tagged files in data/.
    % Different sample counts coexist; repeating the same tag replaces that set.
    snapshot_save_timer = tic;
    snapshot_root = snapshot_script_dir;
    snapshot_run_dir = fullfile(snapshot_root,'data');
    if ~isfolder(snapshot_run_dir), mkdir(snapshot_run_dir); end
    % Keep paths in dataset metadata relative to the case results folder.
    tag = sprintf('-%d-%d-train%d',Nx,Ny,N_training);
    dataset = struct();
    dataset.solver = 'gmres_dsa';
    dataset.N_training_s = N_training_s;
    dataset.N_training_a = N_training_a;
    dataset.training_parameters = training_parameters;
    dataset.config = snapshot_discretization_config(source_vec);
    dataset.residual_tol = snapshot_residual_tol;
    dataset.gmres_tol = snapshot_gmres_tol;
    dataset.max_iter = snapshot_max_iter;
    dataset.rho_file = fullfile('data',['rho_snapshot' tag '.mat']);
    dataset.rhs_file = fullfile('data',['rhs_vec_snapshot' tag '.mat']);
    dataset.f_file = fullfile('data',['f_snapshot' tag '.mat']);
    dataset.parameters_file = fullfile('data',['training-parameters' tag '.txt']);
    write_rom_matrix(fullfile(snapshot_root,dataset.rho_file),rho_snapshot);
    write_rom_matrix(fullfile(snapshot_root,dataset.rhs_file),rhs_vec_snapshot);
    write_rom_matrix(fullfile(snapshot_root,dataset.f_file),f_snapshot);
    writematrix(training_parameters,fullfile(snapshot_root,dataset.parameters_file));
    writematrix(iter_snapshot,fullfile(snapshot_run_dir,['iter-snapshot' tag '.txt']));
    writematrix(true_relative_residual,fullfile(snapshot_run_dir,['residual-snapshot' tag '.txt']));
    writematrix(residual_history,fullfile(snapshot_run_dir,['residual-history' tag '.txt']));
    writematrix(angular_density_difference, ...
        fullfile(snapshot_run_dir,['angular-density-difference' tag '.txt']));
    sample_timing = table((1:N_training)',time_cross_section,time_rhs,time_dsa, ...
        time_solve,time_check,time_reconstruct, ...
        'VariableNames',{'sample','cross_section','rhs','dsa_setup','gmres_solve', ...
        'true_residual_check','angular_reconstruction'});
    writetable(sample_timing,fullfile(snapshot_run_dir,['time-snapshot' tag '.txt']), ...
        'Delimiter','tab');
    snapshot_save_seconds = toc(snapshot_save_timer);
    timing_summary = table(snapshot_setup_seconds,snapshot_save_seconds, ...
        toc(snapshot_total_timer),'VariableNames',{'setup','save','total_before_metadata'});
    timing_summary.solver = string(dataset.solver);
    timing_summary.training_samples = N_training;
    writetable(timing_summary,fullfile(snapshot_run_dir,['timing-summary' tag '.txt']), ...
        'Delimiter','tab');
    save(fullfile(snapshot_run_dir,['snapshot_dataset' tag '.mat']),'dataset','-v7.3');
    fprintf('\nAll %d converged snapshots saved to %s\n',N_training,snapshot_run_dir);
    fprintf('Next: set the workflow training grid to match train%d, then run_ad_msrb_fgmres_sweep_free.\n',N_training);
catch snapshot_error
    cd(snapshot_previous_dir);
    path(snapshot_previous_path);
    rethrow(snapshot_error);
end
cd(snapshot_previous_dir);
path(snapshot_previous_path);
