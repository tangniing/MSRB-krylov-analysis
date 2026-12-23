% Run MSRB-FGMRES with independently optional SI-DSA/GMRES-DSA baselines and bounds.
max_iter = 100;
rho_gmres_tol = 1e-11;
total_aware_level_rom = 3;
plot_reference_solution = false;
N_test = 40;
enable_sidsa = true;
enable_gmres_dsa = true;
enable_bound_diagnostics = true;
enable_projection_diagnostics = false;
enable_nosweep_diagnostics = true;
nosweep_reference_tol = 1e-13;
nosweep_reference_max_iter = 200;
if exist('nosweep_workflow_config','var')
    if isfield(nosweep_workflow_config,'enable_sidsa')
        enable_sidsa = nosweep_workflow_config.enable_sidsa;
    end
    if isfield(nosweep_workflow_config,'enable_gmres_dsa')
        enable_gmres_dsa = nosweep_workflow_config.enable_gmres_dsa;
    end
    if isfield(nosweep_workflow_config,'enable_bound_diagnostics')
        enable_bound_diagnostics = nosweep_workflow_config.enable_bound_diagnostics;
    end
    if isfield(nosweep_workflow_config,'enable_projection_diagnostics')
        enable_projection_diagnostics = nosweep_workflow_config.enable_projection_diagnostics;
    end
    if isfield(nosweep_workflow_config,'enable_nosweep_diagnostics')
        enable_nosweep_diagnostics = nosweep_workflow_config.enable_nosweep_diagnostics;
    end
    if isfield(nosweep_workflow_config,'nosweep_reference_tol')
        nosweep_reference_tol = nosweep_workflow_config.nosweep_reference_tol;
    end
    if isfield(nosweep_workflow_config,'nosweep_reference_max_iter')
        nosweep_reference_max_iter = nosweep_workflow_config.nosweep_reference_max_iter;
    end
    total_aware_level_rom = nosweep_workflow_config.total_aware_level;
    max_iter = nosweep_workflow_config.max_iter;
    rho_gmres_tol = nosweep_workflow_config.rho_gmres_tol;
    N_test = nosweep_workflow_config.N_test;
    plot_reference_solution = nosweep_workflow_config.plot_reference_solution;
end
validateattributes(enable_sidsa,{'logical'},{'scalar'});
validateattributes(enable_gmres_dsa,{'logical'},{'scalar'});
validateattributes(enable_bound_diagnostics,{'logical'},{'scalar'});
validateattributes(enable_nosweep_diagnostics,{'logical'},{'scalar'});

% Disabling bounds also disables their reference solves and direction capture.
enable_nosweep_diagnostics = enable_bound_diagnostics && enable_nosweep_diagnostics;
fprintf('Online switches: SI-DSA=%d, GMRES-DSA=%d, bounds=%d, no-sweep bounds=%d.\n', ...
    enable_sidsa,enable_gmres_dsa,enable_bound_diagnostics,enable_nosweep_diagnostics);
validateattributes(nosweep_reference_tol,{'numeric'},{'scalar','real','finite','>',0,'<',1});
validateattributes(nosweep_reference_max_iter,{'numeric'},{'scalar','integer','positive','finite'});

% Training can finish early when all training parameters reach the solve tolerance.
total_aware_level_rom = min(total_aware_level_rom,numel(rho_cor_basis_gmres_tar_list));
tar_method = 'AD-MSRB-FGMRES';
tar_variant = "adaptive";
pod_tol_tag = "no-rom";
if exist('nosweep_workflow_config','var') && isfield(nosweep_workflow_config,'direct_rank') ...
        && nosweep_workflow_config.direct_rank
    tar_method = 'Direct-rank MSRB-FGMRES';
    tar_variant = "direct-rank";
    pod_tol_tag = "direct-rank";
elseif exist('nosweep_workflow_config','var') && isfield(nosweep_workflow_config,'pod_tolerances') ...
        && ~isempty(nosweep_workflow_config.pod_tolerances)
    online_tolerances = nosweep_workflow_config.pod_tolerances(:).';
    tar_variant = "fixed-pod";
    online_ranks = cellfun(@(basis) size(basis,2),rho_cor_basis_gmres_tar_list(1:total_aware_level_rom));
    online_ranks = reshape(online_ranks,1,[]);
    rank_label = "[]";
    rank_tag = "no-rom";
    if total_aware_level_rom > 0
        rank_label = "["+strjoin(string(online_ranks)," ")+"]";
        rank_tag = strjoin(string(online_ranks),"_");
    end
    tar_method = sprintf('MSRB-FGMRES | fixed POD tolerances %s | trained ranks %s', ...
        mat2str(online_tolerances),rank_label);
    pod_tol_tag = "fixed-pod-"+strjoin(compose("%g",online_tolerances),"_")+"-ranks-"+rank_tag;
elseif exist('nosweep_workflow_config','var') && isfield(nosweep_workflow_config,'fixed_ranks') ...
        && ~isempty(nosweep_workflow_config.fixed_ranks)
    online_ranks = nosweep_workflow_config.fixed_ranks(1:total_aware_level_rom);
    tar_variant = "fixed-rank";
    tar_method = sprintf('Fixed-rank MSRB-FGMRES %s',mat2str(online_ranks));
    pod_tol_tag = "fixed-ranks-"+strjoin(string(online_ranks),"_");
elseif total_aware_level_rom > 0
    pod_tol_tag = strjoin(compose("%g",pod_tol_list(1:total_aware_level_rom)),"_");
end
case_results = fileparts(mfilename('fullpath'));
online_dir = string(fullfile(case_results,'online-results'));
plot_dir = fullfile(case_results,'plot');
if exist('nosweep_workflow_config','var') && isfield(nosweep_workflow_config,'output_paths')
    online_dir = string(nosweep_workflow_config.output_paths.online);
    if isfield(nosweep_workflow_config.output_paths,'plot')
        plot_dir = nosweep_workflow_config.output_paths.plot;
    end
elseif exist('nosweep_workflow_config','var') && isfield(nosweep_workflow_config,'output_dir')
    online_dir = fullfile(nosweep_workflow_config.output_dir,"online-results");
    plot_dir = fullfile(nosweep_workflow_config.output_dir,"plot");
end
if ~isfolder(online_dir), mkdir(online_dir); end

[X,Y] = meshgrid(x_center,y_center);
rng(10086);
sigma_s_test = sigma_s_left+(sigma_s_right-sigma_s_left)*rand(N_test,1);
sigma_a_test = sigma_a_left+(sigma_a_right-sigma_a_left)*rand(N_test,1);
local_rhs = zeros(local_dof,1);
rho_gmres_snapshot = zeros(spatial_dof,N_test);
rho_sidsa_snapshot = zeros(spatial_dof,N_test*double(enable_sidsa));
rho_gmres_dsa_snapshot = zeros(spatial_dof,N_test*double(enable_gmres_dsa));
residual_history_gmres_tar = nan(N_test,max_iter+1);
residual_times_bnorm_gmres_tar = nan(N_test,max_iter+1);
inexactness_gmres_tar = nan(N_test,max_iter+1);
fom_residual_gmres_tar = nan(N_test,max_iter+1);
relative_residual_sidsa = nan(N_test*double(enable_sidsa),max_iter+1);
relative_residual_gmres_dsa = nan(N_test*double(enable_gmres_dsa),max_iter+1);
absolute_residual_gmres_dsa = nan(N_test*double(enable_gmres_dsa),max_iter+1);
projection_tables = cell(N_test,double(enable_projection_diagnostics));
projection_output = cell(1,double(enable_projection_diagnostics || enable_nosweep_diagnostics));
nosweep_defect_bound = nan(N_test,max_iter+1);
nosweep_one_step_bound = nan(N_test,max_iter+1);
nosweep_rows = nan(N_test*total_aware_level_rom,17);
nosweep_row_count = 0;
nosweep_setup_seconds = zeros(N_test,1);
nosweep_reference_seconds = zeros(N_test,1);
nosweep_evaluation_seconds = zeros(N_test,1);
nosweep_diagnostic_seconds = zeros(N_test,1);
nosweep_reference_sweeps = zeros(N_test,1);
gmres_stats = cell(N_test,1);
sidsa_stats = cell(N_test*double(enable_sidsa),1);
gmres_dsa_stats = cell(N_test*double(enable_gmres_dsa),1);
setup_times = zeros(N_test,1);
rhs_times = zeros(N_test,1);
operator_times = zeros(N_test,1);

for test_sample = 1:N_test
    sigma_s = sigma_s_test(test_sample);
    sigma_a = sigma_a_test(test_sample);
    SigmaScattering = sigma_s*SigmaScatteringUnit;
    SigmaTotal = SigmaScattering+sigma_a*SigmaAbsorptionUnit;

    setup_timer = tic;
    diffusion_operator = DSA_diffusion_operator( ...
        SigmaScattering,SigmaTotal,[],DxMinus,DxPlus,DyMinus,DyPlus,true);
    setup_seconds = toc(setup_timer);

    rhs_timer = tic;
    rhs_vec = transport_sweep_rhs( ...
        rho_record,source_vec,local_rhs,DxMC,DxML,DxPC,DxPR, ...
        DyMC,DyMB,DyPC,DyPT,SigmaTotal,vx,vy, ...
        lbc_vec,rbc_vec,bbc_vec,tbc_vec);
    rhs_seconds = toc(rhs_timer);

    operator_timer = tic;
    pod_cor_operator_gmres_tar_list = cell(1,total_aware_level_rom);

    for aware_level = 1:total_aware_level_rom
        pod_cor_operator_gmres_tar_list{aware_level} = ...
            reduced_transport_correction_gmres_tar_list{aware_level} ...
            +sigma_a*reduced_absorption_correction_gmres_tar_list{aware_level} ...
            +sigma_s*reduced_scattering_f_correction1_gmres_tar_list{aware_level} ...
            -sigma_s*reduced_scattering_rho_correction1_gmres_tar_list{aware_level};
    end
    operator_seconds = toc(operator_timer);

    if enable_sidsa
        fprintf('\n========== Online sample %d/%d | SIDSA ==========\n', ...
            test_sample,N_test);
        fprintf('sigma_s = %.12e, sigma_a = %.12e\n',sigma_s,sigma_a);
        [rho_sidsa, sidsa_stats{test_sample}, ...
            relative_residual_sidsa(test_sample,:)] = solve_online_method( ...
            'sidsa',rhs_vec,rho_gmres_tol,max_iter,{},{},{});
    end

    if enable_gmres_dsa
        fprintf('\n========== Online sample %d/%d | GMRES-DSA ==========\n', ...
            test_sample,N_test);
        fprintf('sigma_s = %.12e, sigma_a = %.12e\n',sigma_s,sigma_a);
        [rho_gmres_dsa, gmres_dsa_stats{test_sample}, ...
            relative_residual_gmres_dsa(test_sample,:), ...
            absolute_residual_gmres_dsa(test_sample,:)] = solve_online_method( ...
            'gmres-dsa',rhs_vec,rho_gmres_tol,max_iter,{},{},{});
    end

    fprintf('\n========== Online sample %d/%d | %s ==========\n', ...
        test_sample,N_test,tar_method);
    fprintf('sigma_s = %.12e, sigma_a = %.12e\n',sigma_s,sigma_a);
    [rho_gmres, gmres_stats{test_sample}, ...
        residual_history_gmres_tar(test_sample,:), ...
        residual_times_bnorm_gmres_tar(test_sample,:), ...
        inexactness_gmres_tar(test_sample,:), ...
        fom_residual_gmres_tar(test_sample,:), projection_output{:}] = solve_online_method( ...
        'targmres',rhs_vec,rho_gmres_tol,max_iter, ...
        pod_cor_operator_gmres_tar_list,rho_cor_basis_gmres_tar_list, ...
        iso_cor_basis_gmres_tar_list);

    % Evaluate the collision bound after the timed solve, on the actual ROM directions.
    % A*(z_reference-z_ROM) differs from the true defect by the reference residual.
    if enable_nosweep_diagnostics && ~isempty(projection_output{1})
        nosweep_timer = tic;

        nosweep_setup_timer = tic;
        nosweep_collision = (SigmaTotal+SigmaTotal')/2;
        nosweep_lower = min(full(diag(nosweep_collision) ...
            -sum(abs(nosweep_collision),2)+abs(diag(nosweep_collision))));

        % Complementary lattice masks give an additional coercivity estimate.
        nosweep_mass = SigmaScatteringUnit+SigmaAbsorptionUnit;
        nosweep_mass_lower = min(full(diag(nosweep_mass) ...
            -sum(abs(nosweep_mass),2)+abs(diag(nosweep_mass))));
        nosweep_lower = max(nosweep_lower,min(sigma_s,sigma_a)*nosweep_mass_lower);
        assert(isfinite(nosweep_lower) && nosweep_lower>0, ...
            'No positive Euclidean coercivity bound for SigmaTotal.');
        nosweep_inverse_diagonal = [];
        if isdiag(nosweep_collision)
            nosweep_inverse_diagonal = 1./full(diag(nosweep_collision));
        else
            nosweep_collision_factor = decomposition(nosweep_collision,'chol');
        end
        nosweep_setup_seconds(test_sample) = toc(nosweep_setup_timer);

        for nosweep_level = 1:size(projection_output{1},2)
            nosweep_direction = projection_output{1}(:,nosweep_level);

            nosweep_reference_timer = tic;
            [nosweep_reference,nosweep_reference_stats] = solve_online_method( ...
                'gmres-dsa',nosweep_direction,nosweep_reference_tol, ...
                nosweep_reference_max_iter,{},{},{});
            nosweep_reference_elapsed = toc(nosweep_reference_timer);
            nosweep_reference_seconds(test_sample) = ...
                nosweep_reference_seconds(test_sample)+nosweep_reference_elapsed;

            % The RHS is an existing Arnoldi vector, so there is no RHS sweep.
            nosweep_sweeps = nosweep_reference_stats.solve_sweeps ...
                +nosweep_reference_stats.diagnostic_sweeps;
            nosweep_reference_sweeps(test_sample) = ...
                nosweep_reference_sweeps(test_sample)+nosweep_sweeps;

            % Reconstruct the same Galerkin action; no operator sweep occurs here.
            nosweep_evaluation_timer = tic;
            nosweep_action = M_preconditioner_inverse(nosweep_direction, ...
                pod_cor_operator_gmres_tar_list{nosweep_level}, ...
                rho_cor_basis_gmres_tar_list{nosweep_level}, ...
                iso_cor_basis_gmres_tar_list{nosweep_level});
            nosweep_t = nosweep_reference-nosweep_action;
            nosweep_v = SigmaScattering*nosweep_t;
            if isempty(nosweep_inverse_diagonal)
                nosweep_w = nosweep_collision_factor\nosweep_v;
            else
                nosweep_w = nosweep_inverse_diagonal.*nosweep_v;
            end
            nosweep_c = nosweep_t-nosweep_w/2;
            nosweep_radius = sqrt(max(0,real(nosweep_v'*nosweep_w)))/2;
            if isempty(nosweep_inverse_diagonal)
                nosweep_inverse_norm_sq = real(nosweep_c'*(nosweep_collision_factor\nosweep_c));
            else
                nosweep_inverse_norm_sq = sum(abs(nosweep_c).^2.*nosweep_inverse_diagonal);
            end
            nosweep_cross = sqrt(2*nosweep_radius*sqrt(max(0,nosweep_inverse_norm_sq)));
            nosweep_delta = hypot(norm(nosweep_c), ...
                hypot(nosweep_cross,nosweep_radius/sqrt(nosweep_lower)));
            nosweep_corrected_delta = nosweep_delta+nosweep_reference_stats.residual_2;
            nosweep_triangle = norm(nosweep_c)+nosweep_radius/sqrt(nosweep_lower) ...
                +nosweep_reference_stats.residual_2;
            nosweep_evaluated = all(isfinite(nosweep_t)) ...
                && all(isfinite([nosweep_delta,nosweep_corrected_delta,nosweep_triangle]));
            if ~nosweep_evaluated
                nosweep_delta = NaN;
                nosweep_corrected_delta = NaN;
                nosweep_triangle = NaN;
            end

            % FOM history index LEVEL is the residual before ROM step LEVEL.
            nosweep_bound = nosweep_corrected_delta*fom_residual_gmres_tar(test_sample,nosweep_level);
            nosweep_defect_bound(test_sample,nosweep_level+1) = nosweep_corrected_delta;
            nosweep_one_step_bound(test_sample,nosweep_level+1) = nosweep_bound;
            nosweep_exact_defect = inexactness_gmres_tar(test_sample,nosweep_level);
            nosweep_margin = nosweep_corrected_delta-nosweep_exact_defect;
            nosweep_violated = nosweep_evaluated ...
                && nosweep_margin < -1e-10*max(1,nosweep_exact_defect);
            nosweep_evaluation_elapsed = toc(nosweep_evaluation_timer);
            nosweep_evaluation_seconds(test_sample) = ...
                nosweep_evaluation_seconds(test_sample)+nosweep_evaluation_elapsed;

            nosweep_row_count = nosweep_row_count+1;
            nosweep_rows(nosweep_row_count,:) = [test_sample,nosweep_level, ...
                size(rho_cor_basis_gmres_tar_list{nosweep_level},2),nosweep_evaluated, ...
                nosweep_exact_defect,nosweep_delta,nosweep_corrected_delta,nosweep_triangle, ...
                nosweep_bound,nosweep_margin,nosweep_violated, ...
                nosweep_reference_stats.relative_residual_2,nosweep_reference_stats.residual_2, ...
                nosweep_reference_stats.converged,nosweep_sweeps, ...
                nosweep_reference_elapsed,nosweep_evaluation_elapsed];
            if ~nosweep_reference_stats.converged
                warning('nosweep:OnlineReferenceNotConverged', ...
                    ['Sample %d level %d: reference residual %.3e exceeds %.3e; ' ...
                     'the bound includes the measured reference residual.'], ...
                    test_sample,nosweep_level,nosweep_reference_stats.relative_residual_2, ...
                    nosweep_reference_tol);
            end
        end
        nosweep_diagnostic_seconds(test_sample) = toc(nosweep_timer) ...
            +gmres_stats{test_sample}.direction_capture_seconds;
    end

    if enable_projection_diagnostics
        projection_tables{test_sample} = measure_online_projection( ...
            projection_output{1},f_cor_basis_gmres_tar_list,test_sample,sigma_s,sigma_a);
    end
    rho_gmres_snapshot(:,test_sample) = rho_gmres;
    if enable_sidsa
        rho_sidsa_snapshot(:,test_sample) = rho_sidsa;
    end
    if enable_gmres_dsa
        rho_gmres_dsa_snapshot(:,test_sample) = rho_gmres_dsa;
    end
    setup_times(test_sample,1) = setup_seconds;
    rhs_times(test_sample,1) = rhs_seconds;
    operator_times(test_sample,1) = operator_seconds;
end

% Totals charge each method for the shared RHS and DSA setup once.
% total_seconds excludes final residual checks, reference solves and direction capture.
gmres_results = struct2table(vertcat(gmres_stats{:}));
sidsa_results = table();
gmres_dsa_results = table();
methods = {};
results = {};
if enable_sidsa
    sidsa_results = struct2table(vertcat(sidsa_stats{:}));
    methods{end+1} = 'SIDSA';
    results{end+1} = sidsa_results;
end
if enable_gmres_dsa
    gmres_dsa_results = struct2table(vertcat(gmres_dsa_stats{:}));
    methods{end+1} = 'GMRES-DSA';
    results{end+1} = gmres_dsa_results;
end
methods{end+1} = tar_method;
results{end+1} = gmres_results;
online_summary_rows = cell(numel(methods),1);
for method_index = 1:numel(methods)
    result = results{method_index};
    result.sample = (1:N_test)';
    result.method = repmat(string(methods{method_index}),N_test,1);
    result.variant = repmat(tar_variant,N_test,1);
    result.sigma_s = sigma_s_test;
    result.sigma_a = sigma_a_test;
    result.dsa_setup_seconds = setup_times;
    result.rhs_seconds = rhs_times;
    result.operator_seconds = operator_times*strcmp(methods{method_index},tar_method);
    result.total_seconds = result.solve_seconds ...
        +result.dsa_setup_seconds+result.rhs_seconds+result.operator_seconds;
    result.deployment_sweeps = result.solve_sweeps+result.rhs_sweeps;
    result.nosweep_reference_seconds = nosweep_reference_seconds*strcmp(methods{method_index},tar_method);
    result.nosweep_evaluation_seconds = nosweep_evaluation_seconds*strcmp(methods{method_index},tar_method);
    result.nosweep_diagnostic_seconds = nosweep_diagnostic_seconds*strcmp(methods{method_index},tar_method);
    result.nosweep_reference_sweeps = nosweep_reference_sweeps*strcmp(methods{method_index},tar_method);
    results{method_index} = result;
    online_summary_rows{method_index} = table(string(methods{method_index}),tar_variant,N_test, ...
        mean(result.deployment_sweeps),mean(result.iterations),mean(result.total_seconds), ...
        mean(result.solve_seconds),mean(result.relative_residual_2),nnz(result.converged), ...
        all(result.converged),mean(result.nosweep_diagnostic_seconds),mean(result.nosweep_reference_sweeps), ...
        'VariableNames',{'method','variant','test_samples','mean_sweeps','mean_iterations', ...
        'mean_seconds','mean_solve_seconds','mean_relative_residual','converged_samples', ...
        'all_converged','mean_nosweep_diagnostic_seconds','mean_nosweep_reference_sweeps'});

    % Include iteration and RHS sweeps; exclude extra residual diagnostics.
    fprintf('%s: mean iter %.2f, sweeps %.2f, time %.6e s\n', ...
        methods{method_index},mean(result.iterations), ...
        mean(result.solve_sweeps+result.rhs_sweeps),mean(result.total_seconds));
    fprintf('Mean final 2-norm %.6e, relative 2-norm %.6e, inf-norm %.6e\n', ...
        mean(result.residual_2),mean(result.relative_residual_2), ...
        mean(result.residual_inf));

    for test_sample = 1:N_test
        fprintf(['  Sample %d: sigma_s = %.12e, sigma_a = %.12e, ' ...
            'final inf-norm %.6e, converged %d\n'], ...
            test_sample,result.sigma_s(test_sample),result.sigma_a(test_sample), ...
            result.residual_inf(test_sample),result.converged(test_sample));
    end
end
online_summary = vertcat(online_summary_rows{:});
writetable(online_summary,fullfile(online_dir,'online_summary.txt'),'Delimiter','tab');
if enable_sidsa
    sidsa_results = results{1};
end
gmres_results = results{end};
if enable_gmres_dsa
    gmres_dsa_results = results{1+double(enable_sidsa)};
end
iter_gmres_tar = gmres_results.iterations';
t_gmres_tar = gmres_results.total_seconds';
residual_final_gmres_tar = gmres_results.residual_inf';

file_name_iter      = online_dir+"/iter_result_gmres_tar_ns3-"+pod_tol_tag+"-level-"+num2str(total_aware_level_rom)+".txt";
file_name_time      = online_dir+"/time_result_gmres_tar_ns3-"+pod_tol_tag+"-level-"+num2str(total_aware_level_rom)+".txt";
file_name_residual  = online_dir+"/residual_result_gmres_tar_ns3-"+pod_tol_tag+"-level-"+num2str(total_aware_level_rom)+".txt";
file_name_residual_history = online_dir+"/residual_history_gmres_tars_ns3-"+pod_tol_tag+"-level-"+num2str(total_aware_level_rom)+".txt";
file_name_inexactness = online_dir+"/inexactness_gmres_tar_ns3-"+pod_tol_tag+"-level-"+num2str(total_aware_level_rom)+".txt";
file_name_fom_residual = online_dir+"/fom_residual_gmres_tar_ns3-"+pod_tol_tag+"-level-"+num2str(total_aware_level_rom)+".txt";

writematrix(iter_gmres_tar,file_name_iter);
writematrix(t_gmres_tar,file_name_time);
writematrix(residual_final_gmres_tar,file_name_residual);
writematrix(residual_history_gmres_tar,file_name_residual_history);
writematrix(inexactness_gmres_tar,file_name_inexactness);
writematrix(fom_residual_gmres_tar,file_name_fom_residual);

result_tag = pod_tol_tag+"-level-"+num2str(total_aware_level_rom);
writetable(gmres_results,online_dir+"/gmres_metrics-"+result_tag+".txt", ...
    'Delimiter','tab');
if enable_gmres_dsa
    writetable(gmres_dsa_results,online_dir+"/gmres_dsa_metrics-"+result_tag+".txt", ...
        'Delimiter','tab');
    writematrix(relative_residual_gmres_dsa, ...
        online_dir+"/gmres_dsa_residual_history-"+result_tag+".txt");
    writematrix(absolute_residual_gmres_dsa, ...
        online_dir+"/gmres_dsa_absolute_residual_history-"+result_tag+".txt");
end
if enable_sidsa
    writetable(sidsa_results,online_dir+"/sidsa_metrics-"+result_tag+".txt", ...
        'Delimiter','tab');
    writematrix(relative_residual_sidsa, ...
        online_dir+"/sidsa_residual_history-"+result_tag+".txt");
end
save(fullfile(online_dir,'rho_gmres_plot_data.mat'), ...
    'rho_gmres_snapshot', ...
    'sigma_s_test','sigma_a_test', ...
    'x_center','y_center','ind_space','Nx','Ny','N_test','-v7.3');

% Reference solves are diagnostics, separate from the TAR solver statistics.
if enable_projection_diagnostics
    projection_results = vertcat(projection_tables{:});
    writetable(projection_results,fullfile(online_dir,'relative_projection_error.txt'), ...
        'Delimiter','tab');
    save(fullfile(online_dir,'relative_projection_error.mat'),'projection_results');
    disp(projection_results);
end

% Paired deployment metrics and FFOM bounds, with diagnostic work separate.
chapter_online = vertcat(results{:});
writetable(chapter_online,fullfile(online_dir,'all_methods.txt'),'Delimiter','tab');
nosweep_diagnostics = array2table(nosweep_rows(1:nosweep_row_count,:), ...
    'VariableNames',{'sample','step','rank','evaluated','exact_defect','raw_ellipsoid_bound', ...
    'nosweep_defect_bound','triangle_bound','nosweep_one_step_bound','bound_margin','bound_violated', ...
    'reference_relative_residual','reference_residual_2','reference_converged','reference_sweeps', ...
    'reference_seconds','evaluation_seconds'});
nosweep_diagnostic_costs = table();
if enable_nosweep_diagnostics
    nosweep_diagnostic_costs = table((1:N_test)',nosweep_setup_seconds, ...
        nosweep_reference_seconds,nosweep_evaluation_seconds,nosweep_diagnostic_seconds, ...
        nosweep_reference_sweeps,'VariableNames',{'sample','setup_seconds','reference_seconds', ...
        'evaluation_seconds','total_diagnostic_seconds','reference_sweeps'});
    writetable(nosweep_diagnostics,fullfile(online_dir,'nosweep_bounds.txt'),'Delimiter','tab');
    writetable(nosweep_diagnostic_costs,fullfile(online_dir,'nosweep_diagnostic_costs.txt'),'Delimiter','tab');
    save(fullfile(online_dir,'nosweep_bounds.mat'),'nosweep_diagnostics','nosweep_diagnostic_costs', ...
        'nosweep_defect_bound','nosweep_one_step_bound','enable_nosweep_diagnostics', ...
        'nosweep_reference_tol','nosweep_reference_max_iter');
end

bound_rows=zeros(0,8);
if enable_bound_diagnostics
    for sample=1:N_test
        for step=1:max_iter+1
            if isfinite(residual_history_gmres_tar(sample,step))
                % Candidate x_FOM(previous)+gamma*z gives ||r_GMRES|| <= defect*||r_FOM(previous)||.
                one_step_bound=residual_history_gmres_tar(sample,1);
                defect=NaN;
                if step>1
                    defect=inexactness_gmres_tar(sample,step-1);
                    one_step_bound=defect*fom_residual_gmres_tar(sample,step-1);
                end
                bound_rows(end+1,:)=[sample,step-1,residual_history_gmres_tar(sample,step), ...
                    fom_residual_gmres_tar(sample,step),one_step_bound,defect, ...
                    nosweep_defect_bound(sample,step),nosweep_one_step_bound(sample,step)];
            end
        end
    end
end
bound_table=array2table(bound_rows,'VariableNames',{'sample','step','relative_residual', ...
    'ffom_residual','ffom_one_step_bound','defect','nosweep_defect_bound','nosweep_one_step_bound'});
bound_table.epsilon_m = bound_table.defect;
bound_table.variant = repmat(tar_variant,height(bound_table),1);
if enable_bound_diagnostics
    writetable(bound_table,fullfile(online_dir,'ffom_bounds.txt'),'Delimiter','tab');
    fig=figure('Visible','off'); selected=bound_table.sample==1;
    semilogy(bound_table.step(selected),bound_table.relative_residual(selected),'-o', ...
        bound_table.step(selected),bound_table.ffom_residual(selected),'--s', ...
        bound_table.step(selected),bound_table.ffom_one_step_bound(selected),':d');
    if enable_nosweep_diagnostics
        hold on;
        semilogy(bound_table.step(selected),bound_table.nosweep_one_step_bound(selected),'-.^');
        legend('FGMRES residual','FFOM residual','FFOM one-step bound', ...
            'No-sweep one-step bound','Location','best');
    else
        legend('FGMRES residual','FFOM residual','FFOM one-step bound','Location','best');
    end
    xlabel('Iteration'); ylabel('Relative residual'); grid on;
    if ~isfolder(plot_dir), mkdir(plot_dir); end
    exportgraphics(fig,fullfile(plot_dir,'ffom_bounds.png')); close(fig);
end

% One MAT archive contains the enabled comparisons and diagnostic settings.
save(online_dir+"/online_comparison-"+result_tag+".mat", ...
    'gmres_results','gmres_dsa_results','sidsa_results','methods','online_summary','tar_variant', ...
    'sigma_s_test','sigma_a_test','rho_gmres_tol','max_iter','total_aware_level_rom', ...
    'residual_history_gmres_tar','inexactness_gmres_tar','fom_residual_gmres_tar', ...
    'relative_residual_gmres_dsa','relative_residual_sidsa','bound_table', ...
    'nosweep_diagnostics','nosweep_diagnostic_costs', ...
    'enable_sidsa','enable_gmres_dsa','enable_bound_diagnostics','enable_nosweep_diagnostics');

% The adaptive and fixed workflows both retain the same comparison in their logs.
fprintf('\nOnline comparison (deployment sweeps, iterations and seconds):\n');
disp(online_summary);
if enable_bound_diagnostics
    fprintf('TAR epsilon_m, FFOM residuals and bounds: %s\n',fullfile(online_dir,'ffom_bounds.txt'));
end
if enable_nosweep_diagnostics
    fprintf('No-sweep diagnostics: %s\n',fullfile(online_dir,'nosweep_bounds.txt'));
    fprintf('No-sweep diagnostic costs: %s\n',fullfile(online_dir,'nosweep_diagnostic_costs.txt'));
end
fprintf('Online results: %s\n',online_dir);
