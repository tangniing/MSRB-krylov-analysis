% Compare isotropic diffusion correction-ROM-FCG, GMG-FCG and CG on the same test systems.
% --------------------------- parameter settings ---------------------------
online_config = struct();

online_config.gmg_smoother = 'symmetric-gauss-seidel'; % Or 'weighted-jacobi'.
online_config.gmg_jacobi_weight = 2/3;

online_config.nelems = [50 50 50];
online_config.offline_total_aware_level = 3;
online_config.memory = 1;
online_config.tau_rel = 1e-3;
online_config.tau_rel_growth = 5; % Match the offline per-level relaxation
online_config.fine_preconditioner = 'zero'; % 'weighted-jacobi', 'identity', 'zero' (or 'gmg')
online_config.jacobi_omega = 'auto';
online_config.jacobi_steps = 1;

online_config.rank_selection = 'auto'; % Match the offline selection settings
online_config.rank_criterion = 'rom'; % Match offline ROM-epsilon selection; optional 'fcg'
online_config.update_mode = 'adaptive'; % Match the offline update mode.
online_config.rank_evaluator = 'incremental';

online_config.pod_metric = 'euclidean';

online_config.validation_sample_count = 10;
online_config.validation_strategy = 'representative';
online_config.active_tolerance = 1e-12; % Match the active threshold used by offline training

% Match the all-level adaptive selection used by offline training.
online_config.alpha_svd = 0.1; % Match the alpha_svd used by offline training
online_config.save_solution_fields = false; % Enable only when full field plots are needed.

online_config.ntest = 75;
online_config.test_seed = 10086;
online_config.tol = 1e-10;
online_config.maxit = 1000;
online_config.reference_tol = 1e-13;
online_config.reference_maxit = 5000;

root_dir = fileparts(mfilename('fullpath'));
online_config.basis_dir = fullfile(isotropic_results_dir(),'offline_msrb_fcg_results');
online_config.output_parent = fullfile(isotropic_results_dir(),'online_msrb_fcg_results');
% --------------------------------------------------------------------------

% Apply the single-run workflow settings after the standalone defaults.
if exist('poi_workflow_config','var')
    update_fields = fieldnames(poi_workflow_config);
    for update_index = 1:numel(update_fields)
        online_config.(update_fields{update_index}) = poi_workflow_config.(update_fields{update_index});
    end
end

% An ablation may vary ROM memory while keeping the GMG baseline fixed.
if ~isfield(online_config,'baseline_memory')
    online_config.baseline_memory=online_config.memory;
end
validateattributes(online_config.baseline_memory,{'numeric'}, ...
    {'scalar','real','nonnegative'});
assert(isinf(online_config.baseline_memory) || ...
    online_config.baseline_memory==fix(online_config.baseline_memory));
addpath(fullfile(root_dir,'spatial_discretization'), ...
    fullfile(root_dir,'materials'),fullfile(root_dir,'solvers'));

nelems = online_config.nelems;
output_parent = online_config.output_parent;
if ~isfolder(output_parent), mkdir(output_parent); end
fine_config = isotropic_fine_config(online_config);
rank_config = correction_rank_config(online_config,fine_config);

online_config.model_definition = isotropic_config_model(online_config);
[affine,mesh] = assemble_affine_components(nelems,online_config.model_definition);
[U_basis,A0_basis,A1_basis,basis_files] = ...
    load_projection_bases(online_config.basis_dir,numel(mesh.free),online_config.memory, ...
    online_config.offline_total_aware_level,online_config.tau_rel,fine_config,rank_config, ...
    online_config.model_definition);

Nw = numel(U_basis); ntest = online_config.ntest;
rng(online_config.test_seed,'twister');
parameter_bounds = online_config.model_definition.parameter_bounds;
mu_test = parameter_bounds(:,1)'+rand(ntest,2).*diff(parameter_bounds,1,2)';
test_parameters = [(1:ntest)',mu_test];

result_tag = sprintf('Nw_%d_taurel_%.15g_tmemory_%g%s%s', ...
    Nw,online_config.tau_rel,online_config.memory,rank_config.tag,fine_config.tag);
tagged_file = @(stem) fullfile(output_parent,sprintf('%s_%s.txt',stem,result_tag));

metric_rows = cell(3*ntest,1);
runs = cell(ntest,3);
names = {'Correction-ROM-FCG','GMG-FCG','CG'};
reference_relative_residuals = zeros(ntest,1);
reference_seconds = zeros(ntest,1);
gmg_spd_reports = cell(ntest,1);

if online_config.save_solution_fields
    solutions = zeros(size(mesh.nodes,1),ntest);
    nodal_residuals = zeros(size(mesh.nodes,1),ntest);
end

% Grid geometry is shared by every parameter; report its one-time cost.
geometry_timer = tic;
gmg_geometry = build_isotropic_gmg_geometry(nelems);
gmg_geometry_seconds = toc(geometry_timer);

for sample = 1:ntest
    mu = mu_test(sample,:);

    system_timer = tic;
    A = evaluate_affine_matrix(affine,mu(1));
    b = evaluate_affine_rhs(affine,mu(1),mu(2));
    assembly_seconds = toc(system_timer);

    reference_timer = tic;
    [exact,~,reference_flag] = cg_solve(A,b,online_config.reference_tol, ...
        online_config.reference_maxit,[]);
    reference_relative_residuals(sample) = norm(b-A*exact)/max(norm(b),eps);
    for reference_refinement = 1:2
        if reference_flag==0 && reference_relative_residuals(sample)<=online_config.reference_tol, break; end
        [exact,~,reference_flag] = cg_solve(A,b,online_config.reference_tol/10, ...
            online_config.reference_maxit,exact);
        reference_relative_residuals(sample) = norm(b-A*exact)/max(norm(b),eps);
    end
    reference_seconds(sample) = toc(reference_timer);

    % Use the same CG convergence policy as the offline reference snapshots.
    if reference_flag~=0 || ~isfinite(reference_relative_residuals(sample)) || ...
            reference_relative_residuals(sample)>online_config.reference_tol
        error('poi:ReferenceNotConverged','Online reference sample %d failed.',sample);
    end

    setup_timer = tic;
    gmg_data = setup_isotropic_gmg(A,nelems,gmg_geometry,online_config);
    gmg_setup_seconds = toc(setup_timer);
    gmg_spd_report = verify_gmg_spd(gmg_data,@(r) apply_isotropic_gmg(r,gmg_data), ...
        online_config.test_seed+sample);
    gmg_spd_report.sample = sample;
    gmg_spd_report.setup_seconds = gmg_setup_seconds;
    gmg_spd_reports{sample} = gmg_spd_report;

    correction = solve_msrb_fcg_gmg(A,b,mu(1),U_basis,A0_basis,A1_basis, ...
        online_config.tol,online_config.maxit,online_config.memory,exact,gmg_data,fine_config);
    gmg = run_gmg_fcg_timed(A,b,online_config.tol,online_config.maxit, ...
        online_config.baseline_memory,gmg_data,exact);

    cg_timer = tic;
    [u,history,flag,energy_history,diagnostic_seconds] = cg_solve(A,b, ...
        online_config.tol,online_config.maxit,[],[],exact);
    cg = struct('solve_time',toc(cg_timer)-diagnostic_seconds,'solution',u, ...
        'flag',flag,'iterations',numel(history)-1,'residual_history',history, ...
        'Ainv_residual_history',energy_history, ...
        'true_relative_residual',norm(b-A*u)/max(norm(b),eps));
    runs(sample,:) = {correction,gmg,cg};

    % The shared hierarchy is needed by the GMG baseline; charge ROM-FCG
    % only when it actually applies GMG (fine correction or fallback).
    correction_setup_seconds = gmg_setup_seconds*(correction.gmg_application_count>0);
    setup_times = [correction_setup_seconds,gmg_setup_seconds,0];
    for method=1:3
        run_data = runs{sample,method};
        metric_rows{3*(sample-1)+method} = struct('sample',sample, ...
            'method',names{method},'iterations',run_data.iterations,'flag',run_data.flag, ...
            'true_relative_residual',run_data.true_relative_residual, ...
            'assembly_seconds',assembly_seconds,'gmg_setup_seconds',setup_times(method), ...
            'solve_seconds',run_data.solve_time, ...
            'total_seconds',assembly_seconds+setup_times(method)+run_data.solve_time);
        fprintf('[%d/%d] %s: it=%d, true residual=%.3e, flag=%d\n', ...
            sample,ntest,names{method},run_data.iterations,run_data.true_relative_residual,run_data.flag);
    end

    if online_config.save_solution_fields
        solutions(mesh.free,sample) = correction.solution;
        solutions(mesh.boundary,sample) = affine.uD_constant+mu(2)*affine.uD_mu2;
        nodal_residuals(mesh.free,sample) = (b-A*correction.solution)/max(norm(b),eps);
    end

    % Preserve histories and scalar diagnostics without storing three large fields per query.
    for method=1:3
        runs{sample,method}=rmfield(runs{sample,method},'solution');
    end
end

fcg_diagnostics=cell(online_config.maxit,ntest);

for sample=1:ntest
    record=runs{sample,1}.fcg_diagnostics;
    fcg_diagnostics(1:numel(record),sample)=record;
end
geometry_diagnostics=fcg_diagnostic_table(fcg_diagnostics);
if ~isempty(geometry_diagnostics)
    writetable(geometry_diagnostics,tagged_file('tar_fcg_gmg_geometry'),'Delimiter','tab');
end
performance = struct2table(vertcat(metric_rows{:}));

% Average over all test samples, using the same timing scope as performance.
average_rows = cell(3,1);
fprintf('\nAverage performance over all %d test samples:\n',ntest);
for method=1:3
    method_performance = performance(strcmp(performance.method,names{method}),:);
    average = struct('method',names{method}, ...
        'iterations',mean(method_performance.iterations), ...
        'true_relative_residual',mean(method_performance.true_relative_residual), ...
        'assembly_seconds',mean(method_performance.assembly_seconds), ...
        'gmg_setup_seconds',mean(method_performance.gmg_setup_seconds), ...
        'solve_seconds',mean(method_performance.solve_seconds), ...
        'total_seconds',mean(method_performance.total_seconds));
    average_rows{method} = average;
    fprintf(['  %s: iterations = %.2f, true residual = %.3e, ' ...
        'solve time = %.6f s, total time = %.6f s ' ...
        '(assembly = %.6f s, GMG setup = %.6f s)\n'], ...
        average.method,average.iterations,average.true_relative_residual, ...
        average.solve_seconds,average.total_seconds, ...
        average.assembly_seconds,average.gmg_setup_seconds);
end
fprintf(['  Total time = assembly + GMG setup + solve; reference solves and ' ...
    'energy diagnostics are excluded. Shared GMG geometry is reported separately.\n']);
fprintf('  Shared GMG geometry: %.6f s (once per run, outside per-query totals).\n\n', ...
    gmg_geometry_seconds);

average_performance = struct2table(vertcat(average_rows{:}));
writetable(performance,tagged_file('performance'),'Delimiter','tab');
writetable(average_performance,tagged_file('average_performance'),'Delimiter','tab');
writematrix(test_parameters,tagged_file('test_parameters'),'Delimiter','tab');
writematrix([nelems,Nw,online_config.tol,online_config.maxit],tagged_file('plot_metadata'),'Delimiter','tab');

if online_config.save_solution_fields
    writematrix(solutions,tagged_file('tar_fcg_gmg_solutions'),'Delimiter','tab');
    writematrix(nodal_residuals,tagged_file('tar_fcg_gmg_nodal_residuals'),'Delimiter','tab');
end

stems = {'tar_fcg_gmg','gmg_fcg','cg'};
for method=1:3
    residual_matrix = NaN(online_config.maxit+1,ntest);
    energy_matrix = NaN(online_config.maxit+1,ntest);

    for sample=1:ntest
        r_history = runs{sample,method}.residual_history;
        a_history = runs{sample,method}.Ainv_residual_history;
        residual_matrix(1:numel(r_history),sample) = r_history;
        energy_matrix(1:numel(a_history),sample) = a_history;
    end
    writematrix(residual_matrix,tagged_file([stems{method} '_residual_history']),'Delimiter','tab');
    writematrix(energy_matrix,tagged_file([stems{method} '_Ainv_residual_history']),'Delimiter','tab');
end

gmg_spd_table = struct2table(vertcat(gmg_spd_reports{:}));
writetable(gmg_spd_table,fullfile(output_parent,'gmg_spd_setup.csv'));
online_result = struct('gmg_spd',gmg_spd_table,'config',online_config,'fine_config',fine_config, ...
    'rank_config',rank_config, ...
    'test_parameters',test_parameters,'performance',performance, ...
    'average_performance',average_performance,'runs',{runs}, ...
    'geometry_diagnostics',geometry_diagnostics, ...
    'basis_files',{basis_files}, ...
    'timing_definition_version','selectable-gmg-protocol-v5', ...
    'gmg_geometry_seconds',gmg_geometry_seconds, ...
    'gmg_geometry_timing_scope','Once per run; excluded from per-query totals.', ...
    'reference_relative_residuals',reference_relative_residuals,'reference_seconds',reference_seconds);

% Export energy-bound and orthogonalization data without mixing 2-norm factors.
% E_m = ||r_m||_{A^{-1}} / ||r_0||_{A^{-1}} is evaluated using the reference solution.
% One-step bound: epsilon_m * E_{m-1}. Cumulative bound: E_0 * prod(epsilon_1:m).
% FCG minimizes along d=w-P_D*w. Since e is A-orthogonal to the retained D,
% ||e-alpha*d||_A <= ||e-w||_A for either a ROM or a GMG action w.
% The Galerkin angle identity is recorded only for pure-ROM steps.
energy_rows = zeros(sum(cellfun(@(data) data.iterations,runs(:,1))),12);
energy_count = 0;

for sample = 1:ntest
    measured = runs{sample,1}.Ainv_residual_history;
    records = runs{sample,1}.fcg_diagnostics;
    step_inexactness = runs{sample,1}.inexactness;
    cumulative_bound = measured(1);
    for step = 1:numel(measured)-1
        epsilon = step_inexactness(step);
        assert(isfinite(epsilon) && epsilon>=0, ...
            'Missing correction defect for sample %d, step %d.',sample,step);
        cumulative_bound = cumulative_bound*epsilon;
        has_geometry = step<=numel(records) && ~isempty(records{step});
        is_rom_step = runs{sample,1}.rom_step_history(step);
        energy_count = energy_count+1;
        energy_rows(energy_count,:) = [sample,step,measured(step+1), ...
            epsilon*measured(step),cumulative_bound,NaN,measured(step+1)/measured(step), ...
            NaN,NaN,NaN,epsilon,is_rom_step];
        if has_geometry
            record = records{step};
            energy_rows(energy_count,[6 8 9 10]) = [sqrt(max(record.cos2_theta,0)), ...
                record.identity_defect,sqrt(max(record.rho_squared_identity,0))*measured(step), ...
                record.geometry_violation];
        end
    end
end

energy_table = array2table(energy_rows(1:energy_count,:),'VariableNames', ...
    {'sample','step','relative_energy_error','one_step_energy_bound', ...
    'cumulative_energy_bound','cos_theta','actual_contraction','identity_defect', ...
    'geometry_prediction','geometry_violation','epsilon','is_rom_step'});
writetable(energy_table,fullfile(output_parent,'energy_bounds.txt'),'Delimiter','tab');
online_result.energy_bounds = energy_table;
online_result.energy_bound_scope = 'all-completed-fcg-steps';
online_result.energy_norm_description = ...
    'Relative A-inverse residual norm, evaluated as reference-based A-energy error.';
save(fullfile(output_parent,['online_summary_' result_tag '.mat']),'online_result','-v7.3');
fprintf('Results saved in %s\n',output_parent);
