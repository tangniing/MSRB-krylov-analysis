% Train correction-ROM bases. Edit setup_isotropic_fcg.m or set poi_workflow_config before running.
% Use the comparison defaults even when this stage runs alone.
if exist('poi_workflow_config','var')
    offline_config = setup_isotropic_fcg(poi_workflow_config);
else
    offline_config = setup_isotropic_fcg();
end
root_dir = fileparts(mfilename('fullpath'));
if ~isfield(offline_config,'output_dir')
    offline_config.output_dir = fullfile(isotropic_results_dir(),'offline-results');
end

result = struct();

% Train correction spaces; pure ROM defaults to ROM-epsilon selection.
if isfield(offline_config,'eps_r') || isfield(offline_config,'adaptive_target_residual')
    error('poi:RetiredTolerance','Use tau_rel for direct energy-contraction rank selection.');
end

addpath(fullfile(root_dir,'spatial_discretization'), ...
    fullfile(root_dir,'materials'),fullfile(root_dir,'solvers'));
fine_config = isotropic_fine_config(offline_config);
rank_config = correction_rank_config(offline_config,fine_config);
svd_config = isotropic_svd_config(offline_config);
internal_selection = strcmp(rank_config.mode,'internal-galerkin');
fcg_selection = internal_selection && strcmp(rank_config.criterion,'fcg');

nelems = offline_config.nelems;
total_aware_level = offline_config.total_aware_level;
memory = offline_config.memory;
fcg_batch_size = offline_config.fcg_batch_size;
validateattributes(fcg_batch_size,{'numeric'},{'scalar','integer','positive','finite'});
tau_rel = offline_config.tau_rel;
validateattributes(tau_rel,{'numeric'},{'scalar','real','finite','positive','<',1});
tau_rel_schedule = isotropic_tau_schedule(tau_rel,rank_config.tau_rel_growth,total_aware_level);
offline_config.tau_rel_schedule = tau_rel_schedule;
validateattributes(total_aware_level,{'numeric'},{'scalar','integer','positive'});
assert(isscalar(memory) && memory >= 0 && (isinf(memory) || memory == floor(memory)), ...
    'memory must be a nonnegative integer or Inf.');

snapshot_dir = offline_config.snapshot_dir;
output_dir = offline_config.output_dir;
if ~isfolder(output_dir), mkdir(output_dir); end
configuration_tag = sprintf('Nw_%d_taurel_%.15g_tmemory_%g%s%s', ...
    total_aware_level,tau_rel,memory,rank_config.tag,fine_config.tag);

model_definition = isotropic_config_model(offline_config);
offline_config.model_definition = model_definition;
[affine,mesh] = assemble_affine_components(nelems,model_definition);
[error_current,parameters] = load_isotropic_snapshots(root_dir,snapshot_dir,mesh,model_definition);
ntrain = size(parameters,1); nfree = numel(mesh.free);
validation_sample_count = ntrain;
validation_sample_indices = 1:ntrain;
mu1 = parameters(:,2); mu2 = parameters(:,3);
affine_theta = isotropic_affine_weights(mu1);

r_current = evaluate_affine_rhs(affine,mu1,mu2);
b_norms = max(vecnorm(r_current),eps);
affine_components = {affine.A0,affine.A1};
previous_contraction = [];
contraction_energy = NaN(1,ntrain);
% Each sample's A is fixed across levels. Retain only directions used later.
cache_history_products = offline_config.cache_history_products;
history_capacity = max(1,min(total_aware_level-1,memory));
d_history = cell(history_capacity,1);
Ad_history = cell(history_capacity,1);
curvature_history = zeros(history_capacity,ntrain);
history_reuse_counts = zeros(total_aware_level,1);

ranks = zeros(total_aware_level,1);
full_ranks = zeros(total_aware_level,1);
equivalent_pod_tolerances = zeros(total_aware_level,1);
fine_correction_times = zeros(total_aware_level,1);
svd_times = zeros(total_aware_level,1);
rank_selection_times = zeros(total_aware_level,1);
rank_selection_wall_times = zeros(total_aware_level,1);
fcg_step_times = zeros(total_aware_level,1);
fcg_projection_times = zeros(total_aware_level,1);
fcg_reduced_solve_times = zeros(total_aware_level,1);
fcg_reconstruction_times = zeros(total_aware_level,1);
if ~internal_selection
    fcg_projection_times(:)=NaN; fcg_reduced_solve_times(:)=NaN; fcg_reconstruction_times(:)=NaN;
end
level_times = zeros(total_aware_level,1);

inexactness = zeros(total_aware_level,1);
selection_metrics = NaN(total_aware_level,1);
max_fcg_contractions = NaN(total_aware_level,1);
fcg_diagnostics = cell(total_aware_level,ntrain);
geometry_times = zeros(total_aware_level,1);
rank_history_times = zeros(total_aware_level,1);
target_met = NaN(total_aware_level,1); % NaN means the energy target was not checked.
target_checked = true(total_aware_level,1);
fixed_pod_tolerances = NaN(total_aware_level,1);
operator_build_times = zeros(total_aware_level,1);
operator_affine_times = zeros(total_aware_level,1);

evaluation_counts = zeros(total_aware_level,1);
active_counts = zeros(total_aware_level,1);
computed_ranks = zeros(total_aware_level,1);
cache_reuse_counts = zeros(total_aware_level,1);
rank_projection_times = NaN(total_aware_level,1);
rank_residual_projection_times = NaN(total_aware_level,1);
rank_factor_times = NaN(total_aware_level,1);
rank_verification_times = NaN(total_aware_level,1);
rank_direct_energy_times = zeros(total_aware_level,1);
rank_expanded_energy_times = zeros(total_aware_level,1);

pod_expansion_tolerances = NaN(total_aware_level,1);
tolerance_stage_counts = zeros(total_aware_level,1);
skipped_tolerance_steps = zeros(total_aware_level,1);
correction_norms = zeros(ntrain,total_aware_level);
generated_basis_files = cell(total_aware_level,1);
rank_diagnostics = cell(total_aware_level,1);
rank_benchmark = zeros(0,9);
benchmark_times = zeros(total_aware_level,1);

fprintf('Rank selection: %s, tau_rel=%g\n',rank_config.mode,tau_rel);

% A sample retired for convergence or zero correction cannot re-enter.
active_samples = true(1,ntrain);
completed_aware_levels = 0;
for aware_level = 1:total_aware_level
    level_timer = tic;
    level_tau_rel = tau_rel_schedule(aware_level);
    fprintf('Level %d: tau_rel target = %.6g\n',aware_level,level_tau_rel);
    prescribed_selection = internal_selection && ...
        (~strcmp(rank_config.update_mode,'adaptive') || ...
        (aware_level==1 && isfield(rank_config,'first_level_pod_tolerance')));

    if internal_selection
        active_samples = active_samples & (vecnorm(r_current)./b_norms > rank_config.active_tolerance);
        if ~any(active_samples)
            fprintf('Training stopped after %d levels: no active samples remain.\n',completed_aware_levels);
            break;
        end
        if prescribed_selection
            validation_sample_indices = zeros(1,0);
        else
            validation_sample_indices = correction_evaluation_indices( ...
                parameters(:,2:end),rank_config.sample_count,rank_config.strategy, ...
                active_samples,previous_contraction);
        end
    end

    geometry_timer = tic;

    % Fixed ranks have no validation set; sample only for diagnostics in that case.
    diagnostic_lookup = false(1,ntrain);
    if internal_selection
        if prescribed_selection
            diagnostic_indices = correction_evaluation_indices( ...
                parameters(:,2:end),rank_config.sample_count,rank_config.strategy, ...
                active_samples,previous_contraction);
        else
            diagnostic_indices = validation_sample_indices;
        end
        diagnostic_lookup(diagnostic_indices) = true;
    end
    geometry_times(aware_level) = toc(geometry_timer);

    validation_sample_count = numel(validation_sample_indices);
    evaluation_counts(aware_level) = validation_sample_count;
    active_counts(aware_level) = nnz(active_samples);
    evaluation_lookup = zeros(1,ntrain);
    evaluation_lookup(validation_sample_indices) = 1:validation_sample_count;
    fprintf('Level %d: active=%d/%d, evaluation samples=%s\n', ...
        aware_level,nnz(active_samples),ntrain,mat2str(validation_sample_indices));

    fine_timer = tic;

    % Pure Galerkin needs no fine-action matrix; retain other fine options.
    if strcmp(fine_config.kind,'identity')
        fine_actions = r_current;
    elseif strcmp(fine_config.kind,'zero')
        if internal_selection, fine_actions=[];
        else, fine_actions=zeros(size(r_current),'like',r_current); end
    else
        fine_actions = zeros(nfree,ntrain);

        for j = 1:ntrain
            A = affine.A0+affine_theta(j,2)*affine.A1;
            fine_data = setup_isotropic_fine(A,fine_config,nelems);
            fine_actions(:,j) = apply_isotropic_fine(A,r_current(:,j),fine_data);
        end
        clear A fine_data
    end
    fine_correction_times(aware_level) = toc(fine_timer);

    % Grow randomized spaces until both the ROM target and POD tail pass.
    % Every attempted SVD, projection and selection remains in the cost totals.
    pod_target_rank=0;
    if strcmp(svd_config.method,'randomized'), pod_target_rank=svd_config.rank; end
    pod_attempt_sizes=zeros(1,0);
    pod_attempt_costs=zeros(1,12);
    level_error_energies=[]; % Shared by sketches of the same level and validation set.

    while true
        rank_direct_energy_times(aware_level)=0;
        rank_expanded_energy_times(aware_level)=0;

        svd_timer = tic;
        benchmark_times(aware_level)=0;
        if internal_selection
            S = error_current;
            S(:,~active_samples) = 0;
        else
            S = error_current-fine_actions;
        end
        cnorm = vecnorm(S);
        assert(all(isfinite(cnorm)),'Nonfinite correction snapshot.');
        correction_norms(:,aware_level) = cnorm';

        S = S./max(cnorm,1e-15);
        [Ufull,Sigma,pod_info] = isotropic_pod_svd(S,svd_config,aware_level,pod_target_rank);
        pod_size_limit = min(size(S));
        sigma = diag(Sigma);

        % MATLAB-style numerical rank: discard modes at the roundoff scale.
        svd_mode_count = numel(sigma);
        svd_zero_tolerance = 0;
        if ~isempty(sigma)
            svd_zero_tolerance = max(size(S))*eps(sigma(1));
        end
        full_rank = nnz(sigma > svd_zero_tolerance);
        Ufull = Ufull(:,1:full_rank);
        clear S Sigma
        svd_times(aware_level) = toc(svd_timer);
        full_ranks(aware_level) = full_rank;

        selection_timer = tic;
        selection_cache = struct('L',{{}},'y',{{}});
        if prescribed_selection
            % Fix the POD tolerance once: no validation, tightening or refinement.
            level_pod_tolerance = rank_config.first_level_pod_tolerance;
            if isfield(rank_config,'pod_tolerances')
                level_pod_tolerance = rank_config.pod_tolerances(aware_level);
            end
            rank_i = pod_rank_from_tolerance(sigma,full_rank,level_pod_tolerance);
            U_current = Ufull(:,1:rank_i);

            operator_timer = tic;
            reduced_components = cell(numel(affine_components),1);
            for component = 1:numel(affine_components)
                reduced_components{component} = U_current'*(affine_components{component}*U_current);
            end
            operator_affine_times(aware_level) = toc(operator_timer);
            fixed_pod_tolerances(aware_level) = level_pod_tolerance;
            target_checked(aware_level) = false;
            target_met(aware_level) = NaN;
            inexactness(aware_level) = NaN;
            computed_ranks(aware_level) = rank_i;
            rank_projection_times(aware_level) = 0;
            rank_residual_projection_times(aware_level) = 0;
            rank_factor_times(aware_level) = 0;
            rank_verification_times(aware_level) = 0;

            rank_selection = struct('evaluation_scope','fixed-pod', ...
                'evaluation_indices',zeros(1,0),'active_indices',find(active_samples), ...
                'active_tolerance',rank_config.active_tolerance, ...
                'training_sample_count',ntrain,'selected_rank',rank_i,'computed_rank',rank_i, ...
                'full_rank',full_rank,'tau_rel',level_tau_rel, ...
                'fixed_pod_tolerance',level_pod_tolerance, ...
                'target_checked',false,'target_met',NaN,'max_inexactness',NaN, ...
                'fallback_used',false,'sample_target_met',false(1,0), ...
                'candidate_ranks',zeros(1,0),'pod_tolerances',zeros(1,0), ...
                'tolerance_steps',zeros(1,0),'skipped_tolerance_steps',0);
        elseif internal_selection
            if fcg_selection
                validation_history = fcg_validation_history(d_history,aware_level,memory, ...
                    validation_sample_indices,nfree);
                validation_Ad = {};
                if cache_history_products
                    validation_Ad = fcg_validation_history(Ad_history,aware_level,memory, ...
                        validation_sample_indices,nfree);
                end
                [rank_i,reduced_components,rank_selection,selection_cache] = select_fcg_rank( ...
                    Ufull,affine_components,affine_theta,r_current,error_current, ...
                    validation_sample_indices,level_tau_rel,sigma, ...
                    rank_config.eps_svd_initial,rank_config.alpha_svd,validation_history,validation_Ad);
                selection_metrics(aware_level) = rank_selection.max_fcg_contraction;
                max_fcg_contractions(aware_level) = rank_selection.max_fcg_contraction;
                rank_history_times(aware_level) = rank_selection.history_seconds;
                clear validation_history validation_Ad
            else
                [rank_i,reduced_components,rank_selection,selection_cache] = select_galerkin_rank( ...
                    Ufull,affine_components,affine_theta,r_current,error_current, ...
                    validation_sample_indices,level_tau_rel,sigma, ...
                    rank_config.eps_svd_initial,rank_config.alpha_svd,rank_config.rank_evaluator, ...
                    pod_info.discarded_tail_norm,level_error_energies);

                % Benchmark on exactly the same snapshots, residuals and POD ordering.
                if offline_config.compare_rank_evaluators && strcmp(rank_config.rank_evaluator,'incremental')
                    incremental_seconds = toc(selection_timer);

                    benchmark_timer = tic;
                    [naive_rank,~,naive_diagnostic] = select_galerkin_rank( ...
                        Ufull,affine_components,affine_theta,r_current,error_current, ...
                        validation_sample_indices,level_tau_rel,sigma, ...
                        rank_config.eps_svd_initial,rank_config.alpha_svd,'naive', ...
                        pod_info.discarded_tail_norm,level_error_energies);
                    naive_seconds = toc(benchmark_timer);
                    same_candidates = isequal(rank_selection.candidate_ranks,naive_diagnostic.candidate_ranks);
                    same_rank = rank_i==naive_rank;
                    rank_benchmark(end+1,:) = [aware_level,rank_i,naive_rank, ...
                        numel(rank_selection.candidate_ranks),incremental_seconds,naive_seconds, ...
                        naive_seconds/max(incremental_seconds,realmin),same_candidates,same_rank];
                    if ~same_candidates || ~same_rank
                        warning('chapter5:RankBenchmarkMismatch', ...
                            'Level %d: numerical candidate decisions differ; do not attribute timing to reuse alone.',aware_level);
                    end
                    clear naive_diagnostic
                    benchmark_times(aware_level) = toc(benchmark_timer);
                end
                rank_selection.criterion = 'rom';
                level_error_energies = rank_selection.error_energies;

                selection_metrics(aware_level) = rank_selection.max_inexactness;
            end
            U_current = Ufull(:,1:rank_i);
            inexactness(aware_level) = rank_selection.max_inexactness;
            target_met(aware_level) = rank_selection.target_met;
            computed_ranks(aware_level) = rank_selection.computed_rank;
            operator_affine_times(aware_level) = rank_selection.operator_build_seconds;
            rank_projection_times(aware_level) = rank_selection.projection_seconds;
            rank_residual_projection_times(aware_level) = rank_selection.residual_projection_seconds;
            rank_factor_times(aware_level) = rank_selection.factor_seconds;
            rank_verification_times(aware_level) = rank_selection.verification_seconds;
            if isfield(rank_selection,'direct_energy_seconds')
                rank_direct_energy_times(aware_level) = rank_selection.direct_energy_seconds;
            end
            if isfield(rank_selection,'expanded_energy_seconds')
                rank_expanded_energy_times(aware_level) = rank_selection.expanded_energy_seconds;
            end
            pod_expansion_tolerances(aware_level) = rank_selection.expansion_pod_tolerance;
            tolerance_stage_counts(aware_level) = numel(rank_selection.candidate_ranks);
            skipped_tolerance_steps(aware_level) = rank_selection.skipped_tolerance_steps;
            rank_selection.active_indices = find(active_samples);
            rank_selection.active_tolerance = rank_config.active_tolerance;
            rank_selection.validation_strategy = rank_config.strategy;

            if ~target_met(aware_level) && ~strcmp(pod_info.actual_method,'randomized')
                warning('poi:RankTargetUnmet', ...
                    'Level %d: retaining full numerical rank %d; internal target missed (max %.6e).', ...
                    aware_level,full_rank,selection_metrics(aware_level));
            end
        else
            % Project each affine component once, then assemble a small Gram matrix
            % per sample; avoid ntrain full-dimensional A*U products.
            operator_timer = tic;
            full_G0 = Ufull'*(affine.A0*Ufull);
            full_G1 = Ufull'*(affine.A1*Ufull);
            operator_affine_times(aware_level) = toc(operator_timer);
            tail_energies = zeros(full_rank+1,validation_sample_count);
            error_energies = zeros(1,validation_sample_count);
            sample_min_ranks = zeros(1,validation_sample_count);
            sample_target_met = true(1,validation_sample_count);
            for v = 1:validation_sample_count
                j = validation_sample_indices(v);
                A = affine.A0+affine_theta(j,2)*affine.A1;
                e = error_current(:,j); % Before the fine correction!
                d = e-fine_actions(:,j);
                [tail_energies(:,v),error_energies(v)] = ...
                    correction_cholesky_tails(A,Ufull,d,e, ...
                        full_G0+affine_theta(j,2)*full_G1);
                first_pass = find(tail_energies(:,v) <= level_tau_rel^2*error_energies(v),1);
                if isempty(first_pass)
                    % Keep every numerically nonzero mode and advance the trajectory.
                    sample_min_ranks(v) = full_rank;
                    sample_target_met(v) = false;
                else
                    sample_min_ranks(v) = first_pass-1;
                end
            end
            rank_i = max(sample_min_ranks);
            U_current = Ufull(:,1:rank_i);
            selected_energies = tail_energies(rank_i+1,:);
            relative_squared = zeros(size(error_energies));
            active = error_energies > 0;
            relative_squared(active) = selected_energies(active)./error_energies(active);
            relative_squared(~active & selected_energies > 0) = Inf;
            inexactness(aware_level) = sqrt(max(relative_squared));
            target_met(aware_level) = all(sample_target_met);

            if ~target_met(aware_level) && ~strcmp(pod_info.actual_method,'randomized')
                warning('poi:RankTargetUnmet', ...
                    ['Level %d: keeping full numerical rank %d and continuing; ' ...
                     '%d/%d samples miss tau_rel=%g (max inexactness=%.6e).'], ...
                    aware_level,full_rank,nnz(~sample_target_met), ...
                    validation_sample_count,level_tau_rel,inexactness(aware_level));
            end
            computed_ranks(aware_level) = full_rank;
            selection_metrics(aware_level) = inexactness(aware_level);
        end

        % Evaluation excludes operator construction, although both share a selector.
        rank_selection_wall_times(aware_level) = toc(selection_timer)-benchmark_times(aware_level);
        if prescribed_selection
            rank_selection_times(aware_level) = 0;
        else
            rank_selection_times(aware_level) = ...
                rank_selection_wall_times(aware_level)-operator_affine_times(aware_level);
        end
        pod_attempt_sizes(end+1)=size(Ufull,2);
        pod_attempt_costs=pod_attempt_costs+[svd_times(aware_level), ...
            rank_selection_times(aware_level),rank_selection_wall_times(aware_level), ...
            operator_affine_times(aware_level),rank_projection_times(aware_level), ...
            rank_residual_projection_times(aware_level),rank_factor_times(aware_level), ...
            rank_verification_times(aware_level),benchmark_times(aware_level), ...
            rank_history_times(aware_level),rank_direct_energy_times(aware_level), ...
            rank_expanded_energy_times(aware_level)];
        pod_relative_tail=hypot(norm(sigma(rank_i+1:end)),pod_info.discarded_tail_norm) / ...
            max(hypot(norm(sigma),pod_info.discarded_tail_norm),realmin);
        pod_needs_expansion=strcmp(pod_info.actual_method,'randomized') && ...
            (~target_met(aware_level) || (rank_i>0 && ...
            pod_relative_tail>rank_selection.expansion_pod_tolerance*(1+1e-12)));
        if ~pod_needs_expansion, break; end
        fprintf('Level %d: randomized space %d insufficient; expanding before acceptance.\n', ...
            aware_level,pod_info.sketch_size);
        pod_target_rank=min(pod_size_limit,max(2*pod_target_rank,pod_info.sketch_size+1));
    end

    svd_times(aware_level)=pod_attempt_costs(1);
    rank_selection_times(aware_level)=pod_attempt_costs(2);
    rank_selection_wall_times(aware_level)=pod_attempt_costs(3);
    operator_affine_times(aware_level)=pod_attempt_costs(4);
    rank_projection_times(aware_level)=pod_attempt_costs(5);
    rank_residual_projection_times(aware_level)=pod_attempt_costs(6);
    rank_factor_times(aware_level)=pod_attempt_costs(7);
    rank_verification_times(aware_level)=pod_attempt_costs(8);
    benchmark_times(aware_level)=pod_attempt_costs(9);
    rank_history_times(aware_level)=pod_attempt_costs(10);
    rank_direct_energy_times(aware_level)=pod_attempt_costs(11);
    rank_expanded_energy_times(aware_level)=pod_attempt_costs(12);
    pod_info.attempt_sizes=pod_attempt_sizes;
    ranks(aware_level) = rank_i;

    % Equivalent relative Frobenius POD tail of the normalized snapshots.
    % This is diagnostic only; the Cholesky energy criterion chooses the rank.
    if hypot(norm(sigma),pod_info.discarded_tail_norm) == 0
        equivalent_pod_tolerance = 0;
    else
        equivalent_pod_tolerance = hypot(norm(sigma(rank_i+1:end)),pod_info.discarded_tail_norm) / ...
            hypot(norm(sigma),pod_info.discarded_tail_norm);
    end
    equivalent_pod_tolerances(aware_level) = equivalent_pod_tolerance;

    if ~internal_selection
        rank_selection = struct('tail_energies',tail_energies, ...
            'error_energies',error_energies,'sample_min_ranks',sample_min_ranks, ...
            'evaluation_indices',validation_sample_indices,'selected_rank',rank_i, ...
            'evaluation_scope','all-training','training_sample_count',ntrain, ...
            'tau_rel',level_tau_rel,'full_rank',full_rank, ...
            'svd_mode_count',svd_mode_count,'svd_zero_tolerance',svd_zero_tolerance, ...
            'sample_target_met',sample_target_met,'target_met',target_met(aware_level), ...
            'fallback_used',~target_met(aware_level), ...
            'singular_values',sigma,'equivalent_pod_tolerance',equivalent_pod_tolerance);
    end

    rank_selection.svd = pod_info;
    rank_selection.update_mode = rank_config.update_mode;
    rank_selection.tau_rel = level_tau_rel;
    rank_selection.tau_rel_initial = tau_rel;
    rank_selection.tau_rel_growth = rank_config.tau_rel_growth;
    rank_selection.target_checked = target_checked(aware_level);
    rank_selection.svd_mode_count = svd_mode_count;
    rank_selection.svd_zero_tolerance = svd_zero_tolerance;
    rank_selection.singular_values = sigma;
    rank_selection.equivalent_pod_tolerance = equivalent_pod_tolerance;
    clear Ufull A e d

    if internal_selection
        reduced_A0 = reduced_components{1};
        reduced_A1 = reduced_components{2};
    else
        reduced_A0 = full_G0(1:rank_i,1:rank_i);
        reduced_A1 = full_G1(1:rank_i,1:rank_i);
    end
    operator_build_times(aware_level) = operator_affine_times(aware_level);
    rank_selection.operator_build_seconds = operator_affine_times(aware_level);
    rank_selection.operator_total_seconds = operator_build_times(aware_level);
    rank_selection.evaluation_seconds = rank_selection_times(aware_level);
    rank_selection.selection_wall_seconds = rank_selection_wall_times(aware_level);
    rank_selection.timing_definition_version = 'active-operators-v2';
    rank_diagnostics{aware_level} = rank_selection;

    snapshot_kind = 'post-fine-error'; fine_preconditioner = fine_config.version;
    rank_selection_method = rank_config.version;
    basis_file = fullfile(output_dir,sprintf('basis_U_%03d_%s.mat', ...
        aware_level,configuration_tag));
    save(basis_file,'U_current','reduced_A0','reduced_A1','model_definition', ...
        'snapshot_kind','fine_preconditioner','fine_config','rank_selection_method', ...
        'rank_selection','rank_config','tau_rel','level_tau_rel','aware_level','nelems', ...
        'equivalent_pod_tolerance','-v7.3');
    generated_basis_files{aware_level} = basis_file;

    geometry_before_step = geometry_times(aware_level);

    step_timer = tic;

    % Only the slowest-sample strategy consumes next-step energy contractions.
    track_contraction = internal_selection && strcmp(rank_config.strategy,'slowest') ...
        && aware_level < total_aware_level;
    if track_contraction, next_contraction = -Inf(1,ntrain); end
    slot = mod(aware_level-1,history_capacity)+1;
    retain_step = memory>0 && aware_level<total_aware_level;
    if retain_step && isempty(d_history{slot})
        d_history{slot} = zeros(nfree,ntrain);
        if cache_history_products, Ad_history{slot} = zeros(nfree,ntrain); end
    end
    if retain_step && any(~active_samples)
        d_history{slot}(:,~active_samples) = 0;
        curvature_history(slot,~active_samples) = 0;
        if cache_history_products, Ad_history{slot}(:,~active_samples) = 0; end
    end
    for batch_start = 1:fcg_batch_size:ntrain
        batch_indices = batch_start:min(batch_start+fcg_batch_size-1,ntrain);
        if internal_selection
            batch_indices = batch_indices(active_samples(batch_indices));
            if isempty(batch_indices), continue; end
            [W_batch,reused,batch_timing] = correction_rom_batch( ...
                U_current,r_current,batch_indices,reduced_components, ...
                affine_theta,evaluation_lookup,selection_cache);
            cache_reuse_counts(aware_level) = cache_reuse_counts(aware_level)+reused;
            fcg_projection_times(aware_level) = fcg_projection_times(aware_level)+batch_timing.projection_seconds;
            fcg_reduced_solve_times(aware_level) = fcg_reduced_solve_times(aware_level)+batch_timing.reduced_solve_seconds;
            fcg_reconstruction_times(aware_level) = fcg_reconstruction_times(aware_level)+batch_timing.reconstruction_seconds;
        end

        for batch_column = 1:numel(batch_indices)
            j = batch_indices(batch_column);
            rj = r_current(:,j);
            A = affine.A0+affine_theta(j,2)*affine.A1;
            if internal_selection
                w = W_batch(:,batch_column);
            else
                reduced_A = reduced_A0+affine_theta(j,2)*reduced_A1;
                w = apply_isotropic_correction(A,rj,fine_actions(:,j),U_current,reduced_A);
            end

            if internal_selection && ~any(w)
                active_samples(j) = false;
                if retain_step
                    d_history{slot}(:,j) = 0;
                    curvature_history(slot,j) = 0;
                    if cache_history_products, Ad_history{slot}(:,j) = 0; end
                end
                if track_contraction, next_contraction(j) = 1; end
                continue;
            end

            d = w;
            if diagnostic_lookup(j)
                geometry_timer = tic;
                diagnostic_D = zeros(nfree,0); diagnostic_AD = zeros(nfree,0);
                geometry_times(aware_level) = geometry_times(aware_level)+toc(geometry_timer);
            end

            % Read the full window before overwriting this sample's oldest slot.
            h = 0;
            for k = max(1,aware_level-memory):aware_level-1
                previous_slot = mod(k-1,history_capacity)+1;
                denominator = curvature_history(previous_slot,j);
                if denominator == 0, continue; end
                previous_d = d_history{previous_slot}(:,j);
                if cache_history_products
                    Ap = Ad_history{previous_slot}(:,j);
                    history_reuse_counts(aware_level) = history_reuse_counts(aware_level)+1;
                elseif fcg_selection && evaluation_lookup(j)>0
                    % The selector filters zero-curvature columns.
                    h = h+1;
                    Ap = selection_cache.AD{evaluation_lookup(j)}(:,h);
                else
                    Ap = A*previous_d;
                end
                d = d-real(w'*Ap)/denominator*previous_d;
                if diagnostic_lookup(j)
                    geometry_timer = tic;
                    diagnostic_D(:,end+1)=previous_d; diagnostic_AD(:,end+1)=Ap;
                    geometry_times(aware_level) = geometry_times(aware_level)+toc(geometry_timer);
                end
            end

            Ad = A*d; curvature = real(d'*Ad);
            bnorm = b_norms(j); % Reuse the unchanged training right-hand-side norm.
            if norm(rj) <= 1e-13*bnorm
                d(:) = 0; Ad(:) = 0; curvature = 0; alpha = 0;
            else
                assert(isfinite(curvature) && curvature > 0,'FCG direction breakdown.');
                alpha = real(d'*rj)/curvature;
            end

            if diagnostic_lookup(j) && alpha~=0
                geometry_timer=tic;
                previous_diagnostic=[];
                if aware_level>1, previous_diagnostic=fcg_diagnostics{aware_level-1,j}; end
                fcg_diagnostics{aware_level,j}=fcg_geometry_diagnostic( ...
                    A,error_current(:,j),w,d,Ad,alpha,diagnostic_D,diagnostic_AD, ...
                    aware_level,previous_diagnostic);
                geometry_times(aware_level)=geometry_times(aware_level)+toc(geometry_timer);
            end

            if retain_step
                d_history{slot}(:,j) = d;
                curvature_history(slot,j) = curvature;
                if cache_history_products, Ad_history{slot}(:,j) = Ad; end
            end
            % The previous post-step energy is this step's initial energy.
            if track_contraction
                old_energy = contraction_energy(j);
                if isnan(old_energy)
                    e_before = error_current(:,j);
                    old_energy = real(e_before'*(A*e_before));
                end
            end
            error_current(:,j) = error_current(:,j)-alpha*d;
            r_current(:,j) = rj-alpha*Ad;
            if track_contraction
                e_after = error_current(:,j);
                new_energy = real(e_after'*(A*e_after));
                contraction_energy(j) = new_energy;
                if old_energy>0 && new_energy>=0
                    next_contraction(j) = sqrt(new_energy/old_energy);
                else
                    next_contraction(j) = Inf;
                end
            end
        end % Samples in this batch; their FCG histories remain independent.
        clear W_batch
    end % Batches

    geometry_timer=tic;
    records=fcg_diagnostics(aware_level,:);
    records=records(~cellfun(@isempty,records));
    if ~isempty(records)
        observed=vertcat(records{:});
        fprintf('  ROM geometry: alpha=[%.6g, %.6g], max cos^2(theta)=%.3e, max identity defect=%.3e.\n', ...
            min([observed.alpha_actual]),max([observed.alpha_actual]), ...
            max([observed.cos2_theta]),max(abs([observed.identity_defect])));
    end
    geometry_times(aware_level)=geometry_times(aware_level)+toc(geometry_timer);
    if track_contraction, previous_contraction = next_contraction; end
    fcg_step_times(aware_level) = toc(step_timer)- ...
        (geometry_times(aware_level)-geometry_before_step);
    clear selection_cache diagnostic_D diagnostic_AD
    level_times(aware_level) = toc(level_timer)-benchmark_times(aware_level)-geometry_times(aware_level);

    if prescribed_selection
        fprintf('Level %d: fixed POD tolerance %.3e, rank %d/%d, energy target not checked, total %.3fs\n', ...
            aware_level,level_pod_tolerance,rank_i,full_rank,level_times(aware_level));
    else
        metric_name='ROM error'; if fcg_selection, metric_name='FCG contraction'; end
        fprintf('Level %d: rank %d/%d, max %s (%s)=%.6e, target_met=%d, total %.3fs\n', ...
            aware_level,rank_i,full_rank,metric_name,rank_selection.evaluation_scope,selection_metrics(aware_level), ...
            target_met(aware_level),level_times(aware_level));
    end
    fprintf('  fine %.3fs, SVD %.3fs, operators %.3fs, evaluation %.3fs, FCG %.3fs; computed rank %d, reused %d validation solves.\n', ...
        fine_correction_times(aware_level),svd_times(aware_level),operator_build_times(aware_level), ...
        rank_selection_times(aware_level),fcg_step_times(aware_level), ...
        computed_ranks(aware_level),cache_reuse_counts(aware_level));
    fprintf('  Operators: within-level affine %.3fs (excluded from evaluation).\n', ...
        operator_affine_times(aware_level));
    if internal_selection
        fprintf('  FCG ROM batch=%d: projection %.3fs, reduced solves %.3fs, reconstruction %.3fs (included in FCG).\n', ...
            fcg_batch_size,fcg_projection_times(aware_level), ...
            fcg_reduced_solve_times(aware_level),fcg_reconstruction_times(aware_level));
    end

    if internal_selection && ~prescribed_selection
        fprintf('  POD tolerance %.3e, %d rank expansions, %g repeated-rank tolerance steps skipped.\n', ...
            pod_expansion_tolerances(aware_level),tolerance_stage_counts(aware_level), ...
            skipped_tolerance_steps(aware_level));
    end
    completed_aware_levels = aware_level;
end

clear d_history Ad_history curvature_history
summary = table((1:total_aware_level)',ranks,full_ranks,inexactness, ...
    fine_correction_times,svd_times,rank_selection_times,fcg_step_times,level_times, ...
    'VariableNames',{'level','rank','full_rank','max_inexactness','fine_seconds', ...
    'svd_seconds','rank_selection_seconds','fcg_seconds','total_seconds'});

summary.tau_rel_target = tau_rel_schedule(:);
summary.max_fcg_contraction = max_fcg_contractions;
summary.max_selection_metric = selection_metrics;
summary.geometry_diagnostic_seconds = geometry_times;
summary.rank_benchmark_seconds = benchmark_times;
summary.rank_history_seconds = rank_history_times;
summary.equivalent_pod_tolerance = equivalent_pod_tolerances;
summary.target_met = target_met;
summary.target_checked = target_checked;
summary.fixed_pod_tolerance = fixed_pod_tolerances;

summary.operator_build_seconds = operator_build_times;
summary.operator_affine_seconds = operator_affine_times;
summary.evaluation_seconds = rank_selection_times;
summary.rank_selection_wall_seconds = rank_selection_wall_times;
summary.evaluation_count = evaluation_counts;
summary.active_count = active_counts;
summary.computed_rank = computed_ranks;
summary.cache_reuse_count = cache_reuse_counts;
summary.history_product_reuse_count = history_reuse_counts;

summary.fcg_projection_seconds = fcg_projection_times;
summary.fcg_reduced_solve_seconds = fcg_reduced_solve_times;
summary.fcg_reconstruction_seconds = fcg_reconstruction_times;

summary.rank_projection_seconds = rank_projection_times;
summary.rank_residual_projection_seconds = rank_residual_projection_times;
summary.rank_factor_seconds = rank_factor_times;
summary.rank_verification_seconds = rank_verification_times;
summary.rank_direct_energy_seconds = rank_direct_energy_times;
summary.rank_expanded_energy_seconds = rank_expanded_energy_times;

summary.expansion_pod_tolerance = pod_expansion_tolerances;
summary.tolerance_stage_count = tolerance_stage_counts;
summary.skipped_tolerance_steps = skipped_tolerance_steps;

% Keep N_w in the configuration tag, but report only trained levels.
trained = 1:completed_aware_levels;
summary = summary(trained,:);
writetable(summary,fullfile(output_dir,['rank_summary_' configuration_tag '.txt']), ...
    'Delimiter','tab');

result = struct('ranks',summary.rank,'full_ranks',summary.full_rank,'inexactness',summary.max_inexactness, ...
    'completed_aware_levels',completed_aware_levels,'tau_rel',tau_rel, ...
    'fine_correction_times',summary.fine_seconds,'summary',summary, ...
    'correction_norms',correction_norms(:,trained));
result.fine_config = fine_config;
result.rank_config = rank_config;
result.config = offline_config;
result.training_sample_count = ntrain;
result.timing_definition_version = 'active-operators-v2';
result.timing_scope = struct( ...
    'evaluation','Selector wall time excluding operator construction and optional benchmarks.', ...
    'operator_build','Within-level projections of the two nonzero affine components; excludes file loading.', ...
    'rank_projection','Legacy diagnostic aggregate of selector operator and residual projection; not additive.', ...
    'total','Independent wall time including other preparation and I/O; excludes optional diagnostics.');
result.target_met = summary.target_met;
result.target_checked = summary.target_checked;
result.equivalent_pod_tolerances = summary.equivalent_pod_tolerance;
result.basis_files = generated_basis_files(trained,:);
result.rank_diagnostics = rank_diagnostics(trained,:);

result.rank_benchmark = array2table(rank_benchmark,'VariableNames', ...
    {'level','incremental_rank','naive_rank','candidate_count','incremental_seconds', ...
    'naive_seconds','speedup','same_candidates','same_rank'});
if ~isempty(result.rank_benchmark)
    writetable(result.rank_benchmark,fullfile(output_dir,'rank_evaluator_comparison.txt'),'Delimiter','tab');
end
result.fcg_diagnostics = fcg_diagnostics(trained,:);

geometry_timer = tic;
result.fcg_diagnostic_table = fcg_diagnostic_table(result.fcg_diagnostics);
result.diagnostic_reporting_seconds = toc(geometry_timer);
if ~isempty(result.fcg_diagnostic_table)
    writetable(result.fcg_diagnostic_table, ...
        fullfile(output_dir,['fcg_geometry_' configuration_tag '.txt']),'Delimiter','tab');
end

save(fullfile(output_dir,['offline_summary_' configuration_tag '.mat']),'result','completed_aware_levels');

offline_result = result;
