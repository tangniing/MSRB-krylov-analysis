% Edit setup_anisotropic_fcg.m or set chapter_config before running.
offline_training_timer = tic;
offline_config = setup_anisotropic_fcg();
offline_config.first_level_pod_tolerance = 1e-3; % Legacy fixed mode only.
root_dir = fileparts(mfilename('fullpath'));
offline_config.output_dir = fullfile(anisotropic_results_dir(),'offline-results');

if exist('chapter_config','var')
    update_fields = fieldnames(chapter_config);
    for update_index = 1:numel(update_fields)
        offline_config.(update_fields{update_index}) = chapter_config.(update_fields{update_index});
    end
end

result = struct();

% Train correction spaces; pure ROM defaults to ROM-epsilon selection.
if isfield(offline_config,'eps_r') || isfield(offline_config,'adaptive_target_residual')
    error('santo:RetiredTolerance','Use tau_rel for direct energy-contraction rank selection.');
end

addpath(fullfile(root_dir,'spatial_discretization'), ...
    fullfile(root_dir,'materials'),fullfile(root_dir,'solvers'));
fine_config = anisotropic_fine_config(offline_config);
rank_config = correction_rank_config(offline_config,fine_config);
internal_selection = strcmp(rank_config.mode,'internal-galerkin');
fcg_selection = internal_selection && strcmp(rank_config.criterion,'fcg');

nelems = offline_config.nelems;
total_aware_level = offline_config.total_aware_level;
memory = offline_config.memory;
fcg_batch_size = offline_config.fcg_batch_size;
validateattributes(fcg_batch_size,{'numeric'},{'scalar','integer','positive','finite'});
tau_rel = offline_config.tau_rel;
validateattributes(tau_rel,{'numeric'},{'scalar','real','finite','positive','<',1});
tau_rel_schedule = tau_rel*rank_config.tau_rel_growth.^(0:total_aware_level-1);
assert(all(isfinite(tau_rel_schedule) & tau_rel_schedule>0 & tau_rel_schedule<1), ...
    'Every relaxed tau_rel target must lie strictly between zero and one.');
validateattributes(total_aware_level,{'numeric'},{'scalar','integer','positive'});
assert(isscalar(memory) && memory >= 0 && (isinf(memory) || memory == floor(memory)), ...
    'memory must be a nonnegative integer or Inf.');

snapshot_dir = offline_config.snapshot_dir;
output_dir = offline_config.output_dir;
if ~isfolder(output_dir), mkdir(output_dir); end
configuration_tag = sprintf('Nw_%d_taurel_%.15g_tmemory_%g%s%s', ...
    total_aware_level,tau_rel,memory,rank_config.tag,fine_config.tag);

[affine,mesh] = assemble_affine_components(nelems);
[error_current,parameters] = load_anisotropic_snapshots(snapshot_dir,mesh);
ntrain = size(parameters,1); nfree = numel(mesh.free);
validation_sample_count = ntrain;
validation_sample_indices = 1:ntrain;

mu_train = parameters(:,2:8);
r_current = zeros(nfree,ntrain);

for j = 1:ntrain
    r_current(:,j) = assemble_anisotropic_load(affine,mu_train(j,:));
end
b_norms = max(vecnorm(r_current),eps);

gmg_cache = [];

gmg_cache_timer = tic;
if strcmp(fine_config.kind,'gmg')
    gmg_cache = build_gmg_affine_cache(affine.A_components,nelems);
end
gmg_cache_seconds = toc(gmg_cache_timer);
affine_components = affine.A_components;
parameter_order = affine.parameter_order;
% No earlier direction may have been evicted when reconstructing from b.
compact_final = offline_config.reuse_final_error && internal_selection && ...
    total_aware_level>=3 && ~offline_config.spill_svd_state;
can_rebuild = compact_final && offline_config.rebuild_final_residual && ...
    offline_config.cache_history_products && memory>=total_aware_level-1;
if can_rebuild
    load_model = struct('load_data',affine.load_data,'mesh',struct('free',mesh.free));
    step_lengths = zeros(total_aware_level-1,ntrain);
end
% The loads have been assembled. Keep only the stiffness blocks and metadata.
clear affine mesh
affine_theta = [mu_train(:,1:3),ones(ntrain,1)];
previous_contraction = [];
contraction_energy = NaN(1,ntrain);
% Each sample's A is fixed across levels. Retain only directions used later.
cache_history_products = offline_config.cache_history_products;
history_capacity = max(1,min(total_aware_level-1,memory));
d_history = cell(history_capacity,1);
Ad_history = cell(history_capacity,1);
curvature_history = zeros(history_capacity,ntrain);
history_reuse_counts = zeros(total_aware_level,1);
saved_error_columns = repmat(ntrain,total_aware_level,1);
residual_rebuild_counts = zeros(total_aware_level,1);
residual_rebuild_times = zeros(total_aware_level,1);

ranks = zeros(total_aware_level,1);
full_ranks = zeros(total_aware_level,1);
equivalent_pod_tolerances = zeros(total_aware_level,1);
fine_correction_times = zeros(total_aware_level,1);
svd_times = zeros(total_aware_level,1);
spill_write_times = zeros(total_aware_level,1);
spill_read_times = zeros(total_aware_level,1);
rank_selection_times = zeros(total_aware_level,1);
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

evaluation_counts = zeros(total_aware_level,1);
active_counts = zeros(total_aware_level,1);
computed_ranks = zeros(total_aware_level,1);
cache_reuse_counts = zeros(total_aware_level,1);
rank_projection_times = NaN(total_aware_level,1);
rank_factor_times = NaN(total_aware_level,1);
rank_verification_times = NaN(total_aware_level,1);
pod_expansion_tolerances = NaN(total_aware_level,1);
tolerance_stage_counts = zeros(total_aware_level,1);
skipped_tolerance_steps = zeros(total_aware_level,1);

correction_norms = zeros(ntrain,total_aware_level);
generated_basis_files = cell(total_aware_level,1);
rank_diagnostics = cell(total_aware_level,1);
rank_benchmark = zeros(0,9);
benchmark_records = cell(total_aware_level,1);
benchmark_times = zeros(total_aware_level,1);

fprintf('Rank selection: %s, tau_rel=%g\n',rank_config.mode,tau_rel);

% A sample retired for convergence or zero correction cannot re-enter.
active_samples = true(1,ntrain);
completed_aware_levels = 0;
for aware_level = 1:total_aware_level
    level_timer = tic;
    level_tau_rel = tau_rel_schedule(aware_level);
    fixed_first_level = internal_selection && (strcmp(rank_config.update_mode,'fixed') || ...
        (aware_level==1 && strcmp(rank_config.first_level_selection,'fixed-pod')));

    if internal_selection
        active_samples = active_samples & (vecnorm(r_current)./b_norms > rank_config.active_tolerance);
        if ~any(active_samples)
            fprintf('Training stopped after %d levels: no active samples remain.\n',completed_aware_levels);
            break;
        end
        if fixed_first_level
            validation_sample_indices = zeros(1,0);
        else
            validation_sample_indices = correction_evaluation_indices( ...
                parameters(:,2:end),rank_config.sample_count,rank_config.strategy, ...
                active_samples,previous_contraction);
        end
    end

    % Diagnostic sampling does not select/validate the fixed first-level rank.
    diagnostic_lookup = false(1,ntrain);
    if internal_selection
        if fixed_first_level
            diagnostic_indices = correction_evaluation_indices( ...
                parameters(:,2:end),rank_config.sample_count,rank_config.strategy, ...
                active_samples,previous_contraction);
        else
            diagnostic_indices = validation_sample_indices;
        end
        diagnostic_lookup(diagnostic_indices) = true;
    end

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
            A = combine_anisotropic_stiffness(affine_components,mu_train(j,:));
            sample_gmg = [];
            if strcmp(fine_config.kind,'gmg')
                sample_gmg = setup_anisotropic_gmg_from_affine_cache(A,gmg_cache,mu_train(j,:),offline_config);
            end
            fine_data = setup_anisotropic_fine(A,fine_config,sample_gmg);
            fine_actions(:,j) = apply_anisotropic_fine(A,r_current(:,j),fine_data);
        end
        clear A fine_data sample_gmg
    end
    fine_correction_times(aware_level) = toc(fine_timer);

    % Only validation/geometry samples still need unnormalized errors on the
    % last level. Retain their original order, including for fixed POD runs.
    compact = compact_final && aware_level==total_aware_level && numel(diagnostic_indices)<ntrain;
    rebuild = compact && can_rebuild;
    if compact
        saved_error_columns(aware_level) = numel(diagnostic_indices);
        saved_column = zeros(1,ntrain);
        saved_column(diagnostic_indices) = 1:numel(diagnostic_indices);
        if rebuild, r_current = r_current(:,diagnostic_indices); end
    end

    % Keep temporary I/O in the level and training totals, outside basis/selection/FCG.
    if offline_config.spill_svd_state
        spill_timer = tic;
        spill_file = [tempname(output_dir) '.mat'];
        spill_cleanup = onCleanup(@() remove_svd_state(spill_file));
        save(spill_file,'r_current','d_history','Ad_history','-v7.3','-nocompression');
        clear r_current d_history Ad_history
        spill_write_times(aware_level) = toc(spill_timer);
        fprintf('  SVD temporary write %.3fs. Starting basis construction.\n',spill_write_times(aware_level));
    end
    svd_timer = tic;
    if internal_selection
        S = error_current;
        if compact
            % Leave S as the sole owner of the full pre-step error matrix.
            error_current = error_current(:,diagnostic_indices);
        end
        if any(~active_samples), S(:,~active_samples) = 0; end
    else
        S = error_current-fine_actions;
    end
    cnorm = vecnorm(S);
    assert(all(isfinite(cnorm)),'Nonfinite correction snapshot.');
    correction_norms(:,aware_level) = cnorm';
    if compact
        for j = reshape(find(active_samples),1,[])
            S(:,j) = S(:,j)./max(cnorm(j),1e-15);
        end
    else
        S = S./max(cnorm,1e-15);
    end

    [Ufull,Sigma,~] = svd(S,'econ');
    sigma = diag(Sigma);

    % MATLAB-style numerical rank: discard modes at the roundoff scale.
    svd_mode_count = numel(sigma);
    svd_zero_tolerance = 0;
    if ~isempty(sigma)
        svd_zero_tolerance = max(size(S))*eps(sigma(1));
    end
    full_rank = nnz(sigma > svd_zero_tolerance);
    clear S Sigma cnorm
    if full_rank < size(Ufull,2)
        Ufull = Ufull(:,1:full_rank);
    end
    svd_times(aware_level) = toc(svd_timer);
    full_ranks(aware_level) = full_rank;
    fprintf('  Level %d basis %.3fs, retained error columns %d/%d.\n', ...
        aware_level,svd_times(aware_level),saved_error_columns(aware_level),ntrain);

    if offline_config.spill_svd_state
        spill_timer = tic;
        % Galerkin selection uses residuals but does not need the FCG history.
        load(spill_file,'r_current');
        if fcg_selection
            load(spill_file,'d_history','Ad_history');
            clear spill_cleanup
        end
        spill_read_times(aware_level) = toc(spill_timer);
    end

    selection_timer = tic;
    selection_cache = struct('L',{{}},'y',{{}}); % First level has no validation cache.
    if fixed_first_level
        % Fix the POD tolerance once: no validation, tightening or refinement.
        level_pod_tolerance=rank_config.first_level_pod_tolerance;
        if strcmp(rank_config.update_mode,'fixed') && isfield(rank_config,'pod_tolerances')
            level_pod_tolerance=rank_config.pod_tolerances(aware_level);
        end

        operator_timer = tic;
        rank_i = pod_rank_from_tolerance(sigma,full_rank,level_pod_tolerance);
        U_current = Ufull(:,1:rank_i);
        clear Ufull
        reduced_components = cell(numel(affine_components),1);
        for component = 1:numel(affine_components)
            reduced_components{component} = U_current'*(affine_components{component}*U_current);
        end
        operator_build_times(aware_level) = toc(operator_timer);
        fixed_pod_tolerances(aware_level) = level_pod_tolerance;
        target_checked(aware_level) = false;
        target_met(aware_level) = NaN;
        inexactness(aware_level) = NaN;
        computed_ranks(aware_level) = rank_i;
        rank_projection_times(aware_level) = 0;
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
        if compact
            % Both selectors and the paired benchmark see identical local columns.
            if rebuild, validation_r = r_current;
            else, validation_r = r_current(:,validation_sample_indices); end
            selector_args = {Ufull,affine_components,affine_theta(validation_sample_indices,:), ...
                validation_r,error_current,1:validation_sample_count,level_tau_rel,sigma, ...
                rank_config.eps_svd_initial,rank_config.alpha_svd};
            clear validation_r
        else
            selector_args = {Ufull,affine_components,affine_theta,r_current,error_current, ...
                validation_sample_indices,level_tau_rel,sigma, ...
                rank_config.eps_svd_initial,rank_config.alpha_svd};
        end
        if fcg_selection
            validation_history = fcg_validation_history(d_history,aware_level,memory, ...
                validation_sample_indices,nfree);
            validation_Ad = {};
            if cache_history_products
                validation_Ad = fcg_validation_history(Ad_history,aware_level,memory, ...
                    validation_sample_indices,nfree);
            end
            [rank_i,reduced_components,rank_selection,selection_cache] = select_fcg_rank( ...
                selector_args{:},validation_history,validation_Ad);
            selection_metrics(aware_level) = rank_selection.max_fcg_contraction;
            max_fcg_contractions(aware_level) = rank_selection.max_fcg_contraction;
            rank_history_times(aware_level) = rank_selection.history_seconds;
            clear validation_history validation_Ad
        else
            [rank_i,reduced_components,rank_selection,selection_cache] = select_galerkin_rank( ...
                selector_args{:},rank_config.rank_evaluator);

            % Benchmark on exactly the same snapshots, residuals and POD ordering.
            if offline_config.compare_rank_evaluators && strcmp(rank_config.rank_evaluator,'incremental')
                benchmark_timer = tic;
                [benchmark_row,benchmark_records{aware_level}] = benchmark_galerkin_evaluators( ...
                    aware_level,offline_config.benchmark_repeats,selector_args,rank_selection);
                rank_benchmark(end+1,:) = benchmark_row;
                benchmark_times(aware_level) = toc(benchmark_timer);
            end
            rank_selection.criterion = 'rom';

            selection_metrics(aware_level) = rank_selection.max_inexactness;
        end
        clear selector_args
        if compact
            rank_selection.evaluation_indices = validation_sample_indices;
            rank_selection.training_sample_count = ntrain;
            selection_cache.indices = validation_sample_indices;
        end
        U_current = Ufull(:,1:rank_i);
        inexactness(aware_level) = rank_selection.max_inexactness;
        target_met(aware_level) = rank_selection.target_met;
        computed_ranks(aware_level) = rank_selection.computed_rank;
        rank_projection_times(aware_level) = rank_selection.projection_seconds;
        if isfield(rank_selection,'operator_build_seconds')
            operator_build_times(aware_level) = rank_selection.operator_build_seconds;
        else
            operator_build_times(aware_level) = rank_selection.projection_seconds;
        end
        rank_factor_times(aware_level) = rank_selection.factor_seconds;
        rank_verification_times(aware_level) = rank_selection.verification_seconds;
        pod_expansion_tolerances(aware_level) = rank_selection.expansion_pod_tolerance;
        tolerance_stage_counts(aware_level) = numel(rank_selection.candidate_ranks);
        skipped_tolerance_steps(aware_level) = rank_selection.skipped_tolerance_steps;
        rank_selection.active_indices = find(active_samples);
        rank_selection.active_tolerance = rank_config.active_tolerance;
        rank_selection.validation_strategy = rank_config.strategy;

        if ~target_met(aware_level)
            warning('santo:RankTargetUnmet', ...
                'Level %d: retaining full numerical rank %d; internal target missed (max %.6e).', ...
                aware_level,full_rank,selection_metrics(aware_level));
        end
    else
        % Project each affine component once, then assemble a small Gram matrix
        % per sample; avoid ntrain full-dimensional A*U products.
        full_G = cell(4,1);
        for component = 1:4
            full_G{component} = Ufull'*(affine_components{component}*Ufull);
        end
        tail_energies = zeros(full_rank+1,validation_sample_count);
        error_energies = zeros(1,validation_sample_count);
        sample_min_ranks = zeros(1,validation_sample_count);
        sample_target_met = true(1,validation_sample_count);
        for v = 1:validation_sample_count
            j = validation_sample_indices(v);
            A = combine_anisotropic_stiffness(affine_components,mu_train(j,:));
            e = error_current(:,j); % Before the fine correction!
            d = e-fine_actions(:,j);
            [tail_energies(:,v),error_energies(v)] = ...
                correction_cholesky_tails(A,Ufull,d,e, ...
                    combine_anisotropic_stiffness(full_G,mu_train(j,:)));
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

        if ~target_met(aware_level)
            warning('santo:RankTargetUnmet', ...
                ['Level %d: keeping full numerical rank %d and continuing; ' ...
                 '%d/%d samples miss tau_rel=%g (max inexactness=%.6e).'], ...
                aware_level,full_rank,nnz(~sample_target_met), ...
                validation_sample_count,level_tau_rel,inexactness(aware_level));
        end
        computed_ranks(aware_level) = full_rank;
        selection_metrics(aware_level) = inexactness(aware_level);
    end

    if fixed_first_level, rank_selection_times(aware_level)=0;
    else, rank_selection_times(aware_level)=toc(selection_timer)-benchmark_times(aware_level)-operator_build_times(aware_level); end
    ranks(aware_level) = rank_i;

    % Equivalent relative Frobenius POD tail of the normalized snapshots.
    % This is diagnostic only; the Cholesky energy criterion chooses the rank.
    if norm(sigma) == 0
        equivalent_pod_tolerance = 0;
    else
        equivalent_pod_tolerance = norm(sigma(rank_i+1:end))/norm(sigma);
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

    rank_selection.update_mode = rank_config.update_mode;
    rank_selection.target_checked = target_checked(aware_level);
    rank_selection.svd_mode_count = svd_mode_count;
    rank_selection.svd_zero_tolerance = svd_zero_tolerance;
    rank_selection.singular_values = sigma;
    rank_selection.equivalent_pod_tolerance = equivalent_pod_tolerance;
    rank_diagnostics{aware_level} = rank_selection;
    clear Ufull A e d

    if internal_selection
        reduced_A_components = reduced_components;
    else
        reduced_A_components = cell(4,1);
        for component = 1:4
            reduced_A_components{component} = full_G{component}(1:rank_i,1:rank_i);
        end
        clear full_G tail_energies error_energies
    end

    model_kind = 'santo-correction-v1';
    snapshot_kind = 'post-fine-error'; fine_preconditioner = fine_config.version;
    rank_selection_method = rank_config.version;
    basis_file = fullfile(output_dir,sprintf('basis_U_%03d_%s.mat', ...
        aware_level,configuration_tag));
    save(basis_file,'U_current','reduced_A_components','model_kind','parameter_order', ...
        'snapshot_kind','fine_preconditioner','fine_config','rank_selection_method', ...
        'rank_selection','rank_config','tau_rel','aware_level','nelems', ...
        'equivalent_pod_tolerance','-v7.3');
    generated_basis_files{aware_level} = basis_file;

    if offline_config.spill_svd_state && ~fcg_selection
        spill_timer = tic;
        load(spill_file,'d_history','Ad_history');
        clear spill_cleanup
        spill_read_times(aware_level) = spill_read_times(aware_level)+toc(spill_timer);
    end
    if offline_config.spill_svd_state
        fprintf('  SVD temporary restore and cleanup %.3fs.\n',spill_read_times(aware_level));
    end
    step_timer = tic;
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
            if rebuild
                rebuild_timer = tic;
                [batch_r,rebuilt] = final_residual_batch(load_model,mu_train,batch_indices, ...
                    Ad_history,step_lengths,r_current,saved_column);
                residual_rebuild_counts(aware_level) = residual_rebuild_counts(aware_level)+rebuilt;
                residual_rebuild_times(aware_level) = residual_rebuild_times(aware_level)+toc(rebuild_timer);
                [W_batch,reused,batch_timing] = correction_rom_batch( ...
                    U_current,batch_r,1:numel(batch_indices),reduced_components, ...
                    affine_theta(batch_indices,:),evaluation_lookup(batch_indices),selection_cache);
            else
                [W_batch,reused,batch_timing] = correction_rom_batch( ...
                    U_current,r_current,batch_indices,reduced_components, ...
                    affine_theta,evaluation_lookup,selection_cache);
            end
            cache_reuse_counts(aware_level) = cache_reuse_counts(aware_level)+reused;
            fcg_projection_times(aware_level) = fcg_projection_times(aware_level)+batch_timing.projection_seconds;
            fcg_reduced_solve_times(aware_level) = fcg_reduced_solve_times(aware_level)+batch_timing.reduced_solve_seconds;
            fcg_reconstruction_times(aware_level) = fcg_reconstruction_times(aware_level)+batch_timing.reconstruction_seconds;
        end

        for batch_column = 1:numel(batch_indices)
            j = batch_indices(batch_column);
            if rebuild, rj = batch_r(:,batch_column);
            else, rj = r_current(:,j); end
            A = combine_anisotropic_stiffness(affine_components,mu_train(j,:));
            if internal_selection
                w = W_batch(:,batch_column);
            else
                reduced_A = combine_anisotropic_stiffness(reduced_A_components,mu_train(j,:));
                w = apply_anisotropic_correction(A,rj,fine_actions(:,j),U_current,reduced_A);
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
            diagnostic_D = zeros(nfree,0); diagnostic_AD = zeros(nfree,0);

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
                    diagnostic_D(:,end+1)=previous_d; diagnostic_AD(:,end+1)=Ap;
                end
            end

            Ad = A*d; curvature = real(d'*Ad);
            bnorm = b_norms(j);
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
                error_column = j;
                if compact, error_column = saved_column(j); end
                fcg_diagnostics{aware_level,j}=fcg_geometry_diagnostic( ...
                    A,error_current(:,error_column),w,d,Ad,alpha,diagnostic_D,diagnostic_AD, ...
                    aware_level,previous_diagnostic);
                geometry_times(aware_level)=geometry_times(aware_level)+toc(geometry_timer);
            end

            if retain_step
                d_history{slot}(:,j) = d;
                curvature_history(slot,j) = curvature;
                if cache_history_products, Ad_history{slot}(:,j) = Ad; end
                if can_rebuild, step_lengths(slot,j) = alpha; end
            end
            % The final direction, step and diagnostics are complete. There is
            % no subsequent training level that consumes the updated columns.
            if compact, continue; end
            % The previous post-step energy is this step's initial energy.
            if track_contraction
                old_energy = contraction_energy(j);
                if isnan(old_energy)
                    old_energy = real(rj'*error_current(:,j));
                end
            end
            error_current(:,j) = error_current(:,j)-alpha*d;
            r_current(:,j) = rj-alpha*Ad;
            if track_contraction
                new_energy = real(r_current(:,j)'*error_current(:,j));
                contraction_energy(j) = new_energy;
                if old_energy>0 && new_energy>=0
                    next_contraction(j) = sqrt(new_energy/old_energy);
                else
                    next_contraction(j) = Inf;
                end
            end
        end % Samples in this batch; their FCG histories remain independent.
        clear W_batch batch_r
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
    fcg_step_times(aware_level) = toc(step_timer)-geometry_times(aware_level);

    % Drop the last sample and level workspaces before the next SVD. The
    % direction and Ad columns needed by the next step are in the history cells.
    clear A rj w d Ad Ap previous_d diagnostic_D diagnostic_AD
    clear U_current selection_cache fine_actions reduced_A_components
    if internal_selection
        clear reduced_components
    else
        clear reduced_A
    end
    level_times(aware_level) = toc(level_timer)-benchmark_times(aware_level)-geometry_times(aware_level);

    if fixed_first_level
        fprintf('Level %d: fixed POD tolerance %.3e, rank %d/%d, energy target not checked, total %.3fs\n', ...
            aware_level,level_pod_tolerance,rank_i,full_rank,level_times(aware_level));
    else
        metric_name='ROM error'; if fcg_selection, metric_name='FCG contraction'; end
        fprintf('Level %d: rank %d/%d, max %s (%s)=%.6e, target_met=%d, total %.3fs\n', ...
            aware_level,rank_i,full_rank,metric_name,rank_selection.evaluation_scope,selection_metrics(aware_level), ...
            target_met(aware_level),level_times(aware_level));
    end
    fprintf('  fine %.3fs, SVD %.3fs, operators %.3fs, selection %.3fs, FCG %.3fs; computed rank %d, reused %d validation solves.\n', ...
        fine_correction_times(aware_level),svd_times(aware_level),operator_build_times(aware_level), ...
        rank_selection_times(aware_level),fcg_step_times(aware_level), ...
        computed_ranks(aware_level),cache_reuse_counts(aware_level));
    if internal_selection
        fprintf('  FCG ROM batch=%d: projection %.3fs, reduced solves %.3fs, reconstruction %.3fs (included in FCG).\n', ...
            fcg_batch_size,fcg_projection_times(aware_level), ...
            fcg_reduced_solve_times(aware_level),fcg_reconstruction_times(aware_level));
        if rebuild
            fprintf('  Rebuilt %d residuals from cached Ad in %.3fs (included in FCG).\n', ...
                residual_rebuild_counts(aware_level),residual_rebuild_times(aware_level));
        end
    end

    if internal_selection && ~fixed_first_level
        fprintf('  POD tolerance %.3e, %d rank expansions, %g repeated-rank tolerance steps skipped.\n', ...
            pod_expansion_tolerances(aware_level),tolerance_stage_counts(aware_level), ...
            skipped_tolerance_steps(aware_level));
    end
    completed_aware_levels = aware_level;
end

clear d_history Ad_history curvature_history
clear error_current r_current affine_components gmg_cache
if can_rebuild, clear load_model step_lengths; end
summary = table((1:total_aware_level)',ranks,full_ranks,inexactness, ...
    fine_correction_times,svd_times,rank_selection_times,fcg_step_times,level_times, ...
    'VariableNames',{'level','rank','full_rank','max_inexactness','fine_seconds', ...
    'svd_seconds','rank_selection_seconds','fcg_seconds','total_seconds'});

summary.tau_rel_target = tau_rel_schedule(:);
summary.evaluation_seconds = rank_selection_times;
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
summary.evaluation_count = evaluation_counts;
summary.active_count = active_counts;
summary.computed_rank = computed_ranks;
summary.cache_reuse_count = cache_reuse_counts;
summary.history_product_reuse_count = history_reuse_counts;
summary.retained_error_columns = saved_error_columns;
summary.residual_rebuild_count = residual_rebuild_counts;
summary.residual_rebuild_seconds = residual_rebuild_times; % Included in fcg_seconds.
summary.spill_write_seconds = spill_write_times;
summary.spill_read_seconds = spill_read_times;

summary.fcg_projection_seconds = fcg_projection_times;
summary.fcg_reduced_solve_seconds = fcg_reduced_solve_times;
summary.fcg_reconstruction_seconds = fcg_reconstruction_times;

summary.rank_projection_seconds = rank_projection_times;
summary.rank_factor_seconds = rank_factor_times;
summary.rank_verification_seconds = rank_verification_times;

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
result.timing_definition_version = 'disjoint-operator-evaluation-v1';
result.target_met = summary.target_met;
result.target_checked = summary.target_checked;
result.parameter_order = parameter_order;
result.gmg_cache_seconds = gmg_cache_seconds;
result.equivalent_pod_tolerances = summary.equivalent_pod_tolerance;
result.basis_files = generated_basis_files(trained,:);
result.rank_diagnostics = rank_diagnostics(trained,:);

result.rank_benchmark = array2table(rank_benchmark,'VariableNames', ...
    {'level','incremental_rank','naive_rank','candidate_count','incremental_seconds', ...
    'naive_seconds','speedup','same_candidates','same_rank'});
nonempty_benchmarks=benchmark_records(~cellfun(@isempty,benchmark_records));
result.rank_benchmark_repeats = table();
if ~isempty(nonempty_benchmarks)
    result.rank_benchmark_repeats = vertcat(nonempty_benchmarks{:});
end

if ~isempty(result.rank_benchmark_repeats)
    writetable(result.rank_benchmark_repeats,fullfile(output_dir,'rank_evaluator_repeats.csv'));
    result.rank_benchmark.incremental_factor_seconds=zeros(height(result.rank_benchmark),1);
    result.rank_benchmark.naive_factor_seconds=zeros(height(result.rank_benchmark),1);
    result.rank_benchmark.factor_speedup=zeros(height(result.rank_benchmark),1);
    result.rank_benchmark.incremental_evaluation_seconds=zeros(height(result.rank_benchmark),1);
    result.rank_benchmark.naive_evaluation_seconds=zeros(height(result.rank_benchmark),1);
    for benchmark_index=1:height(result.rank_benchmark)
        detail=result.rank_benchmark_repeats;
        detail=detail(detail.level==result.rank_benchmark.level(benchmark_index),:);
        inc=detail(strcmp(detail.evaluator,'incremental'),:);
        naive=detail(strcmp(detail.evaluator,'naive'),:);
        result.rank_benchmark.incremental_factor_seconds(benchmark_index)=median(inc.factor_seconds);
        result.rank_benchmark.naive_factor_seconds(benchmark_index)=median(naive.factor_seconds);
        result.rank_benchmark.factor_speedup(benchmark_index)=median(naive.factor_seconds)/max(median(inc.factor_seconds),realmin);
        result.rank_benchmark.incremental_evaluation_seconds(benchmark_index)=median(inc.evaluation_seconds);
        result.rank_benchmark.naive_evaluation_seconds(benchmark_index)=median(naive.evaluation_seconds);
    end
end

if ~isempty(result.rank_benchmark)
    writetable(result.rank_benchmark,fullfile(output_dir,'rank_evaluator_comparison.txt'),'Delimiter','tab');
end

result.fcg_diagnostics = fcg_diagnostics(trained,:);

diagnostic_reporting_timer = tic;
result.fcg_diagnostic_table = fcg_diagnostic_table(result.fcg_diagnostics);
if ~isempty(result.fcg_diagnostic_table)
    writetable(result.fcg_diagnostic_table, ...
        fullfile(output_dir,['fcg_geometry_' configuration_tag '.txt']),'Delimiter','tab');
end
result.diagnostic_reporting_seconds = toc(diagnostic_reporting_timer);

% Standalone online runs need the training cost even without a workflow wrapper.
% Workflows retain their outer timer, which also includes this summary write.
result.training_seconds = toc(offline_training_timer) - sum(summary.geometry_diagnostic_seconds) ...
    - sum(summary.rank_benchmark_seconds) - result.diagnostic_reporting_seconds;
save(fullfile(output_dir,['offline_summary_' configuration_tag '.mat']),'result','completed_aware_levels');

offline_result = result;

function remove_svd_state(filename)
if isfile(filename), delete(filename); end
end
