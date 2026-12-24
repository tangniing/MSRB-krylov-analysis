function config = setup_isotropic_fcg(overrides)
% Shared adaptive defaults for the comparison and standalone FCG stages.
config = struct();
config.nelems = [80 80 80];

% GMG baseline and ROM fallback: 'weighted-jacobi' or 'symmetric-gauss-seidel'.
config.gmg_smoother = 'symmetric-gauss-seidel';
config.gmg_jacobi_weight = 2/3; % Used only for weighted-jacobi.

config.parameter_bounds = [2 3;2 3]; % Rows: [mu1_min mu1_max; mu2_min mu2_max].

% Use snapshots generated for this same domain; this setting also controls online sampling.
config.snapshot_dir = fullfile(isotropic_results_dir(),'data','unshifted-box2-3','grid80x80x80');

config.total_aware_level = 2;
config.memory = 2;

% Evaluation set for checking tau_rel at every level, including level 1.
% Select at most this many active training samples; 121 checks the full initial set.
% If fewer samples remain active, use all of them. This is separate from ntest.
config.evaluation_sample_count = 10;
config.validation_strategy = 'representative';

% Every level, including level 1, selects its ROM rank using tau_rel.
config.first_level_selection = 'tau-rel';

% Tighten the POD search seed by alpha_svd until the ROM energy target passes.
config.eps_svd_initial = 1e-1;
config.tau_rel = 1e-4; % Level-1 target
config.tau_rel_growth = 10; % tau_m = tau_1 * growth^(m-1)
config.alpha_svd = 0.1;
config.active_tolerance = 1e-10; % Relative training residual for retirement.

config.pod_metric = 'euclidean';

% POD decomposition: 'standard' uses svd(S,'econ'); 'randomized' grows a sketch.
% Randomized mode currently supports Euclidean, pure-ROM, all-level adaptive selection.
config.svd_method = 'standard';

% All online methods use the same parameters and 2-norm stopping rule.
config.ntest = 30;
config.test_seed = 10086;
config.tol = 1e-10;
config.maxit = 1000;
config.reference_tol = 1e-13;
config.reference_maxit = 5000;
config.save_solution_fields = true; % Enable for 3-D solution plots.

config.update_mode = 'adaptive';
config.fine_preconditioner = 'zero';
config.rank_selection = 'auto';
config.rank_criterion = 'rom';
config.rank_evaluator = 'incremental';
config.compare_rank_evaluators = false;
config.jacobi_omega = 'auto';
config.jacobi_steps = 1;
config.fcg_batch_size = 1;
config.cache_history_products = true; % Disable to recompute Ad when memory is limited.

if nargin < 1, overrides = struct(); end
for field = fieldnames(overrides)'
    config.(field{1}) = overrides.(field{1});
end
% Translate workflow names after overrides, honoring explicit stage options.
if ~isfield(overrides,'validation_sample_count')
    config.validation_sample_count = config.evaluation_sample_count;
end
if ~isfield(overrides,'offline_total_aware_level')
    config.offline_total_aware_level = config.total_aware_level;
end
end
