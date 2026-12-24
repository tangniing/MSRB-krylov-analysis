function config = setup_anisotropic_fcg()
% Shared adaptive defaults for the Table 10 workflow and standalone stages.
config=struct();
config.nelems=[80 80 80];       % Elements in x, y, z (512000 total).
config.snapshot_dir=fullfile(anisotropic_results_dir(),'data');
config.output_root=anisotropic_results_dir(); % offline-results, online-results and worklogs live here.

config.total_aware_level=3;     % Number of learned ROM corrections, N_w.
config.memory=2;               % FCG history length, t.
config.baseline_memory=2;      % Keep the GMG-FCG baseline fixed.

% Adaptive rank search: targets (1e-4, 1e-3, 1e-2).
config.tau_rel=1e-4;
config.tau_rel_growth=10;
config.eps_svd_initial=1e-1;
config.alpha_svd=0.1;
config.first_level_selection='tau-rel';
config.update_mode='adaptive';

config.validation_sample_count=10;
config.validation_strategy='representative';
config.active_tolerance=1e-10;

config.rank_selection='auto';
config.rank_criterion='rom';
config.rank_evaluator='incremental';
config.compare_rank_evaluators=false;
config.benchmark_repeats=1;    % Alternating order on identical frozen data.
config.fcg_batch_size=1;

% Pure Galerkin ROM followed by GMG fallback; shared paired test systems.
config.fine_preconditioner='zero';

config.gmg_smoother='weighted-jacobi'; % Or 'symmetric-gauss-seidel'.
config.gmg_jacobi_weight=2/3;

config.ntest=30;
config.test_seed=10086;
config.tol=1e-10;
config.maxit=1000;
config.reference_tol=1e-12;
config.reference_maxit=5000;
config.figure_sample=1;
config.online_log_stride=1; % Print every iteration; CSV always stores all steps.

config.cache_history_products=true; % Disable to recompute Ad when memory is limited.
config.reuse_final_error=true; % Normalize the last error matrix in place after saving validation columns.
config.rebuild_final_residual=true; % Requires all preceding Ad columns and step lengths.
config.spill_svd_state=false; % Temporarily store residuals and FCG history on disk during offline SVD.
config.jacobi_omega='auto';
config.jacobi_steps=1;
end
