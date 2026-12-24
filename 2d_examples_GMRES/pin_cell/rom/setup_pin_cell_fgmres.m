function config = setup_pin_cell_fgmres(strategy)
% Shared settings for standalone training, online evaluation and paired workflows.
if nargin==0, strategy='sweep-free'; end
config = struct();
config.N_training_s = 7;       % Scattering samples
config.N_training_a = 7;       % Absorption samples; total = s*a

config.pod_tol_ini = 1e-1;
config.normalize_snapshots = true; % Give each nonzero POD snapshot unit 2-norm

config.total_aware_level = 2;   % Maximum number of aware levels
config.residual_reduction_factor = 1e-2; % Level-1 contraction target
config.residual_reduction_growth = 1;    % tau_m = tau_1 * growth^(m-1); 1 keeps it constant
config.error_reduction_factor = 0.1;    % Multiply tol after a failed candidate

config.N_test = 10;
config.max_iter = 50;
config.rho_gmres_tol = 1e-11;  % Online stopping tolerance

config.training_retirement_tol = config.rho_gmres_tol; % Retire samples at this relative training residual
config.drop_converged_training = true; % Retire training samples at training_retirement_tol
config.plot_reference_solution = false;
config.compare_sweep = false; % Optional offline direct-defect comparison
config.enable_projection_diagnostics = false;

% Baselines and sweep-free reference solves are optional.
config.enable_sidsa = false;
config.enable_gmres_dsa = false;
config.enable_bound_diagnostics = true;  % Defect and FFOM, excluded from solve time
config.enable_nosweep_diagnostics = false;
config.enable_online_reduction_check = true; % Compare each ROM step's residual ratio with its offline target.
config.nosweep_reference_tol = 1e-12;
config.nosweep_reference_max_iter = 50;

% Every level starts at pod_tol_ini and tightens the tolerance until its
% reduction target passes or the full rank is reached (reported as uncertified).
% Converged training samples do not enter subsequent POD levels.
config.pod_selection_policy = 'all-levels-residual-reduction-v1';

switch strategy
    case 'sweep-free'
        % Use all active parameters for the bound.
    case 'direct'
        config.pod_selection_method = 'epsilon';
        config.pod_selection_policy = 'all-levels-direct-defect-subset-v1';
        config.evaluation_sample_count = 10;
        config.evaluation_seed = 10086;
        config.nosweep_reference_tol = 1e-13;
        config.nosweep_reference_max_iter = 200;
    otherwise
        error('fgmres:Strategy','Choose sweep-free or direct for pin-cell.');
end
end
