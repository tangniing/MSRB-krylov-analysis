function config = setup_lattice_fgmres(strategy)
% Shared settings for standalone training, online evaluation and paired workflows.
if nargin==0, strategy='sweep-free'; end
config = struct();
config.N_training_s = 11;       % Scattering samples
config.N_training_a = 11;       % Absorption samples; total = s*a
config.pod_tol_ini = 1e-1;      % Starting POD tolerance at every level
config.normalize_snapshots = true; % Give each nonzero POD snapshot unit 2-norm

config.total_aware_level = 3;   % Maximum number of aware levels
config.residual_reduction_factor = 1e-3; % Level-1 contraction target
config.residual_reduction_growth = 10; % tau_m = tau_1 * growth^(m-1)
config.error_reduction_factor = 0.1;    % Multiply tol after a failed candidate

config.N_test = 10;
config.max_iter = 50;
config.rho_gmres_tol = 1e-11;

config.training_retirement_tol = 1e-11; % Relative training residual
config.drop_converged_training = true;
config.plot_reference_solution = false;
config.compare_sweep = false; % Optional offline direct-defect comparison
config.enable_projection_diagnostics = false;

% Independent online switches: true enables, false skips the corresponding work.
config.enable_sidsa = false;             % SI-DSA baseline
config.enable_gmres_dsa = true;         % GMRES-DSA baseline
config.enable_bound_diagnostics = true;  % Defect and FFOM, excluded from solve time
config.enable_nosweep_diagnostics = false; % No-sweep bounds within the master switch
config.nosweep_reference_tol = 1e-13;
config.nosweep_reference_max_iter = 200;

% Every level checks its target, starting the POD search at pod_tol_ini.
% Full-rank fallbacks without certification are explicitly reported.
% Converged samples leave subsequent levels; stop early when none remain.
config.pod_selection_policy = 'all-levels-residual-reduction-v1';

switch strategy
    case 'sweep-free'
        return
    case {'fixed','loose','tight'}
        config.pod_tolerances = [1e-2, 1e-2, 1e-2];
        if strcmp(strategy,'tight'), config.pod_tolerances = [1e-5, 1e-5, 1e-5]; end
        config.total_aware_level = numel(config.pod_tolerances);
        config = rmfield(config,{'residual_reduction_factor','residual_reduction_growth', ...
            'pod_selection_policy','pod_tol_ini','error_reduction_factor'});
        config.enable_sidsa = false;
        config.enable_gmres_dsa = false;
    otherwise
        error('fgmres:Strategy','Choose sweep-free, loose or tight for lattice.');
end
end
