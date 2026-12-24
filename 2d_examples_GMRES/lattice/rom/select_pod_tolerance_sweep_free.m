function [tol,ell,report,P,coefficients] = select_pod_tolerance_sweep_free( ...
    U,s,eta,Q,parameters,fg,rnorm,bnorm,m, ...
    tol,reduction,tau,snapshot_samples,compare_sweep)

% Search candidate endpoints; diagnostic sweeps never influence acceptance.
if nargin<14, compare_sweep=false; end
if nargin < 13
    snapshot_samples = 1:size(parameters,1);
end
assert(reduction>0 && reduction<1);
[check_rank,report,P] = prepare_sweep_free_rank_check(U,eta,Q, ...
    parameters,fg,rnorm,bnorm,m,tau,snapshot_samples,compare_sweep);
preparation=report.Properties.UserData;
details=zeros(0,9);
R = numel(s);
last_rank = -1;
certified = false;
while true
    [ell,rank_threshold] = decide_svd_dim(s,tol);
    if ell ~= last_rank
        last_rank = ell;
        [bound,passed,nonsingular,detail,coefficients] = check_rank(ell);
        details=[details;detail];
        fprintf('No-sweep level %d: tol=%e, rank=%d, certified=%d, criterion=ideal-only\n', ...
            m,tol,ell,passed);
        if passed
            certified = true;
            break;
        end
        if ell==R || ell==0
            assert(nonsingular,'No invertible reduced block, including full rank.');
            break;
        end
    end
    if rank_threshold==0
        tol = 0; % Only zero-energy modes remain; try the full basis once.
    else
        % Find the first geometric candidate strictly below the threshold
        % for the current rank. This avoids traversing duplicate ranks.
        reductions = max(1,floor((log(rank_threshold)-log(tol))/log(reduction))+1);
        next_tol = tol*reduction^reductions;
        if next_tol>=tol || next_tol<realmin
            tol = 0;
        else
            tol = next_tol;
        end
    end
end
if ~certified
    warning('lattice:UncertifiedPOD', ...
        ['Level %d: candidates exhausted or residual stagnation; using rank %d ' ...
         'without contraction certification. Normal Arnoldi update is unchanged.'],m,ell);
end
report.Properties.UserData=struct('defect_comparison',details, ...
    'diagnostic_seconds',sum(details(:,9)),'diagnostic_sweeps',size(details,1), ...
    'operator_projection_seconds',preparation.operator_projection_seconds, ...
    'common_prepare_seconds',preparation.common_prepare_seconds, ...
    'bound_prepare_seconds',preparation.bound_prepare_seconds);
report.ideal_bound = bound;
report.actual_residual_bound = nan(size(bound));
report.pod_tol = repmat(tol,height(report),1);
report.rank = repmat(ell,height(report),1);
report.residual_reduction_factor = repmat(tau,height(report),1);
report.certified = repmat(certified,height(report),1);
end
