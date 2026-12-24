function [tol,ell,report,trials,timing,P,actions] = select_pod_tolerance_direct( ...
    U,s,Q,parameters,fg,rnorm,bnorm,m,tol,reduction,tau,active_samples,sample_count,stream)

% Select POD tolerance using actual transport defects on a fixed random subset.
% All active snapshots form U; only acceptance is restricted to the subset.
% The supplied local RandStream preserves the caller's global RNG state.
global spatial_dof
global SigmaTotal SigmaScattering
global SigmaScatteringUnit1 SigmaScattering2 SigmaAbsorptionUnit
validateattributes(sample_count,{'numeric'},{'scalar','integer','positive','finite'});
assert(reduction>0 && reduction<1 && tau>0 && tau<=1);
assert(~isempty(active_samples),'epsilon:NoActiveSamples','No active evaluation samples.');
assert(all(bnorm(active_samples)>0),'Active samples must have nonzero initial residuals.');

prepare_timer = tic;
selected = sort(active_samples(randperm(stream,numel(active_samples), ...
    min(sample_count,numel(active_samples)))));
selected = selected(:);
count = numel(selected);
R = numel(s);
[P,operator_projection_seconds] = project_correction_basis(U);
% The subset is fixed within this level. Overwrite the previous trial's
% columns so only the selected rank's preconditioned vectors and images survive.
actions.index = zeros(1,size(Q,2));
actions.index(selected) = 1:count;
actions.z = zeros(spatial_dof,count);
actions.Az = zeros(spatial_dof,count);
if m==1
    ratio = zeros(count,1);
elseif m==2
    ratio = fg(m-1,selected)'./rnorm(selected);
else
    ratio = fg(m-1,selected)'./fg(m-2,selected)';
end
valid_budget = isfinite(ratio) & ratio>=0 & ratio<1;
budget = tau*sqrt(max(0,1-ratio.^2));
budget(~valid_budget) = 0;
K = cell(count,1);
rhs = cell(count,1);
scatter = cell(count,1);
total = cell(count,1);
for j = 1:count
    i = selected(j);
    ss = parameters(i,1);
    sa = parameters(i,2);
    K{j} = full(P.KT+sa*P.KA+ss*P.KSf1-ss*P.KSrho1+P.KSf2-P.KSrho2);
    scatter{j} = ss*SigmaScatteringUnit1+SigmaScattering2;
    total{j} = scatter{j}+sa*SigmaAbsorptionUnit;
    rhs{j} = P.JTU'*(scatter{j}*Q(:,i));
end
prepare_seconds = toc(prepare_timer)-operator_projection_seconds;
old_total = SigmaTotal;
old_scatter = SigmaScattering;
restore = onCleanup(@() restore_material(old_total,old_scatter));
rows = zeros(0,15);
last_rank = -1;
candidate = 0;
while true
    [ell,rank_threshold] = decide_svd_dim(s,tol);
    if ell~=last_rank
        last_rank = ell;
        candidate = candidate+1;
        defect = nan(count,1);
        passed = false(count,1);
        nonsingular = true;
        for j = 1:count
            sample_timer = tic;
            i = selected(j);
            sweep_seconds = 0;
            sweep_count = 0;

            solve_timer = tic;
            K11 = K{j}(1:ell,1:ell);
            invertible = ell==0 || rcond(K11)>eps;
            if invertible
                alpha = K11\rhs{j}(1:ell,1);
                actions.z(:,j) = Q(:,i)+P.X(:,1:ell)*alpha;
                solve_seconds = toc(solve_timer);
                SigmaTotal = total{j};
                SigmaScattering = scatter{j};

                sweep_timer = tic;
                actions.Az(:,j) = I_minus_sweep_operator(actions.z(:,j));
                defect(j) = norm(Q(:,i)-actions.Az(:,j),2);
                sweep_seconds = toc(sweep_timer);
                sweep_count = 1;
                passed(j) = valid_budget(j) && isfinite(defect(j)) && defect(j)<=budget(j);
            else
                solve_seconds = toc(solve_timer);
                nonsingular = false;
            end
            sample_seconds = toc(sample_timer);
            rows(end+1,:) = [m,candidate,tol,ell,i,parameters(i,:), ...
                defect(j),budget(j),passed(j),invertible, ...
                solve_seconds,sweep_seconds,sample_seconds,sweep_count]; %#ok<AGROW>
        end
        certified = all(passed);
        fprintf('Direct-defect level %d: tol=%e, rank=%d, passed=%d/%d (sample IDs: %s)\n', ...
            m,tol,ell,nnz(passed),count,strtrim(sprintf('%d ',selected)));
        if certified
            break;
        end
        if ell==R || ell==0
            assert(nonsingular,'epsilon:SingularReducedBlock', ...
                'No invertible reduced block, including full rank.');
            break;
        end
    end

    % Skip geometric candidates giving the same rank, as in no-sweep selection.
    if rank_threshold==0
        tol = 0;
    else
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
    warning('epsilon:UncertifiedPOD', ...
        'Level %d: using full rank %d; the direct-defect target did not pass on the evaluation subset.',m,ell);
end
report = table(selected,parameters(selected,1),parameters(selected,2),ratio,budget,defect,passed, ...
    repmat(tol,count,1),repmat(ell,count,1),repmat(tau,count,1), ...
    repmat(certified,count,1),'VariableNames', ...
    {'sample','sigma_s','sigma_a','previous_ratio','budget','defect','passed', ...
    'pod_tol','rank','residual_reduction_factor','subset_certified'});
trials = array2table(rows,'VariableNames', ...
    {'level','candidate','pod_tolerance','rank','sample','sigma_s','sigma_a', ...
    'defect','budget','passed','invertible','rom_solve_seconds','sweep_seconds', ...
    'sample_seconds','sweeps'});
timing = table(m,count,candidate,prepare_seconds,sum(trials.rom_solve_seconds), ...
    sum(trials.sweep_seconds),sum(trials.sample_seconds),sum(trials.sweeps), ...
    'VariableNames',{'level','evaluation_samples','candidates','prepare_seconds', ...
    'rom_solve_seconds','sweep_seconds','sample_seconds','sweeps'});
timing.operator_projection_seconds = operator_projection_seconds;
end

function restore_material(total,scatter)
global SigmaTotal SigmaScattering
SigmaTotal = total;
SigmaScattering = scatter;
end
