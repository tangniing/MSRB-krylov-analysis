function [check_rank,samples] = prepare_sweep_free_rank_check( ...
    U,s,V,column_scale,Q,parameters,fg,rnorm,bnorm,m,tau,snapshot_samples,compare_sweep)

% Prepare the collision-ellipsoid bound and optional independent sweep diagnostics.
if nargin<13, compare_sweep=false; end
global spatial_dof Nv vel_weight
global SigmaTotal SigmaScattering
global SigmaScatteringUnit SigmaAbsorptionUnit
assert(isfinite(tau) && tau>0 && tau<=1);
assert(all(vel_weight>0) && abs(sum(vel_weight)-1)<1e-12, ...
    'The bound requires positive, normalized angular weights.');

prepare_timer=tic;
bound_prepare_seconds=0;
R = numel(s);
n = size(parameters,1);
X = zeros(spatial_dof,R);
JTU = zeros(spatial_dof,R);
for j = 1:Nv
    rows = (j-1)*spatial_dof+(1:spatial_dof);
    X = X+vel_weight(j)*U(rows,:);
    JTU = JTU+U(rows,:);
end
[KT,KSrho,KSf,KA] = ...
    update_reduced_correction(U,JTU,X,R);

% Compact SVD columns correspond to the original IDs in snapshot_samples.
bound_prepare_timer=tic;
xi = zeros(R,n);

% column_scale is one for an SVD of the original snapshot columns.
xi(:,snapshot_samples) = (s(:).*V').*column_scale;
bound_prepare_seconds=bound_prepare_seconds+toc(bound_prepare_timer);

% At the first Arnoldi step the unit direction is the initial residual direction.
if m == 1
    ratio = zeros(n,1);
else
    previous = fg(m-1,:)';
    if m == 2
        older = rnorm(:);
    else
        older = fg(m-2,:)';
    end
    ratio = previous./older;
end
active = false(n,1);
active(snapshot_samples) = bnorm(snapshot_samples) > 0;
valid_budget = isfinite(ratio) & ratio>=0 & ratio<1;
eta = tau*sqrt(max(0,1-ratio.^2));
eta(~valid_budget) = 0;
K = cell(n,1);
rhs = cell(n,1);
scatter = cell(n,1);
Stotal = cell(n,1);
local_solve = cell(n,1);
lower = zeros(n,1);
inverse_diagonal = cell(n,1);

% The two complementary lattice masks sum to one. Their DG matrix sum
% is the unit mass matrix M, and SigmaTotal >= min(ss,sa)*M.
mass = SigmaScatteringUnit+SigmaAbsorptionUnit;
mass_lower = min(full(diag(mass)-(sum(abs(mass),2)-abs(diag(mass)))));
for sample_index = find(active)'
    ss = parameters(sample_index,1);
    sa = parameters(sample_index,2);
    K{sample_index} = full(KT+sa*KA+ss*(KSf-KSrho));
    scatter{sample_index} = ss*SigmaScatteringUnit;
    Stotal{sample_index} = scatter{sample_index}+sa*SigmaAbsorptionUnit;

    bound_prepare_timer=tic;
    S = (Stotal{sample_index}+Stotal{sample_index}')/2;

    % Actual DG coordinates: mass factors are included in S and its bound.
    % On the aligned constant-material mesh S is diagonal; Gershgorin also
    % gives a safe Euclidean lower bound for small quadrature off-diagonals.
    lower(sample_index) = min(full(diag(S)-sum(abs(S),2)+abs(diag(S))));
    lower(sample_index) = max(lower(sample_index),min(ss,sa)*mass_lower);
    assert(lower(sample_index)>0,'No positive Euclidean coercivity bound for SigmaTotal.');
    local_solve{sample_index} = decomposition(S,'chol');
    if isdiag(S)
        % Include the actual DG mass factors, not just material cross sections.
        inverse_diagonal{sample_index} = 1./full(diag(S));
    end
    bound_prepare_seconds=bound_prepare_seconds+toc(bound_prepare_timer);
    rhs{sample_index} = JTU'*(scatter{sample_index}*Q(:,sample_index));
end
samples = table((1:n)',active,ratio,eta,'VariableNames', ...
    {'sample','active','previous_ratio','budget'});
samples.Properties.UserData=struct('common_prepare_seconds',toc(prepare_timer)-bound_prepare_seconds, ...
    'bound_prepare_seconds',bound_prepare_seconds);
check_rank = @evaluate;

function [bound,passed,nonsingular,detail] = evaluate(ell)
    bound = nan(n,1);
    detail = zeros(0,9);
    nonsingular = true;
    passed = true;
    for i = find(active)'
        K11 = K{i}(1:ell,1:ell);
        if ell>0 && rcond(K11)<=eps
            nonsingular = false;
            passed = false;
            break;
        end
        a = xi(1:ell,i);
        b = xi(ell+1:end,i);

        % Equals K11\(K12*b) for ideal snapshots. Use the actual RHS
        % to retain the original Galerkin preconditioner with noisy data.
        solve_timer=tic;
        alpha = K11\rhs{i}(1:ell,1);
        solve_seconds=toc(solve_timer);

        bound_timer=tic;
        y = alpha-a;
        t = X*[-y;b];
        v = scatter{i}*t;
        w = local_solve{i}\v;
        c = t-w/2;
        radius_ideal = sqrt(max(0,real(v'*w)))/2;
        bound(i) = weighted_bound(c,radius_ideal,lower(i),local_solve{i},inverse_diagonal{i});
        delta_seconds=solve_seconds+toc(bound_timer);
        if compare_sweep
            triangle_bound=norm(c)+radius_ideal/sqrt(lower(i));
            old_total=SigmaTotal; old_scatter=SigmaScattering;
            SigmaTotal=Stotal{i}; SigmaScattering=scatter{i};
            try
                direct_timer=tic;
                correction=Q(:,i)+X(:,1:ell)*alpha;
                exact_defect=norm(Q(:,i)-I_minus_sweep_operator(correction));
                sweep_seconds=toc(direct_timer);
            catch sweep_error
                SigmaTotal=old_total; SigmaScattering=old_scatter;
                rethrow(sweep_error);
            end
            SigmaTotal=old_total; SigmaScattering=old_scatter;
            detail(end+1,:)=[m,ell,i,exact_defect,bound(i),triangle_bound, ...
                delta_seconds,solve_seconds+sweep_seconds,sweep_seconds];
        end
        if ~valid_budget(i)
            passed = false;
            continue;
        end
        if isfinite(bound(i)) && bound(i)<=eta(i)
            continue;
        end
        passed = false;
    end
end
end

function bound = weighted_bound(c,radius,lower,collision_factor,inverse_diagonal)
if isempty(inverse_diagonal)
    inverse_norm_sq = real(c'*(collision_factor\c));
else
    inverse_norm_sq = sum(abs(c).^2.*inverse_diagonal);
end

% Delta^2 = ||c||^2 + 2*a*sqrt(c'*S^{-1}*c) + a^2/s_mu.
cross_term = sqrt(2*radius*sqrt(max(0,inverse_norm_sq)));
bound = hypot(norm(c),hypot(cross_term,radius/sqrt(lower)));
end
