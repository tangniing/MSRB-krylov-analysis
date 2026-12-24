function [rank,reduced,diagnostic,cache] = select_galerkin_rank( ...
        U,components,theta,residuals,errors,indices,tau,sigma,initial,alpha,evaluator,discarded_tail_norm,denominator)

% Select the first jointly passing POD-tolerance candidate by ROM epsilon.
% With r=A*e, the initial energy is r'*e and the next Cholesky block
% reduces the remaining energy by ||next_y||^2 (paper, Eqs. 4.21-4.25).
% The selected L and y are passed to correction_rom_batch for back substitution.
if nargin<11, evaluator='incremental'; end
if nargin<12, discarded_tail_norm=0; end
R = size(U,2); nq = numel(components); nv = numel(indices);
reduced = repmat({zeros(0)},nq,1);
cache = struct('indices',indices,'L',{cell(nv,1)},'y',{cell(nv,1)});
for v=1:nv, cache.L{v}=zeros(0); cache.y{v}=zeros(0,1); end
reference_energy_seconds=0;
if nargin<13 || isempty(denominator)
    reference_timer=tic;
    denominator=zeros(1,nv);
    for v=1:nv
        j=indices(v);
        denominator(v)=real(residuals(:,j)'*errors(:,j));
    end
    if nv>0, reference_energy_seconds=toc(reference_timer); end
end
assert(isequal(size(denominator),[1,nv]),'Expected one energy per validation sample.');
if any(~isfinite(denominator) | denominator<=0)
    error('correction:InvalidEnergy','Active validation samples require finite positive r''*e.');
end

required_capture=(1-tau^2)*denominator;
captured = NaN(R,nv);
rhs = zeros(R,nv);
sample_min = NaN(1,nv); passed = false(1,nv);
gram = repmat({zeros(R)},nq,1);
factorizations = 0; computed = 0;
operator_build_seconds = 0; residual_projection_seconds = 0; factor_seconds = 0;
schedule = struct('ranks',[],'tolerances',[],'tightening_steps',[],'skipped_before',[]);
used_stages = 0;

if nv==0
    rank=0;
else
    rank=R;
    schedule = pod_tolerance_schedule(sigma,R,initial,alpha,discarded_tail_norm);

    for stage=1:numel(schedule.ranks)
        old=computed; first=old+1; last=schedule.ranks(stage);
        used_stages=stage;
        if strcmp(evaluator,'naive')
            % Rebuild every candidate on the same trajectory and tolerance schedule.
            old=0; first=1;
            for v=1:nv, cache.L{v}=zeros(0); cache.y{v}=zeros(0,1); end
        end
        block=first:last; previous=1:old;

        operator_timer=tic;
        for q=1:nq
            AU=components{q}*U(:,block);
            cross=U(:,previous)'*AU;
            diagonal=U(:,block)'*AU;
            gram{q}(previous,block)=cross;
            gram{q}(block,previous)=cross';
            gram{q}(block,block)=(diagonal+diagonal')/2;
        end
        clear AU
        operator_build_seconds=operator_build_seconds+toc(operator_timer);

        residual_projection_timer=tic;
        rhs(block,:)=U(:,block)'*residuals(:,indices);
        residual_projection_seconds=residual_projection_seconds+toc(residual_projection_timer);

        for v=1:nv
            factor_timer=tic;
            cross=zeros(old,numel(block)); diagonal=zeros(numel(block));
            for q=1:nq
                cross=cross+theta(indices(v),q)*gram{q}(previous,block);
                diagonal=diagonal+theta(indices(v),q)*gram{q}(block,block);
            end
            L=cache.L{v}; y=cache.y{v};
            if old==0
                bridge=zeros(0,numel(block));
            else
                bridge=L\cross;
            end
            schur=diagonal-bridge'*bridge;
            C=chol((schur+schur')/2,'lower');
            next_y=C\(rhs(block,v)-bridge'*y);
            cache.L{v}=[L,zeros(old,numel(block));bridge',C];
            cache.y{v}=[y;next_y];
            factorizations=factorizations+1;
            block_energy=sum(abs(next_y).^2);
            captured(last,v)=block_energy;
            if old>0, captured(last,v)=captured(last,v)+captured(old,v); end
            assert(isfinite(captured(last,v)),'Nonfinite captured Galerkin energy.');
            factor_seconds=factor_seconds+toc(factor_timer);
            passed(v)=captured(last,v)>=required_capture(v);
            if passed(v) && isnan(sample_min(v))
                sample_min(v)=last;
            end
        end
        computed=last;

        if all(passed)
            rank=last;
            break;
        end
    end
end

for q=1:nq, reduced{q}=gram{q}(1:rank,1:rank); end
for v=1:nv
    cache.L{v}=cache.L{v}(1:rank,1:rank);
    cache.y{v}=cache.y{v}(1:rank);
end

% Only reporting uses the signed difference between initial and captured energy.
tails=[denominator; denominator-captured(1:computed,:)];
relative_squared=tails./denominator;

if nv==0
    worst=0;
elseif R==0
    worst=1;
else
    worst=sqrt(max(0,max(relative_squared(rank+1,:))));
end

% Legacy diagnostic aggregate; do not add it again to its two components.
projection_seconds=operator_build_seconds+residual_projection_seconds;
diagnostic=struct('criterion','rom','rank_search','tolerance-candidates', ...
    'energy_definition','r''*e','tail_energies',tails(1:computed+1,:), ...
    'error_energies',denominator,'sample_min_ranks',sample_min, ...
    'sample_target_met',passed,'target_met',all(passed), ...
    'fallback_used',~all(passed),'selected_rank',rank,'full_rank',R, ...
    'evaluation_scope','internal-validation','evaluation_indices',indices, ...
    'training_sample_count',size(residuals,2),'tau_rel',tau, ...
    'computed_rank',computed,'max_inexactness',worst, ...
    'projected_residuals',rhs(1:computed,:), ...
    'energy_captures',captured(1:computed,:), ...
    'energy_evaluator','cholesky-captured-energy','factorization_blocks',factorizations, ...
    'evaluated_relative_squared',relative_squared(1:computed+1,:), ...
    'verification_count',0, ...
    'operator_build_seconds',operator_build_seconds, ...
    'residual_projection_seconds',residual_projection_seconds, ...
    'projection_seconds',projection_seconds,'factor_seconds',factor_seconds, ...
    'reference_energy_seconds',reference_energy_seconds, ...
    'direct_energy_seconds',reference_energy_seconds, ...
    'verification_seconds',0);

diagnostic.candidate_ranks=schedule.ranks(1:used_stages);
diagnostic.pod_tolerances=schedule.tolerances(1:used_stages);
diagnostic.tolerance_steps=schedule.tightening_steps(1:used_stages);
diagnostic.skipped_tolerance_steps=sum(schedule.skipped_before(1:used_stages));
diagnostic.block_sizes=diff([0,diagnostic.candidate_ranks]);
diagnostic.projected_mode_count=computed;

diagnostic.expansion_pod_tolerance=NaN;
if used_stages>0
    diagnostic.expansion_pod_tolerance=diagnostic.pod_tolerances(end);
end
end
