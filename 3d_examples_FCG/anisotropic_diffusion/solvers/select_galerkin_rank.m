function [rank,reduced,diagnostic,cache] = select_galerkin_rank( ...
        U,components,theta,residuals,errors,indices,tau,sigma,initial,alpha,evaluator,discarded_tail_norm)

% Select the first jointly passing POD-tolerance candidate by ROM epsilon.
% With r=A*e, the initial energy is r'*e and the next Cholesky block
% reduces the remaining energy by ||next_y||^2 (paper, Eqs. 4.21-4.25).
% Direct solves the reduced system with LU and measures the full-space error.
% Pass the explicit correction (Direct) or L and y (Incremental) to FCG.
if nargin<11, evaluator='incremental'; end
if nargin<12, discarded_tail_norm=0; end
R = size(U,2); nq = numel(components); nv = numel(indices);
reduced = repmat({zeros(0)},nq,1);
cache = struct('indices',indices,'L',{cell(nv,1)},'y',{cell(nv,1)});
for v=1:nv, cache.L{v}=zeros(0); cache.y{v}=zeros(0,1); end
direct = ismember(evaluator,{'naive','direct'});
if direct
    cache.z=zeros(R,nv);
    if nargout>=4, cache.w=cell(nv,1); end
    energy_definition='e''*A*e';
    energy_evaluator='explicit-energy-error';
else
    energy_definition='r''*e';
    energy_evaluator='cholesky-captured-energy';
end

reference_timer=tic;
denominator=zeros(1,nv);
for v=1:nv
    j=indices(v);
    if direct
        denominator(v)=affine_energy(errors(:,j),components,theta(j,:));
    else
        denominator(v)=real(residuals(:,j)'*errors(:,j));
    end
end
reference_energy_seconds=0;
if nv>0, reference_energy_seconds=toc(reference_timer); end
if any(~isfinite(denominator) | denominator<=0)
    error('correction:InvalidEnergy','Active validation samples require finite positive reference energy.');
end

required_capture=(1-tau^2)*denominator;
direct_energy_seconds=reference_energy_seconds;
captured = NaN(R,nv);
if direct, explicit_tails=NaN(R,nv); end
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
        if direct
            % Rebuild every candidate on the same trajectory and tolerance schedule.
            old=0; first=1;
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

            if direct
                z=decomposition(diagonal,'lu')\rhs(block,v);
                cache.z(block,v)=z;
                factor_seconds=factor_seconds+toc(factor_timer);

                energy_timer=tic;
                j=indices(v);
                w=U(:,block)*z;
                if nargout>=4, cache.w{v}=w; end
                difference=errors(:,j)-w;
                tail=affine_energy(difference,components,theta(j,:));
                assert(isfinite(tail) && tail>=0,'Invalid explicit error energy.');
                explicit_tails(last,v)=tail;
                passed(v)=sqrt(tail/denominator(v))<=tau;
                direct_energy_seconds=direct_energy_seconds+toc(energy_timer);
            else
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
            end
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
if direct
    cache.z=cache.z(1:rank,:);
    tails=[denominator;explicit_tails(1:computed,:)];
    captured(1:computed,:)=denominator-explicit_tails(1:computed,:);
else
    % Only reporting uses the difference between initial and captured energy.
    tails=[denominator;denominator-captured(1:computed,:)];
end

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
    'energy_definition',energy_definition,'tail_energies',tails(1:computed+1,:), ...
    'error_energies',denominator,'sample_min_ranks',sample_min, ...
    'sample_target_met',passed,'target_met',all(passed), ...
    'fallback_used',~all(passed),'selected_rank',rank,'full_rank',R, ...
    'evaluation_scope','internal-validation','evaluation_indices',indices, ...
    'training_sample_count',size(residuals,2),'tau_rel',tau, ...
    'computed_rank',computed,'max_inexactness',worst, ...
    'projected_residuals',rhs(1:computed,:), ...
    'energy_captures',captured(1:computed,:), ...
    'energy_evaluator',energy_evaluator,'factorization_blocks',factorizations, ...
    'evaluated_relative_squared',relative_squared(1:computed+1,:), ...
    'verification_count',0, ...
    'operator_build_seconds',operator_build_seconds, ...
    'residual_projection_seconds',residual_projection_seconds, ...
    'projection_seconds',projection_seconds,'factor_seconds',factor_seconds, ...
    'reference_energy_seconds',reference_energy_seconds, ...
    'direct_energy_seconds',direct_energy_seconds, ...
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

function value=affine_energy(x,components,weights)
% Evaluate x' A(mu) x using the affine components without storing A(mu).
value=0;
for q=1:numel(components)
    value=value+weights(q)*real(x'*(components{q}*x));
end
end
