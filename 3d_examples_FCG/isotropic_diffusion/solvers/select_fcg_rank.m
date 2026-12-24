function [rank,reduced,diagnostic,cache] = select_fcg_rank( ...
        U,components,theta,residuals,errors,indices,tau,sigma,initial,alpha,history,history_images)

% Select the first passing POD-tolerance candidate using the actual FCG step.
% T=L\(U'*A*D) and y=L\(U'*r) give w'*A*D by prefix sums of y.*T.
% Only candidate endpoints are evaluated; intermediate ranks remain NaN.
% No large-vector construction or triangular backsolve is needed,
% except to verify ambiguous energy subtraction near the roundoff floor.
R=size(U,2); nq=numel(components); nv=numel(indices);
gram=repmat({zeros(R)},nq,1); reduced=repmat({zeros(0)},nq,1);
cache=struct('indices',indices,'L',{cell(nv,1)},'y',{cell(nv,1)}, ...
    'D',{history},'AD',{cell(nv,1)});
state=cell(nv,1); denominator=zeros(1,nv);
operator_build_seconds=0; residual_projection_seconds=0;
factor_seconds=0; verification_seconds=0;

history_timer=tic;
for v=1:nv
    j=indices(v); D=history{v};
    if nargin<12 || isempty(history_images)
        AD=apply_affine(components,theta(j,:),D);
    else
        AD=history_images{v};
    end
    Ae=apply_affine(components,theta(j,:),errors(:,j));
    denominator(v)=real(errors(:,j)'*Ae);
    G=real(D'*AD); curvature=diag(G);
    assert(all(isfinite(curvature) & curvature>=0),'Invalid FCG history.');
    keep=curvature>0;
    cache.D{v}=D(:,keep); cache.AD{v}=AD(:,keep);
    D=cache.D{v}; G=G(keep,keep); curvature=curvature(keep); curvature=curvature(:);
    [history_R,history_flag]=chol((G+G')/2);
    cache.L{v}=zeros(0); cache.y{v}=zeros(0,1);
    state{v}=struct('Ae',Ae,'G',G,'curvature',curvature, ...
        'history_R',history_R,'history_flag',history_flag, ...
        'Dr',D'*residuals(:,j),'DAe',D'*Ae, ...
        'T',zeros(0,nnz(keep)),'ye',zeros(0,1), ...
        'coupling',zeros(1,nnz(keep)),'cross_energy',0);
end
history_seconds=toc(history_timer);
assert(all(isfinite(denominator) & denominator>0), ...
    'correction:InvalidEnergy','Active validation samples require positive reference energy.');
tails=NaN(R+1,nv); tails(1,:)=denominator;
rom_tails=NaN(R+1,nv); rom_tails(1,:)=denominator;
captured=NaN(R,nv); rhs=zeros(R,nv);
cos2=NaN(R,nv); stepsizes=NaN(R,nv); formula=NaN(R,nv);
verified=false(R+1,nv); verification_count=0; factorizations=0;
computed=0; rank=R; used_stages=0;
schedule=struct('ranks',[],'tolerances',[],'tightening_steps',[],'skipped_before',[]);

if nv==0
    rank=0;
else
    schedule=pod_tolerance_schedule(sigma,R,initial,alpha);

    for stage=1:numel(schedule.ranks)
        old=computed; block=old+1:schedule.ranks(stage); previous=1:old;
        used_stages=stage;
        % A verified correction is valid only for this candidate rank.
        if nargout>=4, cache.w=cell(nv,1); end

        operator_timer=tic;
        for q=1:nq
            AU=components{q}*U(:,block);
            cross=U(:,previous)'*AU; diagonal=U(:,block)'*AU;
            gram{q}(previous,block)=cross; gram{q}(block,previous)=cross';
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
            L=cache.L{v}; y=cache.y{v}; s=state{v};
            bridge=L\cross; schur=diagonal-bridge'*bridge;
            C=chol((schur+schur')/2,'lower');
            yn=C\(rhs(block,v)-bridge'*y);
            Tn=C\(U(:,block)'*cache.AD{v}-bridge'*s.T);
            yen=C\(U(:,block)'*s.Ae-bridge'*s.ye);
            cache.L{v}=[L,zeros(old,numel(block));bridge',C];
            cache.y{v}=[y;yn];
            offset=0; if old>0, offset=captured(old,v); end
            cap=offset+sum(abs(yn).^2);
            g=s.coupling+sum(yn.*Tn,1);
            ew=s.cross_energy+sum(yn.*yen);
            beta=g./s.curvature';
            projected=sum(beta.*g,2);

            % Keep finite-precision history cross terms and D'*r. This equals
            % (epsilon^2-c)/(1-c) when Galerkin/history identities hold exactly.
            denergy=cap-2*projected+sum((beta*s.G).*beta,2);
            dr=cap-beta*s.Dr; de=ew-beta*s.DAe;
            step=dr./denergy;
            after=denominator(v)-2*step.*de+step.^2.*denergy;
            rom=denominator(v)-2*ew+cap;
            if isempty(s.G)
                c=zeros(size(cap));
            elseif s.history_flag==0
                c=sum(abs(g/s.history_R).^2,2)./cap;
            else
                c=NaN(size(cap));
            end
            predicted=(rom/denominator(v)-c)./(1-c);
            k=block(end);
            captured(k,v)=cap; cos2(k,v)=c;
            stepsizes(k,v)=step; formula(k,v)=predicted;
            rom_tails(k+1,v)=rom;
            factor_seconds=factor_seconds+toc(factor_timer);
            gap=after; threshold=tau^2*denominator(v);
            uncertainty=128*k*eps(max(denominator(v), ...
                abs(2*step*de)+abs(step^2*denergy)));
            curvature_uncertainty=128*k*eps(max(cap,abs(projected)));
            if cap==0
                gap=Inf; % A zero/broken search direction cannot pass.
            elseif ~isfinite(step) || denergy<=curvature_uncertainty || ...
                    gap<0 || abs(gap-threshold)<=uncertainty

                verification_timer=tic;
                z=cache.L{v}(1:k,1:k)'\cache.y{v}(1:k);
                w=U(:,1:k)*z;
                if nargout>=4, cache.w{v}=w; end
                coefficients=(cache.AD{v}'*w)./s.curvature;
                d=w-cache.D{v}*coefficients;
                Ad=apply_affine(components,theta(indices(v),:),d);
                curvature=real(d'*Ad);
                if isfinite(curvature) && curvature>0
                    a=real(d'*residuals(:,indices(v)))/curvature;
                    stepsizes(k,v)=a;
                    remaining=errors(:,indices(v))-a*d;
                    gap=real(remaining'*apply_affine(components,theta(indices(v),:),remaining));
                    assert(isfinite(gap) && gap>=0,'Invalid verified FCG error energy.');
                else
                    gap=Inf;
                end
                verified(k+1,v)=true; verification_count=verification_count+1;
                verification_seconds=verification_seconds+toc(verification_timer);
            end
            tails(k+1,v)=gap;
            s.T=[s.T;Tn]; s.ye=[s.ye;yen];
            s.coupling=g; s.cross_energy=ew; state{v}=s;
            factorizations=factorizations+1;
        end
        computed=block(end);

        % Only the current tolerance candidate must pass jointly. FCG
        % contraction need not be monotone between successive candidates.
        if all(tails(computed+1,:)<=tau^2*denominator)
            rank=computed; break;
        end
    end
end
for q=1:nq, reduced{q}=gram{q}(1:rank,1:rank); end
for v=1:nv
    cache.L{v}=cache.L{v}(1:rank,1:rank); cache.y{v}=cache.y{v}(1:rank);
end
passed=tails(rank+1,:)<=tau^2*denominator;
sample_min=NaN(1,nv);
for v=1:nv
    first=find(tails(2:computed+1,v)<=tau^2*denominator(v),1);
    if ~isempty(first), sample_min(v)=first; end
end
worst=0; rom_worst=0;
if nv>0
    worst=sqrt(max(tails(rank+1,:)./denominator));
    rom_worst=sqrt(max(max(rom_tails(rank+1,:)./denominator,0)));
end

% Legacy diagnostic aggregate; do not add it again to its two components.
projection_seconds=operator_build_seconds+residual_projection_seconds;
diagnostic=struct('criterion','fcg','rank_search','tolerance-candidates','tail_energies',tails(1:computed+1,:), ...
    'rom_tail_energies',rom_tails(1:computed+1,:),'error_energies',denominator, ...
    'sample_min_ranks',sample_min,'sample_target_met',passed,'target_met',all(passed), ...
    'fallback_used',~all(passed),'selected_rank',rank,'full_rank',R, ...
    'evaluation_scope','internal-validation','evaluation_indices',indices, ...
    'training_sample_count',size(residuals,2),'tau_rel',tau, ...
    'computed_rank',computed,'max_fcg_contraction',worst,'max_inexactness',rom_worst, ...
    'projected_residuals',rhs(1:computed,:),'energy_captures',captured(1:computed,:), ...
    'cos2_theta',cos2(1:computed,:),'alpha_actual',stepsizes(1:computed,:), ...
    'rho_squared_identity',formula(1:computed,:), ...
    'roundoff_verified',verified(1:computed+1,:),'verification_count',verification_count, ...
    'operator_build_seconds',operator_build_seconds, ...
    'residual_projection_seconds',residual_projection_seconds, ...
    'factorization_blocks',factorizations,'projection_seconds',projection_seconds, ...
    'factor_seconds',factor_seconds,'verification_seconds',verification_seconds, ...
    'history_seconds',history_seconds,'energy_definition','reference e''*A*e');

diagnostic.candidate_ranks=schedule.ranks(1:used_stages);
diagnostic.pod_tolerances=schedule.tolerances(1:used_stages);
diagnostic.tolerance_steps=schedule.tightening_steps(1:used_stages);
diagnostic.skipped_tolerance_steps=sum(schedule.skipped_before(1:used_stages));
diagnostic.block_sizes=diff([0,diagnostic.candidate_ranks]);
diagnostic.projected_mode_count=computed;

diagnostic.expansion_pod_tolerance=NaN;
if used_stages>0, diagnostic.expansion_pod_tolerance=diagnostic.pod_tolerances(end); end
end

function AX=apply_affine(components,theta,X)
AX=zeros(size(X));
for q=1:numel(components), AX=AX+theta(q)*(components{q}*X); end
end
