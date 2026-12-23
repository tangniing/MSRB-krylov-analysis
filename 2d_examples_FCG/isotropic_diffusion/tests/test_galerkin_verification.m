function test_galerkin_verification
% Check the paper's forward-only rank criterion, including its r'*e denominator.
root=fileparts(fileparts(mfilename('fullpath')));
previous_path=path;
cleanup=onCleanup(@() path(previous_path)); %#ok<NASGU>
addpath(fullfile(root,'solvers'));
U=eye(4,3); components={eye(4)}; sigma=[1;.01;.0001]; tau=1e-3;
for evaluator={'incremental','naive'}
    for scale=[1,5e-7]
        % Unequal r and A*e distinguish the paper metric from reference energy.
        e=scale*[1;0.002;0;0]; r=e+scale*[3.5e-6;0;0;0];
        [k,~,d,cache]=select_galerkin_rank(U,components,1,r,e,1,tau,sigma,.1,.1,evaluator{1});
        assert(k==1 && d.target_met);
        E=r'*e;
        assert(d.error_energies==E);
        expected=1-sum(abs(U(:,1:k)'*r).^2)/E;
        assert(abs(d.max_inexactness^2-expected)<1e-14);
        assert(norm(cache.L{1}*cache.y{1}-U(:,1:k)'*r)<eps(scale));
        assert(strcmp(d.energy_evaluator,'cholesky-captured-energy') && d.verification_count==0 && d.verification_seconds==0);

        % An error outside the entire candidate space survives every update.
        e=scale*[1;0;0;.002];
        [k,~,d]=select_galerkin_rank(U,components,1,e,e,1,tau,sigma,.1,.1,evaluator{1});
        assert(k==3 && ~d.target_met && d.fallback_used);
        tails=d.tail_energies(d.candidate_ranks+1);
        assert(all(abs(tails/scale^2-.002^2)<1e-14));
    end
    e=[1;0;0;0];
    [k,~,d]=select_galerkin_rank(U,components,1,e,e,1,1e-10,sigma,.1,.1,evaluator{1});
    assert(k==1 && d.target_met && d.max_inexactness==0 && d.verification_count==0);

    % Captured energy above the initial energy passes without a full-space check.
    r=[2;0;0;0];
    [k,~,d]=select_galerkin_rank(U,components,1,r,e,1,tau,sigma,.1,.1,evaluator{1});
    assert(k==1 && d.target_met && d.evaluated_relative_squared(2)<0);
    assert(d.max_inexactness==0 && d.verification_count==0 && d.verification_seconds==0);

    % At tau=1/2 the required capture for E=12 is exactly 9. Include equality.
    r=[3;0;0;0]; e=[4;0;0;0];
    [k,~,d]=select_galerkin_rank(U,components,1,r,e,1,.5,sigma,.1,.1,evaluator{1});
    assert(k==1 && d.target_met && d.energy_captures(1)==9 && d.max_inexactness==.5);
    e(1)=4+4*eps(4);
    [~,~,d]=select_galerkin_rank(U,components,1,r,e,1,.5,sigma,.1,.1,evaluator{1});
    assert(~d.target_met && d.fallback_used);
end
end
