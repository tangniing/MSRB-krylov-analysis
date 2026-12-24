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

% At the first threshold, FCG explicitly verifies the full correction.
E=[1 0;1 1;0 0;0 0]; history={zeros(4,0);zeros(4,0)};
[k,G,d,cache]=select_fcg_rank(U,components,[1;1],E,E,1,sqrt(.5),sigma,.1,.1,history(1));
assert(k==1 && d.verification_count==1 && ~isempty(cache.w{1}));
cache.y{1}(:)=NaN; % Reusing w must bypass the triangular solve.
[W,reused]=correction_rom_batch(U(:,1:k),E,[2 1],G,[1;1],[1 0],cache);
assert(reused==1 && isequal(W,U(:,1)*E(1,[2 1])));
% A second sample forces expansion. The earlier correction is now stale.
[k,G,d,cache]=select_fcg_rank(U,components,[1;1],E,E,1:2,sqrt(.5),sigma,.1,.1,history);
assert(k==2 && d.roundoff_verified(2,1) && isempty(cache.w{1}));
W=correction_rom_batch(U(:,1:k),E,[2 1],G,[1;1],[1 2],cache);
assert(isequal(W,E(:,[2 1])));
end
