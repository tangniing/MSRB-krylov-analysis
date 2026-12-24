function test_direct_rom_error
root=fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'solvers'));
U=eye(3);
K={diag([1 2 3]),diag([2 3 1])};
theta=[1 0.5; 2 1];
E=[1 0; 0 1; 0.25 0.5];
R=zeros(size(E));
for j=1:2
    R(:,j)=(theta(j,1)*K{1}+theta(j,2)*K{2})*E(:,j);
end
args={U,K,theta,R,E,1:2,0.01,[1;0.1;0.01],0.2,0.1};
[r,blocks,d,cache]=select_galerkin_rank(args{:},'direct');
[ri,~,inc]=select_galerkin_rank(args{:},'incremental');
assert(r==ri && r==3 && isequal(d.candidate_ranks,[1 2 3]));
assert(d.factorization_blocks==0 && inc.factorization_blocks>0);
assert(strcmp(d.energy_evaluator,'explicit-energy-error'));
for j=1:2
    A=theta(j,1)*K{1}+theta(j,2)*K{2};
    for k=d.candidate_ranks
        W=U(:,1:k);
        delta=E(:,j)-W*((W'*A*W)\(W'*R(:,j)));
        expected=(delta'*A*delta)/(E(:,j)'*A*E(:,j));
        assert(abs(d.evaluated_relative_squared(k+1,j)-expected)<1e-14);
    end
end
% A cached explicit correction must bypass reconstruction, even in a mixed batch.
assert(norm([cache.w{:}]-E,'fro')<1e-14);
cache.z(:)=NaN;
[w,reused]=correction_rom_batch(U,R,[2 1],blocks,theta,[1 2],cache);
assert(reused==2 && norm(w-E(:,[2 1]),'fro')<1e-14);
[w,reused]=correction_rom_batch(U,R,[2 1],blocks,theta,[1 0],cache);
assert(reused==1 && norm(w-E(:,[2 1]),'fro')<1e-14);
% An inexact snapshot makes the captured-energy identity invalid. Direct
% must still report the explicit error, including at full candidate rank.
args{4}=1.1*R;
[~,~,perturbed]=select_galerkin_rank(args{:},'naive');
assert(~perturbed.target_met && abs(perturbed.max_inexactness-0.1)<1e-14);
args{4}=R;
[~,details]=benchmark_galerkin_evaluators(1,1,args,inc);
assert(all(details.cholesky_blocks(strcmp(details.evaluator,'naive'))==0));
end
