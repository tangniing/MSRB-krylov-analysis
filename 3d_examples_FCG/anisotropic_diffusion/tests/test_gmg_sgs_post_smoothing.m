function test_gmg_sgs_post_smoothing
% Compare optimized actions against the previous full-residual GS formula.
root=fileparts(fileparts(mfilename('fullpath')));
oldpath=path; cleanup=onCleanup(@() path(oldpath));
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'),fullfile(root,'materials'));
mu=[0.49 0.70 0.23 0.51 0.43 0.47 0.30];
stream=RandStream('mt19937ar','Seed',10086);
max_difference=0;
for n=[4 10 20]
    [affine,~]=assemble_affine_components([n n n]);
    [A,b]=assemble_anisotropic_system(affine,mu);
    cache=build_gmg_affine_cache(affine.A_components,[n n n]);
    if n==20, assert(numel(cache.A_components)>=3); end
    for smoother={'symmetric-gauss-seidel','weighted-jacobi'}
        config=struct('gmg_smoother',smoother{1},'gmg_jacobi_weight',2/3);
        data=setup_anisotropic_gmg_from_affine_cache(A,cache,mu,config);
        if strcmp(smoother{1},'weighted-jacobi')
            assert(~isfield(data,'strict_lower'));
        else
            for level=1:numel(data.A)-1
                assert(issparse(data.strict_lower{level}));
                assert(isequal(data.strict_lower{level},tril(data.A{level},-1)));
            end
        end
        for sweeps=[1 2 3]
            data.smoothing_steps=sweeps;
            for nrhs=[1 4]
                rhs=randn(stream,size(A,1),nrhs);
                before=original_cycle(1,rhs,data);
                after=apply_anisotropic_gmg(rhs,data);
                delta=norm(before-after,'fro')/max(norm(before,'fro'),realmin);
                assert(delta<1e-12,'Optimized V-cycle differs from the old action.');
                if strcmp(smoother{1},'weighted-jacobi'), assert(isequal(before,after)); end
                max_difference=max(max_difference,delta);
            end
            report=verify_gmg_spd(data,@(r) apply_anisotropic_gmg(r,data),10086);
            assert(report.minimum_probe_eigenvalue>0 && report.action_symmetry_defect<1e-10);
        end
        if n==10 && strcmp(smoother{1},'symmetric-gauss-seidel')
            data.smoothing_steps=1;
            % Inspect the complete small-grid preconditioner, not only probes.
            B=apply_anisotropic_gmg(eye(size(A,1)),data);
            assert(norm(B-B','fro')/norm(B,'fro')<1e-12);
            [~,flag]=chol((B+B')/2); assert(flag==0);
            % Compare actual Krylov convergence under the old and new actions.
            [u_new,flag_new,~,iter_new,res_new]=pcg(A,b,1e-10,300,@(r) apply_anisotropic_gmg(r,data));
            [u_old,flag_old,~,iter_old,res_old]=pcg(A,b,1e-10,300,@(r) original_cycle(1,r,data));
            assert(flag_new==0 && flag_old==0 && iter_new==iter_old);
            assert(norm(b-A*u_new)/norm(b)<1e-10);
            assert(norm(u_new-u_old)/norm(u_old)<1e-11);
            assert(norm(res_new-res_old,inf)/norm(b)<1e-11);
        end
    end
end
fprintf('PASS: 1/2/3-level V-cycles, 1/2/3 sweeps, vector/block RHS, SGS action equivalence (max %.3e), SPD, Krylov convergence, unchanged Jacobi.\n',max_difference);
end

function x=original_cycle(level,r,data)
% Frozen pre-optimization implementation; intentionally uses full A*x post-smoothing.
if level==numel(data.A)
    L=data.coarse_lower_factor; x=L'\(L\r); return;
end
A=data.A{level};
if strcmp(data.smoother,'weighted-jacobi')
    scale=data.jacobi_weight*data.diagonal_inverse{level}; x=scale.*r;
    for sweep=2:data.smoothing_steps, x=x+scale.*(r-A*x); end
else
    x=data.lower{level}\r;
    for sweep=2:data.smoothing_steps, x=x+data.lower{level}\(r-A*x); end
end
P=data.P{level};
x=x+P*original_cycle(level+1,P'*(r-A*x),data);
for sweep=1:data.smoothing_steps
    if strcmp(data.smoother,'weighted-jacobi'), x=x+scale.*(r-A*x);
    else, x=x+data.upper{level}\(r-A*x); end
end
end
