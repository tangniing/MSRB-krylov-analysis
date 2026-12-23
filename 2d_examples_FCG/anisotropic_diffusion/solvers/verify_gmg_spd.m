function report = verify_gmg_spd(data,apply,seed)
% Smoother-specific structure plus reproducible bilinear/Rayleigh smoke checks.
% For SPD A and Galerkin coarse operators, forward GS + adjoint backward GS
% with an exact SPD coarse solve defines an SPD V-cycle. Random probes alone
% are NOT a proof of positive definiteness on the entire fine space.
timer=tic;
assert(ismember(data.smoother,{'weighted-jacobi','symmetric-gauss-seidel'}));
jacobi_spectral_bound=NaN;
if strcmp(data.smoother,'weighted-jacobi'), jacobi_spectral_bound=0; end
assert(data.smoothing_steps>=1 && data.smoothing_steps==fix(data.smoothing_steps));
operator_defect=0;

for level=1:numel(data.A)
    A=data.A{level};
    operator_defect=max(operator_defect,norm(A-A',1)/max(norm(A,1),realmin));
    assert(all(diag(A)>0));
    if level<numel(data.A)
        if strcmp(data.smoother,'weighted-jacobi')
            assert(all(isfinite(data.diagonal_inverse{level}) & data.diagonal_inverse{level}>0));
            assert(isequal(data.diagonal_inverse{level},1./diag(A)));
            jacobi_spectral_bound=max(jacobi_spectral_bound, ...
                max(full(sum(abs(A),2))./diag(A)));
        else
            assert(isequal(data.upper{level},data.lower{level}'));
            assert(isequal(data.lower{level},tril(A)));
            assert(isequal(data.strict_lower{level},tril(A,-1)));
        end
    end
end
stream=RandStream('mt19937ar','Seed',seed);
X=randn(stream,size(data.A{1},1),min(4,size(data.A{1},1)));
X=X./vecnorm(X);
BX=apply(X);
G=X'*BX;
symmetry_defect=norm(G-G','fro')/max(norm(G,'fro'),realmin);
minimum_probe_eigenvalue=min(eig((G+G')/2));
assert(operator_defect<1e-12 && symmetry_defect<1e-10 && minimum_probe_eigenvalue>0, ...
    'GMG symmetry/positive-energy diagnostic failed.');
report=struct('smoother',data.smoother,'probe_seed',seed,'probe_count',size(X,2), ...
    'operator_symmetry_defect',operator_defect,'action_symmetry_defect',symmetry_defect, ...
    'minimum_probe_eigenvalue',minimum_probe_eigenvalue, ...
    'diagnostic_seconds',toc(timer), ...
    'jacobi_weight',data.jacobi_weight,'jacobi_spectral_upper_bound',jacobi_spectral_bound, ...
    'jacobi_damping_certified',strcmp(data.smoother,'weighted-jacobi') && ...
        data.jacobi_weight*jacobi_spectral_bound<2, ...
    'scope','Structure and sampled positivity; Jacobi SPD additionally depends on damping.');
end
