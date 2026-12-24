function data = setup_anisotropic_gmg_from_affine_cache(fine_A,cache,mu,config)
%SETUP_SANTO_GMG_FROM_AFFINE_CACHE Galerkin hierarchy with selected smoothing.

if nargin<4, config=struct(); end
smoothing=gmg_smoother_config(config);
coefficients = [mu(1),mu(2),mu(3),1];
level_count = numel(cache.A_components);
assert(norm(fine_A-fine_A',1)<=1e-12*max(norm(fine_A,1),realmin), ...
    'GMG requires a symmetric fine operator.');
data.A = cell(level_count,1);
data.A{1} = 0.5*(fine_A+fine_A');
data.P = cache.P;
data.level_nelems = cache.level_nelems;
data.smoother = smoothing.gmg_smoother;
data.jacobi_weight = smoothing.gmg_jacobi_weight;
data.smoothing_steps = 1;

for level = 2:level_count
    level_A = sparse(size(cache.A_components{level}{1},1), ...
        size(cache.A_components{level}{1},2));
    for component = 1:4
        level_A = level_A+coefficients(component) ...
            *cache.A_components{level}{component};
    end
    data.A{level} = 0.5*(level_A+level_A');
end

if strcmp(data.smoother,'weighted-jacobi')
    data.diagonal_inverse = cell(level_count-1,1);
else
    data.lower = cell(level_count-1,1);
    data.upper = cell(level_count-1,1);
    data.strict_lower = cell(level_count-1,1);
end

for level = 1:level_count-1
    diagonal = diag(data.A{level});
    if any(~isfinite(diagonal) | diagonal <= 0)
        error('anisotropic diffusion GMG level %d has a nonpositive diagonal.',level);
    end
    assert(norm(data.A{level}-data.A{level}',1)<=1e-12*max(norm(data.A{level},1),realmin), ...
        'GMG requires symmetric level operators.');
    if strcmp(data.smoother,'weighted-jacobi')
        data.diagonal_inverse{level} = 1./diagonal;
    else
        data.lower{level} = tril(data.A{level});
        data.upper{level} = data.lower{level}';
        data.strict_lower{level} = tril(data.A{level},-1);
    end
end

[data.coarse_lower_factor,chol_flag] = ...
    chol(data.A{level_count},'lower');
if chol_flag ~= 0
    error(['The anisotropic diffusion GMG coarse operator is not positive definite; ' ...
        'Cholesky failed at pivot %d.'],chol_flag);
end
end
