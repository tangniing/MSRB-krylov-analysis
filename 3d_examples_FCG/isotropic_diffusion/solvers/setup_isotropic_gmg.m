function data = setup_isotropic_gmg(fine_A,fine_nelems,geometry,config)
% Build parameter-dependent Galerkin operators with reusable grid geometry.
% The optional geometry contains only prolongations and grid sizes; coarse
% matrices, smoothing data and the coarse factor are rebuilt for fine_A.
if nargin<4, config=struct(); end
smoothing=gmg_smoother_config(config);
if nargin < 3 || isempty(geometry)
    geometry = build_isotropic_gmg_geometry(fine_nelems);
end
if ~isequal(geometry.fine_nelems,fine_nelems(:)') || ...
        ~isequal(size(fine_A),repmat(prod(fine_nelems-1),1,2))
    error('poi:GMGGeometryMismatch','GMG geometry does not match the fine grid/matrix.');
end
assert(norm(fine_A-fine_A',1)<=1e-12*max(norm(fine_A,1),realmin), ...
    'GMG requires a symmetric fine operator.');
data.A = {fine_A};
data.P = geometry.P;
data.level_nelems = geometry.level_nelems;
data.smoother = smoothing.gmg_smoother;
data.jacobi_weight = smoothing.gmg_jacobi_weight;
data.smoothing_steps = 1;

for level = 1:numel(data.P)
    prolongation = data.P{level};
    expected_size = [prod(data.level_nelems(level,:)-1), ...
        prod(data.level_nelems(level+1,:)-1)];
    if ~isequal(size(prolongation),expected_size)
        error('poi:GMGGeometryMismatch','GMG prolongation has inconsistent dimensions.');
    end
    coarse_A = prolongation'*(data.A{end}*prolongation);
    data.A{end+1,1} = 0.5*(coarse_A+coarse_A');
end

level_count = numel(data.A);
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
        error('isotropic diffusion GMG level %d has a nonpositive diagonal.',level);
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
    error(['The isotropic diffusion GMG coarse operator is not positive definite; ' ...
        'Cholesky failed at pivot %d.'],chol_flag);
end
end
