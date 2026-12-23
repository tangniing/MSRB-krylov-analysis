function options = gmg_smoother_config(config)
% GMG smoothing only; independent of the ROM fine_preconditioner setting.
if nargin<1, config=struct(); end
options.gmg_smoother='symmetric-gauss-seidel';
options.gmg_jacobi_weight=2/3;
if isfield(config,'gmg_smoother'), options.gmg_smoother=char(config.gmg_smoother); end
if isfield(config,'gmg_jacobi_weight'), options.gmg_jacobi_weight=config.gmg_jacobi_weight; end
assert(ismember(options.gmg_smoother,{'weighted-jacobi','symmetric-gauss-seidel'}), ...
    'gmg:smoother','gmg_smoother must be weighted-jacobi or symmetric-gauss-seidel.');
validateattributes(options.gmg_jacobi_weight,{'numeric'}, ...
    {'scalar','real','finite','>',0,'<',2});

% Jacobi SPD also requires omega*lambda_max(D^(-1/2)*A*D^(-1/2))<2.
% Keep the former fixed weight 2/3 by default; do not silently change damping.
end
