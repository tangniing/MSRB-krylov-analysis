function config = isotropic_svd_config(options)
% Reproducible POD decomposition options; standard preserves previous defaults.
config.method = char(option(options,'svd_method','standard'));
assert(ismember(config.method,{'standard','randomized'}), ...
    'poi:SVDMethod','svd_method must be standard or randomized.');
if strcmp(config.method,'standard'), return; end
config.rank = option(options,'randomized_svd_rank',20);
config.oversampling = option(options,'randomized_svd_oversampling',10);
config.power_iterations = option(options,'randomized_svd_power_iterations',1);
config.seed = option(options,'randomized_svd_seed',10086);
validateattributes(config.rank,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(config.oversampling,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(config.power_iterations,{'numeric'},{'scalar','integer','nonnegative','finite'});
validateattributes(config.seed,{'numeric'},{'scalar','integer','nonnegative','<=',2^32-1,'finite'});
end

function value = option(options,name,default)
if isfield(options,name), value=options.(name); else, value=default; end
end
