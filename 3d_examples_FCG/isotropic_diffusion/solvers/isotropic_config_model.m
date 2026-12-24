function model = isotropic_config_model(config)
% Resolve a run-local parameter domain without changing the global model file.
if isfield(config,'parameter_bounds')
    model=isotropic_model_definition(config.parameter_bounds);
else
    model=isotropic_model_definition();
end
end
