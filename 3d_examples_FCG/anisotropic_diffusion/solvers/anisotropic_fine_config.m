function fine = anisotropic_fine_config(config)
% Canonical configuration and file tag for correction-ROM fine actions.
if nargin < 1, config = struct(); end
kind = option(config,'fine_preconditioner','weighted-jacobi');
fine.kind = char(kind);
switch fine.kind
    case 'gmg'
        fine.version = 'santo-gmg-sgs-v2';
        smoothing=gmg_smoother_config(config);
        fine.gmg_smoother=smoothing.gmg_smoother;
        fine.gmg_jacobi_weight=smoothing.gmg_jacobi_weight;
        fine.tag = '_fine_gmg';
        if strcmp(fine.gmg_smoother,'weighted-jacobi')
            fine.version='gmg-weighted-jacobi-v2';
            fine.tag=sprintf('_fine_gmg_wjacobi_omega_%.15g',fine.gmg_jacobi_weight);
        end
    case 'identity'
        fine.version = 'identity-v1';
        fine.tag = '';
    case 'zero'
        fine.version = 'zero-v1';
        fine.tag = '_fine_zero';
    case 'weighted-jacobi'
        fine.version = 'weighted-jacobi-v1';
        fine.omega = option(config,'jacobi_omega','auto');
        fine.steps = option(config,'jacobi_steps',1);
        validateattributes(fine.steps,{'numeric'},{'scalar','integer','positive','finite'});
        if ischar(fine.omega) || isstring(fine.omega)
            assert(strcmp(fine.omega,'auto'),'jacobi_omega must be positive numeric or auto.');
            fine.omega = 'auto'; omega_tag = 'auto';
        else
            validateattributes(fine.omega,{'numeric'},{'scalar','real','finite','positive'});
            omega_tag = sprintf('%.17g',fine.omega);
        end
        fine.tag = sprintf('_fine_wjacobi_omega_%s_steps_%d',omega_tag,fine.steps);
    otherwise
        error('santo:FinePreconditioner','Unknown fine preconditioner: %s',fine.kind);
end
end

function value = option(config,name,default)
if isfield(config,name), value = config.(name); else, value = default; end
end
