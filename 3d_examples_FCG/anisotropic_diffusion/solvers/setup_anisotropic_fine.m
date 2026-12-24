function data = setup_anisotropic_fine(A,fine,gmg_data)
% Setup once per online parameter. Auto damping has omega*rho(D^-1*A)<=1.
data = fine;
if strcmp(fine.kind,'gmg')
    if nargin < 3 || isempty(gmg_data)
        error('santo:MissingGMGSetup','GMG fine correction requires the anisotropic diffusion hierarchy.');
    end
    data.gmg = gmg_data;
elseif strcmp(fine.kind,'weighted-jacobi')
    diagonal = full(diag(A));
    if any(~isfinite(diagonal) | diagonal <= 0)
        error('santo:InvalidJacobiDiagonal','Jacobi needs a finite positive diagonal.');
    end
    if strcmp(string(fine.omega),'auto')
        spectral_bound = max(full(sum(abs(A),2))./diagonal);
        data.omega = 1/spectral_bound;
    end
    data.scale = data.omega./diagonal;
end
end
