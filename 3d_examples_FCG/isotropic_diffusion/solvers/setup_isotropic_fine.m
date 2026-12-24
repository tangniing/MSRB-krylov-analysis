function data = setup_isotropic_fine(A,fine,nelems,gmg_data)
% Setup once per online parameter. Auto damping has omega*rho(D^-1*A)<=1.
data = fine;
if strcmp(fine.kind,'gmg')
    if nargin >= 4 && ~isempty(gmg_data)
        data.gmg = gmg_data; % Share the online hierarchy with the fallback.
    elseif nargin >= 3 && ~isempty(nelems)
        data.gmg = setup_isotropic_gmg(A,nelems,[],fine);
    else
        error('poi:MissingGMGSetup','GMG fine correction needs nelems or prebuilt gmg_data.');
    end
elseif strcmp(fine.kind,'weighted-jacobi')
    diagonal = full(diag(A));
    if any(~isfinite(diagonal) | diagonal <= 0)
        error('poi:InvalidJacobiDiagonal','Jacobi needs a finite positive diagonal.');
    end
    if strcmp(string(fine.omega),'auto')
        spectral_bound = max(full(sum(abs(A),2))./diagonal);
        data.omega = 1/spectral_bound;
    end
    data.scale = data.omega./diagonal;
end
end
