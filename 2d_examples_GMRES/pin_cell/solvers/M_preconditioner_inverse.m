function res = M_preconditioner_inverse(rho,pod_cor_operator,rho_cor_basis,iso_cor_basis)

global SigmaScattering

sigma_rho = SigmaScattering*rho;
rho_correction = rho_cor_basis*(pod_cor_operator\(iso_cor_basis'*sigma_rho));
res = rho+rho_correction;

end
