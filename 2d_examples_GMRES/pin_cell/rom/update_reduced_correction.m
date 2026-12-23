function     [reduced_transport_correction,...
     reduced_scattering_rho_correction1,reduced_scattering_rho_correction2,... 
     reduced_scattering_f_correction1,reduced_scattering_f_correction2,... 
     reduced_absorption_correction] = update_reduced_correction(f_cor_basis,iso_cor_basis,rho_cor_basis,f_cor_dim)

global DxPlus
global DxMinus
global DyPlus
global DyMinus
global SigmaScatteringUnit1
global SigmaScattering2
global SigmaAbsorptionUnit

reduced_transport_correction = project_transport_operator(DxPlus,DxMinus,DyPlus,DyMinus,f_cor_basis);
reduced_scattering_rho_correction1 = project_scattering_operator(SigmaScatteringUnit1,iso_cor_basis,rho_cor_basis);
reduced_scattering_rho_correction2 = project_scattering_operator(SigmaScattering2,iso_cor_basis,rho_cor_basis);
reduced_scattering_f_correction1   = project_total_operator(SigmaScatteringUnit1,f_cor_basis);
reduced_scattering_f_correction2   = project_total_operator(SigmaScattering2,f_cor_basis);
reduced_absorption_correction = project_total_operator(SigmaAbsorptionUnit,f_cor_basis);

end
