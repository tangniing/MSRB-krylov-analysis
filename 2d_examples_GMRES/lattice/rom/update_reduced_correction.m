function     [reduced_transport_correction,...
     reduced_scattering_rho_correction1,...
     reduced_scattering_f_correction1,... 
     reduced_absorption_correction] = update_reduced_correction(f_cor_basis,iso_cor_basis,rho_cor_basis,f_cor_dim)

global DxPlus
global DxMinus
global DyPlus
global DyMinus
global SigmaScatteringUnit
global SigmaAbsorptionUnit

reduced_transport_correction = project_transport_operator(DxPlus,DxMinus,DyPlus,DyMinus,f_cor_basis);
reduced_scattering_rho_correction1 = project_scattering_operator(SigmaScatteringUnit,iso_cor_basis,rho_cor_basis);
reduced_scattering_f_correction1   = project_total_operator(SigmaScatteringUnit,f_cor_basis);
reduced_absorption_correction = project_total_operator(SigmaAbsorptionUnit,f_cor_basis);

end
