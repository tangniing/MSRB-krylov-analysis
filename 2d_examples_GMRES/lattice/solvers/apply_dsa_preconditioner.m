function res = apply_dsa_preconditioner(rho)

global diffusion_operator
global SigmaScattering

amg_option.printlevel=0;
amg_option.preconditioner='V';
amg_option.theta = 0.5;

%amg_option.smoother = 'Jac';
amg_option.tol = 1e-12;

[rho_correction,~] = amg(diffusion_operator,SigmaScattering*rho,amg_option);
res = rho+rho_correction;

end
