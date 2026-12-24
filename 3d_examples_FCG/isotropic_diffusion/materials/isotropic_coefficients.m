function [kappa, source, dirichlet, exact_solution] = ...
        isotropic_coefficients(mu1,mu2)

%POI_COEFFICIENTS Coefficients in the three-dimensional Poisson problem.
%   Spherically oscillatory, high-contrast, parameter-dependent isotropic
%   diffusion:
%       K(x;mu) = kappa(x;mu)*I.
%   MU1 controls the diffusion contrast and MU2 controls an affine
%   combination of radial and planar Dirichlet patterns. Parameter ranges
%   are configured in the model definition or workflow.

% Original isotropic diffusion coefficient retained for reference:
% rho = @(x,y,z) 4*(x-0.5).^2 + (y-0.5).^2 + (z-0.5).^2;
% kappa = @(x,y,z) 1 + mu1*sin(20*pi*rho(x,y,z)).^2;
% source = @(x,y,z) 3*pi^2*sin(pi*x).*sin(pi*y).*sin(pi*z);
% dirichlet = @(x,y,z) ...
%     (1-mu2)*cos(10*pi*rho(x,y,z)) + mu2*cos(10*pi*(x+y+z));

kappa_min = 1;
rho = @(x,y,z) (x-0.5).^2+4*(y-0.5).^2+(z-0.5).^2;
kappa = @(x,y,z) kappa_min+10.^mu1.* ...
    sin(20*pi*rho(x,y,z)).^2;

% A fixed smooth separable source; the solution is not manufactured.
source = @(x,y,z) 300*pi^2*sin(pi*x).*sin(pi*y).*sin(pi*z);

% Strictly affine, unnormalised parameter dependence:
%   g_D = (3-mu2)*cos(10*pi*rho)
%         +(mu2-2)*cos(10*pi*(x+y+z)). The two weights sum to 1.
dirichlet = @(x,y,z) (3-mu2).*cos(10*pi*rho(x,y,z))+ ...
    (mu2-2).*cos(10*pi*(x+y+z));
exact_solution = [];
end
