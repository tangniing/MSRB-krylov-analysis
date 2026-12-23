function [A,b] = assemble_anisotropic_system(affine,mu)
%ASSEMBLE_SANTO_SYSTEM Assemble the reduced SPD system for one parameter.

mu = mu(:)';
A = combine_anisotropic_stiffness(affine.A_components,mu);
b = assemble_anisotropic_load(affine,mu);

end
