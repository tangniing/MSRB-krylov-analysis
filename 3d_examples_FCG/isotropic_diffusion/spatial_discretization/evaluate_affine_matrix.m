function A = evaluate_affine_matrix(affine,mu1)
% Assemble the original two-component full or reduced isotropic diffusion stiffness.
validateattributes(mu1,{'numeric'},{'real','finite','scalar'});
A = affine.A0+10.^mu1*affine.A1;
end
