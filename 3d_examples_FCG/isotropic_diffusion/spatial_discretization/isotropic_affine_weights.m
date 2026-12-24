function theta = isotropic_affine_weights(mu1)
% Coefficients of [1, sin(20*pi*phi)^2], one row per mu1.
theta = [ones(numel(mu1),1),10.^mu1(:)];
end
