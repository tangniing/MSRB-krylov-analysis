function [b,uD_boundary] = evaluate_affine_rhs(affine,mu1,mu2)
%EVALUATE_AFFINE_RHS Original isotropic diffusion load after nonzero Dirichlet elimination.
% One column per parameter pair; scalar inputs can be broadcast.
mu1 = mu1(:); mu2 = mu2(:);
count = max(numel(mu1),numel(mu2));
assert(numel(mu1)==1 || numel(mu1)==count,'Incompatible parameter sizes.');
assert(numel(mu2)==1 || numel(mu2)==count,'Incompatible parameter sizes.');
if numel(mu1)==1, mu1 = repmat(mu1,count,1); end
if numel(mu2)==1, mu2 = repmat(mu2,count,1); end
q = 10.^mu1;
b = affine.b00+affine.b01*mu2'+affine.b10*q'+affine.b11*(q.*mu2)';
if nargout>1
    uD_boundary = affine.uD_constant+affine.uD_mu2*mu2';
end
end
