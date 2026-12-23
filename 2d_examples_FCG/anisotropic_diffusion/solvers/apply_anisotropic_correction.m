function w = apply_anisotropic_correction(A,r,s,U,reduced_A)
% Complete the supplied fine action using the post-fine residual.
% An empty basis intentionally returns just the fine action.
if isempty(U)
    w = s;
else
    w = s+U*(reduced_A\(U'*(r-A*s)));
end
end
