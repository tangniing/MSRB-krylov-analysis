function value = relative_projection_error(f,U)
% Euclidean projection onto an orthonormal POD basis (SVD columns).
assert(size(U,1)==numel(f),'project:Dimension','Basis and correction dimensions differ.');
f = f(:);
scale = norm(f,2);
if scale == 0
    value = NaN; % Relative error of the zero correction is undefined.
else
    value = norm(f-U*(U'*f),2)/scale;
end
end
