function A = combine_anisotropic_stiffness(A_components,mu)
%COMBINE_SANTO_STIFFNESS Assemble A(mu) from four affine components.

if numel(mu) ~= 7
    error('mu must contain seven parameters.');
end
if ~iscell(A_components) || numel(A_components) ~= 4
    error('A_components must be a four-entry cell array.');
end

theta = [mu(1:3),1];
A = theta(1)*A_components{1};
for component = 2:4
    A = A+theta(component)*A_components{component};
end

end
