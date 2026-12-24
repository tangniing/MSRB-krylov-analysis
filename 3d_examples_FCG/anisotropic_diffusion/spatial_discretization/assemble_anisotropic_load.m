function b = assemble_anisotropic_load(affine,mu)
%ASSEMBLE_SANTO_LOAD Fast 2x2x2 Gauss assembly of the Gaussian source.
%   f(x;mu) = sigma + (1/sigma)*exp(-||x-y0||^2/sigma).
%
%   The source is separable, so the three-dimensional tensor quadrature is
%   exactly reproduced by three one-dimensional contractions.  In
%   particular, multiplying exp(-(x_j-y0_j)^2/sigma), j=1,2,3, produces
%   the negative exponent -||x-y0||^2/sigma in the formula above.

mu = mu(:)';

if numel(mu) ~= 7
    error('mu must contain seven parameters.');
end

y0 = mu(4:6);
sigma = mu(7);

if sigma <= 0
    error('sigma must be positive.');
end

line_integrals = cell(3,1);
for dimension = 1:3
    coordinate = affine.load_data.quadrature_coordinates{dimension};
    gaussian = exp(-(coordinate-y0(dimension)).^2/sigma);
    line_integrals{dimension} = ...
        affine.load_data.B{dimension}*gaussian;
end

mx = affine.load_data.constant_integrals{1};
my = affine.load_data.constant_integrals{2};
mz = affine.load_data.constant_integrals{3};
lx = line_integrals{1};
ly = line_integrals{2};
lz = line_integrals{3};

full_load = sigma*kron(mz,kron(my,mx)) + ...
    kron(lz,kron(ly,lx))/sigma;
b = full_load(affine.mesh.free);

end
