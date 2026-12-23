function domain = anisotropic_parameter_domain(sigma_min)
%SANTO_PARAMETER_DOMAIN Parameter bounds for the seven-dimensional problem.
%   mu = [nu1 nu2 nu3 y01 y02 y03 sigma].

if nargin < 1 || isempty(sigma_min)
    sigma_min = 0.25;
end

if ~isscalar(sigma_min) || sigma_min <= 0 || sigma_min > 0.5
    error('sigma_min must be a scalar in (0,0.5].');
end

domain.names = {'nu1','nu2','nu3','y01','y02','y03','sigma'};
domain.lower = [0.1 0.1 0.1 0.4 0.4 0.4 sigma_min];
domain.upper = [1.0 1.0 1.0 0.6 0.6 0.6 0.5];
domain.sigma_min = sigma_min;

end
