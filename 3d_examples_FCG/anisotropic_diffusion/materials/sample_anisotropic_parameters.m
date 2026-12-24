function parameters = sample_anisotropic_parameters(count,seed,sigma_min)
%SAMPLE_SANTO_PARAMETERS Reproducible Latin-hypercube parameter samples.
%   The implementation uses only base MATLAB.  Each parameter marginal is
%   stratified into COUNT equiprobable intervals and independently shuffled.

if nargin < 1 || isempty(count)
    count = 121;
end
if nargin < 2 || isempty(seed)
    seed = 10086;
end
if nargin < 3 || isempty(sigma_min)
    sigma_min = 0.25;
end
if ~isscalar(count) || count < 1 || count ~= round(count)
    error('count must be a positive integer.');
end

domain = anisotropic_parameter_domain(sigma_min);
previous_rng = rng;
cleanup = onCleanup(@() rng(previous_rng));
rng(seed,'twister');

unit_samples = zeros(count,7);
for dimension = 1:7
    strata = ((0:count-1)'+rand(count,1))/count;
    unit_samples(:,dimension) = strata(randperm(count));
end

parameters = domain.lower + ...
    unit_samples.*(domain.upper-domain.lower);

% Keep the cleanup object alive until all random draws are complete.
clear cleanup

end
