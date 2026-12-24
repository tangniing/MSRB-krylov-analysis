function [parameters,mu01,generator] = ...
        sample_anisotropic_training_parameters(count,seed)

%SAMPLE_SANTO_TRAINING_PARAMETERS Scrambled Sobol offline samples.
%   The seven unit-cube coordinates are mapped as
%
%       nu1,nu2,nu3    in [0.1,1.0],
%       y01,y02,y03    in [0.4,0.6],
%       sigma          in [0.25,0.5].
%
%   MatousekAffineOwen scrambling is seeded for reproducibility.

if nargin < 1 || isempty(count)
    count = 600;
end
if nargin < 2 || isempty(seed)
    seed = 10086;
end
if ~isscalar(count) || count < 1 || count ~= round(count)
    error('count must be a positive integer.');
end

previous_rng = rng;
cleanup = onCleanup(@() rng(previous_rng));
rng(seed,'twister');

if exist('sobolset','file') == 2
    % Statistics and Machine Learning Toolbox implementation requested by
    % the experiment specification.
    p = sobolset(7);
    p = scramble(p,'MatousekAffineOwen');
    mu01 = net(p,count);
    generator = 'MATLAB sobolset/MatousekAffineOwen';
else
    % Base-MATLAB fallback: a 32-bit Sobol net followed by an independent
    % nonsingular random linear scramble and digital shift in each
    % coordinate (the Matousek affine Owen construction).
    mu01 = scrambled_sobol_fallback(count,7);
    generator = 'base-MATLAB Matousek affine Owen fallback';
end

parameters = zeros(count,7);
parameters(:,1:3) = 0.1+0.9*mu01(:,1:3);
parameters(:,4:6) = 0.4+0.2*mu01(:,4:6);
parameters(:,7) = 0.25+0.25*mu01(:,7);

clear cleanup

end

function points = scrambled_sobol_fallback(count,dimension_count)
% Direction-number parameters for Sobol dimensions 2 through 7.
degrees = [1 2 3 3 4 4];
polynomials = [0 1 1 2 1 4];
initial_direction_numbers = { ...
    1, ...
    [1 3], ...
    [1 3 1], ...
    [1 1 1], ...
    [1 1 3 3], ...
    [1 3 5 13]};

if dimension_count > 7
    error('The toolbox-free Sobol fallback supports at most 7 dimensions.');
end

bit_count = 32;
directions = zeros(dimension_count,bit_count,'uint32');
for bit = 1:bit_count
    directions(1,bit) = bitshift(uint32(1),bit_count-bit);
end

for dimension = 2:dimension_count
    degree = degrees(dimension-1);
    polynomial = polynomials(dimension-1);
    initial = initial_direction_numbers{dimension-1};
    for bit = 1:degree
        directions(dimension,bit) = ...
            bitshift(uint32(initial(bit)),bit_count-bit);
    end
    for bit = degree+1:bit_count
        value = bitxor(directions(dimension,bit-degree), ...
            bitshift(directions(dimension,bit-degree),-degree));
        for coefficient = 1:degree-1
            polynomial_bit = degree-1-coefficient;
            if bitget(uint32(polynomial),polynomial_bit+1)
                value = bitxor(value, ...
                    directions(dimension,bit-coefficient));
            end
        end
        directions(dimension,bit) = value;
    end
end

integer_points = zeros(count,dimension_count,'uint32');
for point = 0:count-1
    gray_code = bitxor(uint32(point),bitshift(uint32(point),-1));
    for bit = 1:bit_count
        if bitget(gray_code,bit)
            integer_points(point+1,:) = bitxor( ...
                integer_points(point+1,:),directions(:,bit)');
        end
    end
end

for dimension = 1:dimension_count
    integer_points(:,dimension) = affine_owen_scramble( ...
        integer_points(:,dimension),bit_count);
end
points = double(integer_points)/2^bit_count;

end

function scrambled = affine_owen_scramble(values,bit_count)
% Apply y=L*x+s over GF(2), with random unit lower-triangular L.

linear_map = tril(randi([0 1],bit_count,bit_count),-1) + ...
    eye(bit_count);
scrambled = zeros(size(values),'uint32');

for output_bit = 1:bit_count
    input_parity = false(size(values));
    for input_bit = 1:output_bit
        if linear_map(output_bit,input_bit)
            input_parity = xor(input_parity,logical(bitget( ...
                values,bit_count-input_bit+1)));
        end
    end
    scrambled = bitor(scrambled,bitshift( ...
        uint32(input_parity),bit_count-output_bit));
end

shift = bitor(bitshift(uint32(randi([0 65535])),16), ...
    uint32(randi([0 65535])));
scrambled = bitxor(scrambled,shift);

end
