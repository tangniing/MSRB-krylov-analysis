function mesh = tensor_hex_mesh(nelems)
%  TENSOR_HEX_MESH Structured Q1 hexahedral mesh of (0,1)^3.
%   mesh = tensor_hex_mesh([nx ny nz]) creates nx-by-ny-by-nz rectangular
%   elements.  A scalar input creates the same number in every direction.
%   Node coordinates use Kronecker products and x is the fastest index.

if nargin < 1 || isempty(nelems)
    nelems = [20 20 20]; 
end

if isscalar(nelems)
    nelems = repmat(nelems,1,3); 
end

if numel(nelems) ~= 3 || any(nelems < 1) || any(nelems ~= round(nelems))
    error('nelems must be a positive integer or [nx ny nz].');
end

nx = nelems(1) + 1;
ny = nelems(2) + 1;
nz = nelems(3) + 1;

x = linspace(0,1,nx)';
y = linspace(0,1,ny)';
z = linspace(0,1,nz)';

% Tensor-product grid: x varies fastest, then y, then z.
% Geometric coordinates
X = kron(ones(ny*nz,1),x);
Y = kron(ones(nz,1),kron(y,ones(nx,1)));
Z = kron(z,ones(nx*ny,1));
nodes = [X Y Z];

% Lower-left-bottom node of each element, in the same tensor ordering.
[ii,jj,kk] = ndgrid(1:nx-1,1:ny-1,1:nz-1);
base = ii(:) + (jj(:)-1)*nx + (kk(:)-1)*nx*ny;
offset = [0 1 nx nx+1 nx*ny nx*ny+1 nx*ny+nx nx*ny+nx+1];
elements = base + offset;

% find boundary nodes (any coordinate is 0 or 1)
tol = 10*eps;
boundary = any(nodes < tol | nodes > 1-tol,2);

% store mesh information in a struct
mesh.nodes = nodes;
mesh.elements = elements;
mesh.boundary = find(boundary);
mesh.free = find(~boundary);
mesh.nelems = nelems;
mesh.shape = [nx ny nz];

% the reference domain is [0,1]^3
mesh.h = 1./nelems;

end
