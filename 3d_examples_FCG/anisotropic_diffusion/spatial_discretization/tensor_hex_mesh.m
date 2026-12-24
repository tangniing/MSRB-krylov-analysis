function mesh = tensor_hex_mesh(nelems)
%TENSOR_HEX_MESH Structured Q1 hexahedral mesh for the Dal anisotropic diffusion problem.
%   mesh = tensor_hex_mesh([nx ny nz]) creates nx-by-ny-by-nz rectangular
%   elements.  A scalar input creates the same number in every direction.
%   Node coordinates use Kronecker products and x is the fastest index.
%
%   The face x=1 is Gamma_N.  All other boundary faces form Gamma_D.
%   Nodes on x=1, including its edges, are retained as free unknowns; the
%   Neumann condition is imposed naturally by the variational formulation.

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

% Gamma_D = boundary of Omega \ Gamma_N, where Gamma_N={x=1}.
tol = 10*eps;
on_domain_boundary = any(nodes < tol | nodes > 1-tol,2);
on_neumann_face = nodes(:,1) > 1-tol;
dirichlet = on_domain_boundary & ~on_neumann_face;

% store mesh information in a struct
mesh.nodes = nodes;
mesh.elements = elements;
mesh.boundary = find(dirichlet);
mesh.dirichlet = mesh.boundary;
mesh.neumann = find(on_neumann_face);
mesh.free = find(~dirichlet);
mesh.nelems = nelems;
mesh.shape = [nx ny nz];

% the reference domain is [0,1]^3
mesh.h = 1./nelems;

end
