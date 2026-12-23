function [A, b, mesh, uD, K, F] = assemble_isotropic_3d(nelems, mu1, mu2)
%ASSEMBLE_POI_3D Q1 FEM discretization of the Poisson problem on (0,1)^3.
%   A and b are the Dirichlet-reduced system. K and F are the unreduced
%   stiffness matrix and load vector. Both are integrated using the
%   tensor-product 2x2x2 Gauss rule.

if nargin < 1 || isempty(nelems)
    nelems = [20 20 20]; 
end

if nargin < 2 || isempty(mu1)
    mu1 = 3;
end

if nargin < 3 || isempty(mu2)
    mu2 = 3;
end

mesh = tensor_hex_mesh(nelems);

[kappa,source,dirichlet] = isotropic_coefficients(mu1,mu2);

nnode = size(mesh.nodes,1);
nelem = size(mesh.elements,1);

% Every Q1 hexahedron contributes an 8-by-8 dense local matrix.
I = zeros(64*nelem,1);
J = zeros(64*nelem,1);
V = zeros(64*nelem,1);
F = zeros(nnode,1);

% epsilon, eta, zeta are the reference coordinates in [-1,1]^3.
sgn = [-1 -1 -1;
        1 -1 -1;
       -1  1 -1;
        1  1 -1;
       -1 -1  1;
        1 -1  1;
       -1  1  1;
        1  1  1];

% gauss points
gp = [-1 1]/sqrt(3);

for e = 1:nelem
    idx = mesh.elements(e,:);
    xyz = mesh.nodes(idx,:);

    hx = max(xyz(:,1))-min(xyz(:,1));
    hy = max(xyz(:,2))-min(xyz(:,2));
    hz = max(xyz(:,3))-min(xyz(:,3));

    % determinant of the Jacobian and its inverse transpose
    % [x0, x0+hx] x [y0, y0+hy] x [z0, z0+hz] -> [-1,1]^3
    % x = x_c + hx/2*xi, y = y_c + hy/2*eta, z = z_c + hz/2*zeta
    % J = [hx/2 0 0; 0 hy/2 0; 0 0 hz/2], detJ = hx*hy*hz/8
    % dxdydz = |det J| dxi deta dzeta
    detJ = hx*hy*hz/8;
    invJT = diag([2/hx,2/hy,2/hz]);
    Ke = zeros(8,8);
    Fe = zeros(8,1);

    for a = 1:2
        xi = gp(a);
        for c = 1:2
            eta = gp(c);
            for d = 1:2
                zeta = gp(d);

                N = (1+sgn(:,1)*xi).*(1+sgn(:,2)*eta).*(1+sgn(:,3)*zeta)/8;

                dNref = [sgn(:,1).*(1+sgn(:,2)*eta).*(1+sgn(:,3)*zeta), ...
                    sgn(:,2).*(1+sgn(:,1)*xi).*(1+sgn(:,3)*zeta), ...
                    sgn(:,3).*(1+sgn(:,1)*xi).*(1+sgn(:,2)*eta)]/8;

                % physical gradients of the shape functions
                gradN = dNref*invJT;

                % physical coordinates of the quadrature point
                xq = N'*xyz;

                % weights are all 1 for the 2x2x2 Gauss rule
                Ke = Ke + kappa(xq(1),xq(2),xq(3))*(gradN*gradN')*detJ;

                Fe = Fe+source(xq(1),xq(2),xq(3))*N*detJ;
            end
        end
    end

    range = (e-1)*64 + (1:64);

    % 8-by-8
    [jj,ii] = meshgrid(idx,idx);

    % global row index
    I(range) = ii(:);

    % global column index
    J(range) = jj(:);

    % stiffness
    V(range) = Ke(:);

    % load vector
    F(idx) = F(idx) + Fe;
end

K = sparse(I,J,V,nnode,nnode);
uD = zeros(nnode,1);
xb = mesh.nodes(mesh.boundary,:);
uD(mesh.boundary) = dirichlet(xb(:,1),xb(:,2),xb(:,3));

% Dirichlet elimination.
A = K(mesh.free,mesh.free);
b = F(mesh.free) - K(mesh.free,mesh.boundary)*uD(mesh.boundary);

end
