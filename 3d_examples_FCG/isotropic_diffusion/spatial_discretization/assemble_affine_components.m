function [affine,mesh] = assemble_affine_components(nelems,model_definition)
%ASSEMBLE_AFFINE_COMPONENTS Assemble affine FEM components for 3-D Poisson.
%   [AFFINE,MESH] = ASSEMBLE_AFFINE_COMPONENTS(NELEMS) integrates the
%   parameter-independent components of the stiffness matrix in one pass.
%   For the smooth isotropic coefficient used by POI_COEFFICIENTS,
%
%       A(mu) = A0 + 10^mu1*A1.
%
%   Only the two nonzero stiffness components are assembled. Since the
%   Dirichlet data are affine in mu2, eliminating the boundary values gives
%
%       b(mu) = b00+mu2*b01+10^mu1*b10+10^mu1*mu2*b11.

if nargin < 1 || isempty(nelems)
    nelems = [30 30 30];
end

mesh = tensor_hex_mesh(nelems);
nnode = size(mesh.nodes,1);
nelem = size(mesh.elements,1);

I = zeros(64*nelem,1);
J = zeros(64*nelem,1);
V0 = zeros(64*nelem,1);
V1 = zeros(64*nelem,1);
F = zeros(nnode,1);
kappa_min = 1;
[~,source] = isotropic_coefficients(2,2);

sgn = [-1 -1 -1;
        1 -1 -1;
       -1  1 -1;
        1  1 -1;
       -1 -1  1;
        1 -1  1;
       -1  1  1;
        1  1  1];
gp = [-1 1]/sqrt(3);

for e = 1:nelem
    idx = mesh.elements(e,:);
    xyz = mesh.nodes(idx,:);

    hx = max(xyz(:,1))-min(xyz(:,1));
    hy = max(xyz(:,2))-min(xyz(:,2));
    hz = max(xyz(:,3))-min(xyz(:,3));
    detJ = hx*hy*hz/8;
    invJT = diag([2/hx,2/hy,2/hz]);

    Ke0 = zeros(8,8);
    Ke1 = zeros(8,8);
    Fe = zeros(8,1);

    for a = 1:2
        xi = gp(a);
        for c = 1:2
            eta = gp(c);
            for d = 1:2
                zeta = gp(d);

                N = (1+sgn(:,1)*xi).*(1+sgn(:,2)*eta).* ...
                    (1+sgn(:,3)*zeta)/8;

                dNref = [ ...
                    sgn(:,1).*(1+sgn(:,2)*eta).*(1+sgn(:,3)*zeta), ...
                    sgn(:,2).*(1+sgn(:,1)*xi).*(1+sgn(:,3)*zeta), ...
                    sgn(:,3).*(1+sgn(:,1)*xi).*(1+sgn(:,2)*eta)]/8;

                gradN = dNref*invJT;

                xq = N'*xyz;

                rho = (xq(1)-0.5)^2+4*(xq(2)-0.5)^2+ ...
                    (xq(3)-0.5)^2;
                g1 = sin(20*pi*rho)^2;

                grad_product = (gradN*gradN')*detJ;

                Ke0 = Ke0+kappa_min*grad_product;
                Ke1 = Ke1+g1*grad_product;
                Fe = Fe+source(xq(1),xq(2),xq(3))*N*detJ;
            end
        end
    end

    range = (e-1)*64+(1:64);
    [jj,ii] = meshgrid(idx,idx);
    I(range) = ii(:);
    J(range) = jj(:);
    V0(range) = Ke0(:);
    V1(range) = Ke1(:);
    F(idx) = F(idx)+Fe;
end

K0 = sparse(I,J,V0,nnode,nnode);
K1 = sparse(I,J,V1,nnode,nnode);
free = mesh.free;

affine.A0 = K0(free,free);
affine.A1 = K1(free,free);

boundary_xyz = mesh.nodes(mesh.boundary,:);
boundary_rho = (boundary_xyz(:,1)-0.5).^2+ ...
    4*(boundary_xyz(:,2)-0.5).^2+(boundary_xyz(:,3)-0.5).^2;
radial_mode = cos(10*pi*boundary_rho);
planar_mode = cos(10*pi*sum(boundary_xyz,2));
uD_constant = 3*radial_mode-2*planar_mode;
uD_mu2 = planar_mode-radial_mode;
affine.b00 = F(free)-K0(free,mesh.boundary)*uD_constant;
affine.b01 = -K0(free,mesh.boundary)*uD_mu2;
affine.b10 = -K1(free,mesh.boundary)*uD_constant;
affine.b11 = -K1(free,mesh.boundary)*uD_mu2;
affine.F = F;
affine.uD_constant = uD_constant;
affine.uD_mu2 = uD_mu2;
if nargin<2, model_definition=isotropic_model_definition(); end
affine.model_definition = model_definition;

% Structural checks catch assembly or indexing errors early.
symmetry0 = norm(affine.A0-affine.A0','fro')/ ...
    max(norm(affine.A0,'fro'),eps);
symmetry1 = norm(affine.A1-affine.A1','fro')/ ...
    max(norm(affine.A1,'fro'),eps);
if symmetry0 > 1e-12 || symmetry1 > 1e-12
    error('Affine stiffness components are not numerically symmetric.');
end

end
