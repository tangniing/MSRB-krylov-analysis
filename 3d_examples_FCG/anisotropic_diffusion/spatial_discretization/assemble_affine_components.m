function [affine,mesh] = assemble_affine_components(nelems)
%ASSEMBLE_AFFINE_COMPONENTS Assemble the Dal anisotropic diffusion problem once.
%   The diffusion tensor is
%
%       K(x;mu) = nu(x)*diag(1,1,1e-2),
%
%   with nu1, nu2, nu3 on the first three y-z quadrants and nu4=1 on
%   the fourth.  Consequently,
%
%       A(mu) = nu1*A1 + nu2*A2 + nu3*A3 + A4.
%
%   The parameter-dependent Gaussian load is integrated by the same
%   tensor-product 2x2x2 Gauss rule as three_dimension_poi.  Its separable
%   form permits fast one-dimensional contractions for every new mu.

mesh = tensor_hex_mesh(nelems);
nnode = size(mesh.nodes,1);
nelem = size(mesh.elements,1);

I = zeros(64*nelem,1);
J = zeros(64*nelem,1);
V = zeros(64*nelem,1);
element_regions = zeros(nelem,1,'uint8');

sgn = [-1 -1 -1;
        1 -1 -1;
       -1  1 -1;
        1  1 -1;
       -1 -1  1;
        1 -1  1;
       -1  1  1;
        1  1  1];
gp = [-1 1]/sqrt(3);

% without parameter
anisotropy = diag([1 1 1e-2]);

for e = 1:nelem
    idx = mesh.elements(e,:);
    xyz = mesh.nodes(idx,:);

    hx = max(xyz(:,1))-min(xyz(:,1));
    hy = max(xyz(:,2))-min(xyz(:,2));
    hz = max(xyz(:,3))-min(xyz(:,3));
    detJ = hx*hy*hz/8;
    invJT = diag([2/hx,2/hy,2/hz]);

    Ke = zeros(8,8);
    for a = 1:2
        xi = gp(a);
        for c = 1:2
            eta = gp(c);
            for d = 1:2
                zeta = gp(d);
                dNref = [ ...
                    sgn(:,1).*(1+sgn(:,2)*eta).*(1+sgn(:,3)*zeta), ...
                    sgn(:,2).*(1+sgn(:,1)*xi).*(1+sgn(:,3)*zeta), ...
                    sgn(:,3).*(1+sgn(:,1)*xi).*(1+sgn(:,2)*eta)]/8;
                gradN = dNref*invJT;
                Ke = Ke+(gradN*anisotropy*gradN')*detJ;
            end
        end
    end

    center = mean(xyz,1);
    if center(2) < 0.5 && center(3) < 0.5
        region = 1;
    elseif center(2) < 0.5 && center(3) >= 0.5
        region = 2;
    elseif center(2) >= 0.5 && center(3) < 0.5
        region = 3;
    else
        region = 4;
    end

    range = (e-1)*64+(1:64);
    [jj,ii] = meshgrid(idx,idx);
    I(range) = ii(:);
    J(range) = jj(:);
    V(range) = Ke(:);
    element_regions(e) = region;
end

A_components = cell(4,1);
for component = 1:4
    component_elements = find(element_regions == component);
    entries = reshape((component_elements-1)*64+(1:64),[],1);
    K_component = sparse( ...
        I(entries),J(entries),V(entries),nnode,nnode);
    A_components{component} = ...
        K_component(mesh.free,mesh.free);
end

affine.A_components = A_components;
affine.load_data = build_tensor_load_data(nelems);
affine.mesh = mesh;
affine.parameter_order = ...
    {'nu1','nu2','nu3','y01','y02','y03','sigma'};
affine.stiffness_coefficients = '[nu1 nu2 nu3 1]';

for component = 1:4
    symmetry = norm(A_components{component}-A_components{component}', ...
        'fro')/max(norm(A_components{component},'fro'),eps);
    if symmetry > 1e-12
        error('Stiffness component %d is not numerically symmetric.', ...
            component);
    end
end

end

function load_data = build_tensor_load_data(nelems)
% One-dimensional Q1 integration operators for tensor Gauss quadrature.

load_data.B = cell(3,1);
load_data.quadrature_coordinates = cell(3,1);
load_data.constant_integrals = cell(3,1);
gp = [-1 1]/sqrt(3);

for dimension = 1:3
    element_count = nelems(dimension);
    node_count = element_count+1;
    quadrature_count = 2*element_count;
    rows = zeros(2*quadrature_count,1);
    columns = zeros(2*quadrature_count,1);
    values = zeros(2*quadrature_count,1);
    coordinates = zeros(quadrature_count,1);
    entry = 0;

    for element = 1:element_count
        left = (element-1)/element_count;
        h = 1/element_count;
        for local_q = 1:2
            q = 2*(element-1)+local_q;
            xi = gp(local_q);
            coordinates(q) = left+(1+xi)*h/2;
            shape = [(1-xi)/2;(1+xi)/2];
            for local_node = 1:2
                entry = entry+1;
                rows(entry) = element+local_node-1;
                columns(entry) = q;
                values(entry) = shape(local_node)*h/2;
            end
        end
    end

    B = sparse(rows,columns,values,node_count,quadrature_count);
    load_data.B{dimension} = B;
    load_data.quadrature_coordinates{dimension} = coordinates;
    load_data.constant_integrals{dimension} = ...
        B*ones(quadrature_count,1);
end

end
