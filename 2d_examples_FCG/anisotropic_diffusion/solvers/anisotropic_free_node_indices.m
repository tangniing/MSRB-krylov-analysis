function free = anisotropic_free_node_indices(nelems)
%SANTO_FREE_NODE_INDICES Return free nodes for the mixed anisotropic diffusion boundary.

node_shape = nelems(:)'+1;
[ix,iy,iz] = ndgrid(1:node_shape(1),1:node_shape(2),1:node_shape(3));
on_boundary = ix == 1 | ix == node_shape(1) | ...
    iy == 1 | iy == node_shape(2) | ...
    iz == 1 | iz == node_shape(3);
on_neumann_face = ix == node_shape(1);
dirichlet = on_boundary & ~on_neumann_face;
free = find(~dirichlet);
end
