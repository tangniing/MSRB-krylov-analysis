function prolongation = build_anisotropic_prolongation( ...
        fine_nelems,coarse_nelems)

%BUILD_SANTO_PROLONGATION Build the free-node trilinear prolongation.

Px = build_full_linear_prolongation_1d( ...
    fine_nelems(1),coarse_nelems(1));
Py = build_full_linear_prolongation_1d( ...
    fine_nelems(2),coarse_nelems(2));
Pz = build_full_linear_prolongation_1d( ...
    fine_nelems(3),coarse_nelems(3));
full_prolongation = kron(Pz,kron(Py,Px));
fine_free = anisotropic_free_node_indices(fine_nelems);
coarse_free = anisotropic_free_node_indices(coarse_nelems);
prolongation = full_prolongation(fine_free,coarse_free);
end
