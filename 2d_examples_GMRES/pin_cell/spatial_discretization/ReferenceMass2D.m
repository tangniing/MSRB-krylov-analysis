function reference_mass_2d = ReferenceMass2D(poly_order)
    reference_mass_1d = ReferenceMass1D(poly_order);
    reference_mass_2d = kron(reference_mass_1d,reference_mass_1d);
end