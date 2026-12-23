function reference_gradient = ReferenceGradient1D(poly_order)
    reference_gradient = zeros(poly_order+1,poly_order+1);

    if (poly_order >= 1)
        reference_gradient(2,1) = 2.0;
    end

    if (poly_order >= 2)
        reference_gradient(3,2) = 2.0;
    end
end