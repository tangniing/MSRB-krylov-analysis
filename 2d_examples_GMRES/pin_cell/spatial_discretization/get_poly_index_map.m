function ind_poly = get_poly_index_map(poly_order)
    ind_poly = zeros((poly_order+1)^2,(poly_order+1)^2);
    
    ind = 1;
    for kx = 0:poly_order
        for ky = 0:poly_order
            ind_poly(kx+1,ky+1) = ind;
            ind = ind+1;
        end
    end
end