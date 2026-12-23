function ind_space = get_spatial_index_map(Nx,Ny,poly_order)
    ind_space = zeros(Nx,Ny);
    
    for j = 1:Ny
        for i = 1:Nx
            ind_space(i,j) = (j-1)*Nx*(poly_order+1)^2+(i-1)*(poly_order+1)^2;
        end
    end
end