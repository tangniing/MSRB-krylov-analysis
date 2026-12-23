function source_vec = DG_integrate(source_vec,source_function)

    global poly_order
    global N_quad
    global Nx
    global Ny
    global local_dof
    global spatial_dof
    global x_center
    global y_center
    global dx 
    global dy
    global quad_x
    global quad_w
    global leg_value
    global ind_poly
    global ind_space

    for j = 1:Ny
        nodes_y = y_center(j)+0.5*dy(j)*quad_x;
        for i = 1:Nx
            nodes_x = x_center(i)+0.5*dx(i)*quad_x;
            for kx = 0:poly_order
                for ky = 0:poly_order
                    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    record = 0;
                    for qx= 1:N_quad
                        xx = nodes_x(qx);
                        for qy = 1:N_quad
                            yy = nodes_y(qy);
                            record = record+...
                                source_function(xx,yy)*...
                                leg_value(kx+1,qx)*...
                                leg_value(ky+1,qy)*...
                                quad_w(qx)*quad_w(qy);                            
                        end
                    end
                    record = 0.25*dx(i)*dy(j)*record;
                    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                    ind = ind_space(i,j)+ind_poly(kx+1,ky+1);
                    source_vec(ind) = record; 
                end
            end
        end
    end

end
