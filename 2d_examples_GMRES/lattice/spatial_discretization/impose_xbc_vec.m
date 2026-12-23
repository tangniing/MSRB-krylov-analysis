function bc_vec = impose_xbc_vec(bc_vec,bc_function,...
                                leg_edge,...
                                 Ny,y_center,dy)

    global poly_order
    global N_quad
    global local_dof
    global quad_x
    global quad_w
    global leg_value
    global ind_poly
    global ind_space

    for j = 1:Ny
        nodes_y = y_center(j)+0.5*dy(j)*quad_x;
        for kx = 0:poly_order
            for ky = 0:poly_order
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                record = 0;
                for qy = 1:N_quad
                    yy = nodes_y(qy);
                    record = record+...
                             bc_function(yy)*...
                             leg_edge(kx+1)*...
                             leg_value(ky+1,qy)*...
                             quad_w(qy);                            
                end
                record = 0.5*dy(j)*record;
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                ind = (j-1)*local_dof+ind_poly(kx+1,ky+1);
                bc_vec(ind) = record; 
            end
        end
    end

end