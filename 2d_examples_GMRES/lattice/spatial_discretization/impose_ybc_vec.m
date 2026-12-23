function bc_vec = impose_ybc_vec(bc_vec,bc_function,...
                                 leg_edge,...
                                 Nx,x_center,dx)

    global poly_order
    global N_quad
    global local_dof
    global quad_x
    global quad_w
    global leg_value
    global ind_poly
    global ind_space

    for i = 1:Nx
        nodes_x = x_center(i)+0.5*dx(i)*quad_x;
        for kx = 0:poly_order
            for ky = 0:poly_order
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                record = 0;
                for qx = 1:N_quad
                    yy = nodes_x(qx);
                    record = record+...
                             bc_function(yy)*...
                             leg_edge(ky+1)*...
                             leg_value(kx+1,qx)*...
                             quad_w(qx);                            
                end
                record = 0.5*dx(i)*record;
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                ind = (i-1)*local_dof+ind_poly(kx+1,ky+1);
                bc_vec(ind) = record; 
            end
        end
    end

end