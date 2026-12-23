function mat_cross_section = ConstructCrossSectionMatrix(cross_section_function)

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

    % allocate memory
    row_arr = zeros(1,local_dof*spatial_dof);
    col_arr = zeros(1,local_dof*spatial_dof);
    val_arr = zeros(1,local_dof*spatial_dof);

    ind = 1;
    % assign values
    for i2 = 1:Ny
        for i1 = 1:Nx
            ind_start = ind_space(i1,i2);
		    for k1_row = 0:poly_order
			    for k2_row = 0:poly_order
				    ind_row = ind_start+ind_poly(k1_row+1,k2_row+1);
				    for k1_col = 0:poly_order
					    for k2_col = 0:poly_order
						    ind_col = ind_start+ind_poly(k1_col+1,k2_col+1);
                            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
						    record = 0.;
						    for qx = 1:N_quad
							    xx = x_center(i1)+0.5*dx(i1)*quad_x(qx);
							    for qy = 1:N_quad
								    yy = y_center(i2)+0.5*dy(i2)*quad_x(qy);
								    record = record + 0.25*dx(i1)*dy(i2)...
												*quad_w(qx)*quad_w(qy)...
												*cross_section_function(xx,yy)...
                                                *leg_value(k1_row+1,qx)...
                                                *leg_value(k2_row+1,qy)...
                                                *leg_value(k1_col+1,qx)...
                                                *leg_value(k2_col+1,qy);
							    end % qy
						    end % qx
                            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                            row_arr(ind) = ind_row;
                            col_arr(ind) = ind_col;
                            if (abs(record)<1e-15)
                                val_arr(ind) = 0.0;
                            else
                                val_arr(ind) = record;
                            end
                            ind = ind+1;
					    end % k2_col
				    end % k1_col
			    end % k2_row
		    end % k1_row
	    end % i2
    end % i1
    mat_cross_section = sparse(row_arr,col_arr,val_arr,spatial_dof,spatial_dof);
end
