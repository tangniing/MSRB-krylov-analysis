function DyMinus= ConstructDyMinus(DyMC,DyMB)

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
    global ind_space
    global ind_poly

    row_arr = zeros(1,2*spatial_dof);
    col_arr = zeros(1,2*spatial_dof);
    val_arr = zeros(1,2*spatial_dof);

    ind = 1;
    for i2 = 1:Ny
        for i1 = 1:Nx
            ind_start = ind_space(i1,i2);
            if (i2>1)
                ind_bot_start = ind_space(i1,i2-1); 
            end

            for k1_row = 0:poly_order
                for k2_row = 0:poly_order
                    local_ind_row = ind_poly(k1_row+1,k2_row+1);
                    ind_row = ind_start+local_ind_row;
                    for k1_col = 0:poly_order
                        for k2_col = 0:poly_order
                            local_ind_col = ind_poly(k1_col+1,k2_col+1);
                            ind_col = ind_start+local_ind_col;

                            row_arr(ind) = ind_row;
                            col_arr(ind) = ind_col;
                            val_arr(ind) = 0.5*dx(i1)*DyMC(local_ind_row,local_ind_col);
                            ind = ind+1; 
                        end
                    end  

                    if (i2>1)
                        for k1_col = 0:poly_order
                            for k2_col = 0:poly_order
                                local_ind_col = ind_poly(k1_col+1,k2_col+1);
                                ind_col = ind_bot_start+local_ind_col;
                                
                                row_arr(ind) = ind_row;
                                col_arr(ind) = ind_col;
                                val_arr(ind) = 0.5*dx(i1)*DyMB(local_ind_row,local_ind_col);
                                ind = ind+1;
                            end
                        end 
                    end
                end
            end
        end
    end
    DyMinus = sparse(row_arr(1:ind-1),col_arr(1:ind-1),val_arr(1:ind-1),spatial_dof,spatial_dof);
   
end

