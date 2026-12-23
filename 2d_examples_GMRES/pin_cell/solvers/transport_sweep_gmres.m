function f = transport_sweep_gmres(f,...
                    sigma_s_rho,...
                    source_vec,...
                    local_rhs,...
                    DxMC,DxML,... 
                    DxPC,DxPR,...
                    DyMC,DyMB,...
                    DyPC,DyPT,...
                    SigmaTotal,...
                    vx,vy, ...
                    lbc_vec,rbc_vec,...
                    bbc_vec,tbc_vec)

global Nx
global Ny
global Nv
global spatial_dof
global local_dof
global ind_space
global dx
global dy

mflux_l = zeros(local_dof,1);
mflux_b = zeros(local_dof,1);
flux_r  = zeros(local_dof,1);
flux_t  = zeros(local_dof,1);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
local_ind = 1:local_dof;
for v_ind = 1:Nv
    ind_v_start = (v_ind-1)*spatial_dof;
    if ( (vx(v_ind)>=0)&&(vy(v_ind)>0) )
        for j = 1:Ny
            for i = 1:Nx  
                ind_x_start = ind_space(i,j);
                ind_f = ind_x_start+ind_v_start+local_ind;
                ind_x = ind_x_start+local_ind;

                % Get RHS
                if (i==1)
                    mflux_l(:) = 0.0; 
                else
                    mflux_l = 0.5*dy(j)*DxML*f(ind_v_start+ind_space(i-1,j)+local_ind);
                end

                if (j==1)
                    mflux_b(:) = 0.0; 
                else
                    mflux_b = 0.5*dx(i)*DyMB*f(ind_v_start+ind_space(i,j-1)+local_ind);
                end

                % Compute local RHS
                local_rhs = -vx(v_ind)*mflux_l...
                            -vy(v_ind)*mflux_b...
                            +sigma_s_rho(ind_x);

                % Solve the local linear system
                f(ind_f) = (0.5*vx(v_ind)*dy(j)*DxMC...
                           +0.5*vy(v_ind)*dx(i)*DyMC...
                           +SigmaTotal(ind_x,ind_x))\local_rhs;
            end
        end
    elseif ( (vx(v_ind)<0)&&(vy(v_ind)>=0) )
        for j = 1:Ny
            for i = Nx:-1:1  
                ind_x_start = ind_space(i,j);
                ind_f = ind_x_start+ind_v_start+local_ind;
                ind_x = ind_x_start+local_ind;

                % Get RHS
                if (i==Nx)
                    flux_r(:) = 0.0; 
                else
                    flux_r = 0.5*dy(j)*DxPR*f(ind_v_start+ind_space(i+1,j)+local_ind);
                end

                if (j==1)
					mflux_b(:) = 0.0;
                else
                    mflux_b = 0.5*dx(i)*DyMB*f(ind_v_start+ind_space(i,j-1)+local_ind);
                end

                % Compute local RHS
                local_rhs = -vx(v_ind)*flux_r...
                            -vy(v_ind)*mflux_b...
                            +sigma_s_rho(ind_x);

                            %+Sigma_s(ind_x,ind_x)*rho(ind_x);

                % Solve the local linear system
                f(ind_f) = (0.5*vx(v_ind)*dy(j)*DxPC...
                           +0.5*vy(v_ind)*dx(i)*DyMC...
                           +SigmaTotal(ind_x,ind_x))\local_rhs;
            end
        end
    elseif ( (vx(v_ind)<=0)&&(vy(v_ind)<0) )
        for j = Ny:-1:1
            for i = Nx:-1:1  
                ind_x_start = ind_space(i,j);
                ind_f = ind_x_start+ind_v_start+local_ind;
                ind_x = ind_x_start+local_ind;

                % Get RHS
                if (i==Nx)
                    flux_r(:) = 0.0; 
                else
                    flux_r = 0.5*dy(j)*DxPR*f(ind_v_start+ind_space(i+1,j)+local_ind);
                end

                if (j==Ny)
                    flux_t(:) = 0.0; 
                else
                    flux_t = 0.5*dx(i)*DyPT*f(ind_v_start+ind_space(i,j+1)+local_ind);
                end

                % Compute local RHS
                local_rhs = -vx(v_ind)*flux_r...
                            -vy(v_ind)*flux_t...
                            +sigma_s_rho(ind_x);

                % Solve the local linear system
                f(ind_f) = (0.5*vx(v_ind)*dy(j)*DxPC...
                           +0.5*vy(v_ind)*dx(i)*DyPC...
                           +SigmaTotal(ind_x,ind_x))\local_rhs;
            end
        end
    else
        for j = Ny:-1:1
            for i = 1:Nx
                ind_x_start = ind_space(i,j);
                ind_f = ind_x_start+ind_v_start+local_ind;
                ind_x = ind_x_start+local_ind;

                % Get RHS
                if (i==1)
                    mflux_l(:) = 0.0;
                else
                    mflux_l = 0.5*dy(j)*DxML*f(ind_v_start+ind_space(i-1,j)+local_ind);
                end

                if (j==Ny)
                    flux_t(:) = 0.0; 
                else
                    flux_t = 0.5*dx(i)*DyPT*f(ind_v_start+ind_space(i,j+1)+local_ind);
                end

                % Compute local RHS
                local_rhs = -vx(v_ind)*mflux_l...
                            -vy(v_ind)*flux_t...
                            +sigma_s_rho(ind_x);

                % Solve the local linear system
                f(ind_f) = (0.5*vx(v_ind)*dy(j)*DxMC...
                           +0.5*vy(v_ind)*dx(i)*DyPC...
                           +SigmaTotal(ind_x,ind_x))\local_rhs;
            end
        end

    end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
end % end for the function
