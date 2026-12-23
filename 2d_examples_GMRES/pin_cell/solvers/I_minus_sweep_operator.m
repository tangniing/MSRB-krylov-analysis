function res = I_minus_sweep_operator(rho)

global Nx
global Ny
global Nv
global spatial_dof
global vel_weight
global local_dof
global ind_space
global dx
global dy

global rho_record
global local_rhs
global DxMC
global DxML
global DxPC
global DxPR
global DyMC
global DyMB
global DyPC
global DyPT
global SigmaTotal
global SigmaScattering
global vx
global vy

res = zeros(spatial_dof,1);
sigma_s_rho = SigmaScattering*rho;
local_ind = 1:local_dof;

mflux_l = zeros(local_dof,1);
flux_r = zeros(local_dof,1);
mflux_b = zeros(local_dof,1);
flux_t = zeros(local_dof,1);
for v_ind = 1:Nv
    if ( (vx(v_ind)>=0)&&(vy(v_ind)>0) )
        for j = 1:Ny
            for i = 1:Nx  
                ind_x_start = ind_space(i,j);
                ind_x = ind_x_start+local_ind;

                % Get RHS
                if (i==1)
					mflux_l(:) = 0.0;				
                else
                    mflux_l = 0.5*dy(j)*DxML*rho_record(ind_space(i-1,j)+local_ind);
                end

                if (j==1)
					mflux_b(:) = 0.0;
                else
                    mflux_b = 0.5*dx(i)*DyMB*rho_record(ind_space(i,j-1)+local_ind);
                end

                % Compute local RHS
                local_rhs = -vx(v_ind)*mflux_l...
                            -vy(v_ind)*mflux_b...
                            +sigma_s_rho(ind_x);

                % Solve the local linear system
                rho_record(ind_x) = (0.5*vx(v_ind)*dy(j)*DxMC...
                           +0.5*vy(v_ind)*dx(i)*DyMC...
                           +SigmaTotal(ind_x,ind_x))\local_rhs;
            end
        end
    elseif ( (vx(v_ind)<0)&&(vy(v_ind)>=0) )
        for j = 1:Ny
            for i = Nx:-1:1  
                ind_x_start = ind_space(i,j);
                ind_x = ind_x_start+local_ind;

                % Get RHS
                if (i==Nx)
					flux_r(:) = 0.0;
                else
                    flux_r = 0.5*dy(j)*DxPR*rho_record(ind_space(i+1,j)+local_ind);
                end

                if (j==1)
					mflux_b(:) = 0.0;
                else
                    mflux_b = 0.5*dx(i)*DyMB*rho_record(ind_space(i,j-1)+local_ind);
                end

                % Compute local RHS
                local_rhs = -vx(v_ind)*flux_r...
                            -vy(v_ind)*mflux_b...
                            +sigma_s_rho(ind_x);

                % Solve the local linear system
                rho_record(ind_x) = (0.5*vx(v_ind)*dy(j)*DxPC...
                           +0.5*vy(v_ind)*dx(i)*DyMC...
                           +SigmaTotal(ind_x,ind_x))\local_rhs;
            end
        end
    elseif ( (vx(v_ind)<=0)&&(vy(v_ind)<0) )
        for j = Ny:-1:1
            for i = Nx:-1:1  
                ind_x_start = ind_space(i,j);
                ind_x = ind_x_start+local_ind;

                % Get RHS
                if (i==Nx)
					flux_r(:) = 0.0;
                else
                    flux_r = 0.5*dy(j)*DxPR*rho_record(ind_space(i+1,j)+local_ind);
                end

                if (j==Ny)
					flux_t(:) = 0.0;
                else
                    flux_t = 0.5*dx(i)*DyPT*rho_record(ind_space(i,j+1)+local_ind);
                end

                % Compute local RHS
                local_rhs = -vx(v_ind)*flux_r...
                            -vy(v_ind)*flux_t...
                            +sigma_s_rho(ind_x);

                % Solve the local linear system
                rho_record(ind_x) = (0.5*vx(v_ind)*dy(j)*DxPC...
                           +0.5*vy(v_ind)*dx(i)*DyPC...
                           +SigmaTotal(ind_x,ind_x))\local_rhs;
            end
        end
    else
        for j = Ny:-1:1
            for i = 1:Nx
                ind_x_start = ind_space(i,j);
                ind_x = ind_x_start+local_ind;

                % Get RHS
                if (i==1)
					mflux_l(:) = 0.0;
                else
                    mflux_l = 0.5*dy(j)*DxML*rho_record(ind_space(i-1,j)+local_ind);
                end

                if (j==Ny)
					flux_t(:) = 0.0;
                else
                    flux_t = 0.5*dx(i)*DyPT*rho_record(ind_space(i,j+1)+local_ind);
                end

                % Compute local RHS
                local_rhs = -vx(v_ind)*mflux_l...
                            -vy(v_ind)*flux_t...
                            +sigma_s_rho(ind_x);

                % Solve the local linear system
                rho_record(ind_x) = (0.5*vx(v_ind)*dy(j)*DxMC...
                           +0.5*vy(v_ind)*dx(i)*DyPC...
                           +SigmaTotal(ind_x,ind_x))\local_rhs;
            end
        end
    end
	res = res+vel_weight(v_ind)*rho_record;
end
res = rho-res;

end
