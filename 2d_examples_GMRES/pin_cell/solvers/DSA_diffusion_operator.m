%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function diffusion_operator = DSA_diffusion_operator(...
							   SigmaScattering,SigmaTotal,...
                               InvSigmaTotal,...
                               DxMinus,DxPlus,...
                               DyMinus,DyPlus,...
                               cosistent_option)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This solver actually solves the P1 equation
% \partial_x g + \sigma_a \rho = \sigma_s Source
% 1/3\partial_x \rho + \sigma_t g = 0

% cross sections
SigmaAbsorption = SigmaTotal-SigmaScattering;

% upwind operators for rho and the first order moment g
% assemble matrix for Dx with central flux and the jump term
DxCentral = 0.5*(DxPlus+DxMinus);
DxJump = DxPlus-DxMinus;
DyCentral = 0.5*(DyPlus+DyMinus);
DyJump = DyPlus-DyMinus;

if (cosistent_option)
    % consistent
    diffusion_operator_x = -1/3*DxCentral*( (SigmaTotal-0.375*DxJump)\DxCentral )...
                     -0.25*DxJump;
    [ii,jj,vv] = find(diffusion_operator_x);
    vv(abs(vv)<1e-15) = 0.0;
    diffusion_operator_x = sparse(ii,jj,vv);

    diffusion_operator_y = -1/3*DyCentral*( (SigmaTotal-0.375*DyJump)\DyCentral)...
			         -0.25*DyJump;    
    [ii,jj,vv] = find(diffusion_operator_y);
    vv(abs(vv)<1e-15) = 0.0;
    diffusion_operator_y = sparse(ii,jj,vv);

    diffusion_operator = diffusion_operator_x+diffusion_operator_y...
                    +SigmaAbsorption;
else
    % partially consistent
    diffusion_operator = -DxCentral*1/3*InvSigmaTotal*DxCentral...
                     -0.25*DxJump...
                     -DyCentral*1/3*InvSigmaTotal*DyCentral...
			         -0.25*DyJump...
			         +SigmaAbsorption;

    %{
    diffusion_operator = -DxPlus*1/3*InvSigmaTotal*DxMinus...
                     -DyPlus*1/3*InvSigmaTotal*DyMinus...
                     -0.25*DxJump...
                     -0.25*DyJump...
			         +SigmaAbsorption;
    %}
end

%max(max(abs(diffusion_operator2-diffusion_operator)))

% contribution of the jump terms, use exact integrated value here,
% one can also consider using numerical integral determined by the reference integration
%mat_g_operator_rho = -0.25*mat_D_jump;
%mat_rho_operator_g = -0.375*mat_D_jump;

% consistent
%diffusion_operator = -DxCentral*1/3*inv(mat_total_cross_section+mat_rho_operator_g)*mat_D_central...
%			         +mat_absorption_cross_section...
%				     +mat_g_operator_rho;
end
