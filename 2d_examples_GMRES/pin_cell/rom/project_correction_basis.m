function [P,operator_seconds] = project_correction_basis(U)
% Project once. Each shorter POD basis uses leading columns and principal blocks.
global spatial_dof Nv vel_weight
R = size(U,2);
P.X = zeros(spatial_dof,R);
P.JTU = zeros(spatial_dof,R);
for j = 1:Nv
    rows = (j-1)*spatial_dof+(1:spatial_dof);
    P.X = P.X+vel_weight(j)*U(rows,:);
    P.JTU = P.JTU+U(rows,:);
end
operator_timer = tic;
[P.KT,P.KSrho1,P.KSrho2,P.KSf1,P.KSf2,P.KA] = ...
    update_reduced_correction(U,P.JTU,P.X,R);
operator_seconds = toc(operator_timer);
end
