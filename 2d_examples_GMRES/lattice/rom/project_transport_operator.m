function reduced_transport_operator = project_transport_operator(DxPlus,DxMinus,...
                                                                 DyPlus,DyMinus,...
                                                                 f_basis)

global Nv
global spatial_dof
global vx
global vy
global vel_weight

% Compute mat_operator*f_basis
ind = 1:spatial_dof;
if (vx(1)>0)
    reduced_transport_operator = vx(1)*f_basis(ind,:)'*DxMinus*f_basis(ind,:);
else
    reduced_transport_operator = vx(1)*f_basis(ind,:)'*DxPlus*f_basis(ind,:);
end

if (vy(1)>0)
    reduced_transport_operator = reduced_transport_operator...
                                +vy(1)*f_basis(ind,:)'*DyMinus*f_basis(ind,:);
else
    reduced_transport_operator = reduced_transport_operator...
                                +vy(1)*f_basis(ind,:)'*DyPlus*f_basis(ind,:);
end

for j = 2:Nv
    ind = (j-1)*spatial_dof+(1:spatial_dof);
    if (vx(j)>0)
        reduced_transport_operator = reduced_transport_operator...
                                    +vx(j)*f_basis(ind,:)'*DxMinus*f_basis(ind,:);
    else
        reduced_transport_operator = reduced_transport_operator...
                                    +vx(j)*f_basis(ind,:)'*DxPlus*f_basis(ind,:);
    end

    if (vy(j)>0)
        reduced_transport_operator = reduced_transport_operator...
                                    +vy(j)*f_basis(ind,:)'*DyMinus*f_basis(ind,:);
    else
        reduced_transport_operator = reduced_transport_operator...
                                    +vy(j)*f_basis(ind,:)'*DyPlus*f_basis(ind,:);
    end
end

end
