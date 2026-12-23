function reduced_total_operator = project_total_operator(mat_total,f_basis)

global Nv
global spatial_dof

ind = 1:spatial_dof;
reduced_total_operator = f_basis(ind,:)'*mat_total*f_basis(ind,:);

for j = 2:Nv
    ind = (j-1)*spatial_dof+(1:spatial_dof);
    reduced_total_operator = reduced_total_operator...
                            +f_basis(ind,:)'*mat_total*f_basis(ind,:);
end
