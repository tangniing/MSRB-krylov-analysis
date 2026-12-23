function reduced_scattering_operator = project_scattering_operator(mat_scattering,iso_basis,rho_basis)

reduced_scattering_operator = iso_basis'*mat_scattering*rho_basis;

end
