% generate mass and stiff matrices on the reference element
function reference_mass = ReferenceMass1D(poly_order)

reference_mass = zeros(poly_order+1,poly_order+1);

% mass matrix on the reference element
for k=1:poly_order+1
	reference_mass(k,k) = 2./(2*k-1);
end


end
