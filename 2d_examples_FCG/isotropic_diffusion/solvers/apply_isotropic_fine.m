function s = apply_isotropic_fine(A,r,data)
% Apply GMG, identity, zero (pure ROM), or fixed weighted Jacobi sweeps.
if strcmp(data.kind,'gmg')
    s = apply_isotropic_gmg(r,data.gmg);
elseif strcmp(data.kind,'identity')
    s = r;
elseif strcmp(data.kind,'zero')
    s = zeros(size(r),'like',r);
else
    s = data.scale.*r;
    for sweep = 2:data.steps
        s = s+data.scale.*(r-A*s);
    end
end
end
