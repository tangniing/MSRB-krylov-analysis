function z = apply_anisotropic_gmg(r,data)
%APPLY_SANTO_GMG Apply one Galerkin V-cycle with the configured smoother.

z = anisotropic_gmg_v_cycle(1,r,data);
end
