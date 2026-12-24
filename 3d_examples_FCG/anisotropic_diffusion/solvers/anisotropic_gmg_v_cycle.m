function x = anisotropic_gmg_v_cycle(level,r,data)
%SANTO_GMG_V_CYCLE Recursive Galerkin V-cycle with paired Jacobi or forward/backward GS.

if level == numel(data.A)
    lower_factor = data.coarse_lower_factor;
    x = lower_factor'\(lower_factor\r);
    return;
end

A = data.A{level};

% Pair pre/post smoothing with the same weight or adjoint GS directions.
if strcmp(data.smoother,'weighted-jacobi')
    scale=data.jacobi_weight*data.diagonal_inverse{level};
    x=scale.*r;
    for sweep=2:data.smoothing_steps
        x=x+scale.*(r-A*x);
    end
else
    x=data.lower{level}\r;
    for sweep=2:data.smoothing_steps
        x=x+data.lower{level}\(r-A*x);
    end
end

prolongation = data.P{level};
coarse_residual = prolongation'*(r-A*x);
x = x+prolongation*anisotropic_gmg_v_cycle(level+1,coarse_residual,data);

for sweep = 1:data.smoothing_steps
    if strcmp(data.smoother,'weighted-jacobi')
        x=x+scale.*(r-A*x);
    else
        % A = strict_lower + upper: the equivalent backward GS update
        % needs only a strictly lower-triangular product, not a full A*x.
        x=data.upper{level}\(r-data.strict_lower{level}*x);
    end
end
end
