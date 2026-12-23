function result = measure_online_projection(directions,bases,sample,sigma_s,sigma_a)
% Diagnose the first three actually used TAR spaces after the online solve.
% A z_j = v_j, delta_f_j = T^{-1} S z_j (homogeneous inflow).
% Thus (T-S P) delta_f_j = S v_j, consistent with offline snapshots.
global spatial_dof Nv local_dof SigmaScattering SigmaTotal
global DxMC DxML DxPC DxPR DyMC DyMB DyPC DyPT vx vy
reference_tol = 1e-12;
reference_max_iter = 200;
result = table(repmat(sample,3,1),repmat(sigma_s,3,1),repmat(sigma_a,3,1), ...
    (1:3)',false(3,1),nan(3,1),nan(3,1),nan(3,1),nan(3,1), ...
    false(3,1),zeros(3,1),zeros(3,1),repmat(reference_tol,3,1), ...
    'VariableNames',{'sample','sigma_s','sigma_a','level','evaluated','rank', ...
    'relative_projection_error','reference_norm','reference_relative_residual', ...
    'reference_converged','diagnostic_sweeps','diagnostic_seconds','reference_tolerance'});

for level = 1:min([3,size(directions,2),numel(bases)])
    timer = tic;
    [z,stats] = solve_online_method('gmres-dsa',directions(:,level), ...
        reference_tol,reference_max_iter,{},{},{});
    result.rank(level) = size(bases{level},2);
    result.reference_relative_residual(level) = stats.relative_residual_2;
    result.reference_converged(level) = stats.converged;

    % No physical RHS was constructed in this reference solve.
    result.diagnostic_sweeps(level) = stats.solve_sweeps+stats.diagnostic_sweeps;
    if stats.converged
        f = transport_sweep_gmres(zeros(spatial_dof*Nv,1), ...
            SigmaScattering*z,[],zeros(local_dof,1), ...
            DxMC,DxML,DxPC,DxPR,DyMC,DyMB,DyPC,DyPT, ...
            SigmaTotal,vx,vy,[],[],[],[]);
        result.diagnostic_sweeps(level) = result.diagnostic_sweeps(level)+1;
        result.reference_norm(level) = norm(f,2);
        result.relative_projection_error(level) = relative_projection_error(f,bases{level});
        result.evaluated(level) = true;
    else
        warning('project:ReferenceNotConverged', ...
            'Sample %d level %d reference residual %.3e exceeds %.3e; error remains NaN.', ...
            sample,level,stats.relative_residual_2,reference_tol);
    end
    result.diagnostic_seconds(level) = toc(timer);
end
end
