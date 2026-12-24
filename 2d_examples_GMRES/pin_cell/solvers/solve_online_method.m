function [rho, stats, history, absolute_history, inexactness, fom, projection_directions, rom_actions] = ...
    solve_online_method(method, rhs, tol, max_iter, operators, rho_basis, iso_basis, bounds)
if nargin<8, bounds=nargout>=5; end
rom_actions = [];
bound_seconds = 0;

% One sweep means one complete angular transport solve.
% SIDSA reuses b-A*rho as the next SI increment, so checking the true
% residual costs no extra sweep. Both GMRES methods have a final diagnostic sweep.
% Verification sweeps and their time are recorded only in diagnostic fields.
global apply_zero_initial_guess
apply_zero_initial_guess = true;
rho = zeros(size(rhs));
projection_directions = zeros(numel(rhs),0);
bnorm = norm(rhs,2);
scale = bnorm;
if scale == 0
    scale = 1;
end
sweep_count = 0;
sweep_seconds = 0;
dsa_seconds = 0;
history = nan(1,max_iter+1);
absolute_history = nan(1,max_iter+1);
inexactness = nan(1,max_iter+1);
fom = nan(1,max_iter+1);

solve_timer = tic;
diagnostic_seconds = 0;
diagnostic_sweeps = 0;
direction_capture_seconds = 0;
if strcmp(method,'sidsa')
    residual = rhs;
    iterations = 0;
    history(1) = bnorm/scale;
    absolute_history(1) = bnorm;
    while history(iterations+1) > tol && iterations < max_iter
        rho = rho + measured_dsa(residual);
        residual = rhs - measured_operator(rho);
        iterations = iterations+1;
        absolute_history(iterations+1) = norm(residual,2);
        history(iterations+1) = absolute_history(iterations+1)/scale;
    end
    solve_wall_seconds = toc(solve_timer);
else
    if bnorm == 0
        solve_wall_seconds = toc(solve_timer);
        iterations = 0;
        history(1) = 0;
        absolute_history(1) = 0;
    elseif strcmp(method,'gmres-dsa')
        % Pure GMRES-DSA: apply DSA at every iteration, without ROM bases.
        [rho, h, ah, iterations] = my_fgmres( ...
            @measured_operator,rhs,rho,tol,max_iter,@measured_dsa);
        solve_wall_seconds = toc(solve_timer);
        history(1:iterations+1) = h(1:iterations+1);
        absolute_history(1:iterations+1) = ah(1:iterations+1);
    else
        options=struct('bounds',bounds,'directions',nargout>=7,'trajectory',false);
        [rho,h,ah,ine,fh,iterations,projection_directions,direction_capture_seconds,analysis] = ...
            msrb_fgmres_analysis( ...
            @measured_operator, rhs, rho, tol, max_iter, [], ...
            @measured_dsa, operators, rho_basis, iso_basis, numel(operators),options);
        solve_wall_seconds = toc(solve_timer);
        rom_actions=analysis.rom_actions;
        bound_seconds=analysis.bound_seconds;
        history(1:iterations+1) = h(1:iterations+1);
        absolute_history(1:iterations+1) = ah(1:iterations+1);
        inexactness(1:iterations) = ine(1:iterations);
        fom(1:iterations+1) = fh(1:iterations+1);
    end

    diagnostic_timer = tic;

    % Bypass the production counters for the independent residual check.
    residual = rhs - I_minus_sweep_operator(rho);
    diagnostic_seconds = toc(diagnostic_timer);
    diagnostic_sweeps = 1;
end
stats.iterations = iterations;
stats.solve_sweeps = sweep_count;
stats.diagnostic_sweeps = diagnostic_sweeps;
stats.rhs_sweeps = 1;
stats.total_sweeps = stats.solve_sweeps+stats.rhs_sweeps;
% Wall time ends at solver return, before history export and verification.
% Bound diagnostics and optional direction capture are disjoint intervals.
stats.solve_seconds = solve_wall_seconds-bound_seconds-direction_capture_seconds;
stats.solve_wall_seconds = solve_wall_seconds;
stats.diagnostic_seconds = diagnostic_seconds;
stats.direction_capture_seconds = direction_capture_seconds;
stats.bound_seconds = bound_seconds;
stats.sweep_seconds = sweep_seconds;
stats.dsa_apply_seconds = dsa_seconds;
stats.residual_2 = norm(residual,2);
stats.relative_residual_2 = stats.residual_2/scale;
stats.residual_inf = norm(residual,inf);
stats.converged = stats.relative_residual_2 <= tol;

    function value = measured_operator(value)
        timer = tic;
        value = I_minus_sweep_operator(value);
        sweep_seconds = sweep_seconds+toc(timer);
        sweep_count = sweep_count+1;
    end

    function value = measured_dsa(value)
        timer = tic;
        value = apply_dsa_preconditioner(value);
        dsa_seconds = dsa_seconds+toc(timer);
    end
end
