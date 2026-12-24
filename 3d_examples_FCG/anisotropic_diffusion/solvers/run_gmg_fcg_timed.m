function run = run_gmg_fcg_timed( ...
        A,b,tol,maxit,memory,gmg_data,exact_solution)

% Time GMG-FCG with the shared setup and diagnostic work excluded.

    timer = tic;
    [solution,residual_history,flag,Ainv_residual_history, ...
        Ainv_evaluation_time] = gmg_fcg_solve( ...
        A,b,tol,maxit,memory,gmg_data,zeros(size(b)),exact_solution);
    run.solve_time = toc(timer)-Ainv_evaluation_time;
    run.solution = solution;
    run.flag = flag;
    run.iterations = numel(residual_history)-1;
    run.true_relative_residual = ...
        norm(b-A*solution)/max(norm(b),eps);
    run.residual_history = residual_history(:);
    run.Ainv_residual_history = Ainv_residual_history(:);

    run.Ainv_evaluation_time = Ainv_evaluation_time;
end
