function [x,residual,flag,Ainv_residual,Ainv_evaluation_time] = ...
        gmg_fcg_solve( ...
        A,b,tol,maxit,memory,gmg_data,x0,exact_solution)

%GMG_FCG_SOLVE Flexible CG using one GMG V-cycle at every iteration.

    if nargin < 7 || isempty(x0)
        x = zeros(size(b));
        zero_initial_guess = true;
    else
        x = x0;
        zero_initial_guess = ~any(x0(:));
    end
    if zero_initial_guess
        r = b;
    else
        r = b-A*x;
    end
    bnorm = max(norm(b),eps);
    residual = zeros(maxit+1,1);
    residual(1) = norm(r)/bnorm;
    d_history = cell(maxit,1);
    Ad_history = cell(maxit,1);
    flag = 1;
    completed_iterations = 0;

    Ainv_timer = tic;

    exact_preconditioned_residual = exact_solution-x;
    initial_Ainv_norm = sqrt(max(real(exact_preconditioned_residual'*(A*exact_preconditioned_residual)),realmin));
    Ainv_residual = zeros(maxit+1,1);
    Ainv_residual(1) = 1;

    Ainv_evaluation_time = toc(Ainv_timer);

    if residual(1) <= tol
        residual = residual(1);
        Ainv_residual = Ainv_residual(1);
        flag = 0;
        return;
    end

    for iteration = 1:maxit
        w = apply_isotropic_gmg(r,gmg_data);

        d = w;

        if iteration > 1
            history_start = max(1,iteration-memory);

            for previous = history_start:iteration-1
                dk = d_history{previous};
                Adk = Ad_history{previous};
                denominator = dk'*Adk;

                if denominator <= 0
                    flag = 2;
                    break;
                end

                d = d-(w'*Adk/denominator)*dk;
            end

            if flag == 2
                break;
            end
        end

        Ad = A*d;
        curvature = d'*Ad;

        if curvature <= 0
            flag = 2;
            break;
        end

        alpha = (d'*r)/curvature;
        x = x+alpha*d;
        r = r-alpha*Ad;
        d_history{iteration} = d;
        Ad_history{iteration} = Ad;
        completed_iterations = iteration;
        residual(iteration+1) = norm(r)/bnorm;

        Ainv_timer = tic;
        solution_error = exact_solution-x;
        Ainv_residual(iteration+1) = sqrt(max(real(solution_error'*(A*solution_error)),0))/initial_Ainv_norm;
        Ainv_evaluation_time = Ainv_evaluation_time+toc(Ainv_timer);

        if residual(iteration+1) <= tol
            flag = 0;
            break;
        end
    end

    residual = residual(1:completed_iterations+1);
    Ainv_residual = Ainv_residual(1:completed_iterations+1);
end
