function [x,residual,flag,Ainv_residual,Ainv_evaluation_time] = ...
        cg_solve(A,b,tol,maxit,x0,A_decomposition,exact_solution)

%CG_SOLVE Conjugate-gradient method for a symmetric positive-definite A.
%   residual(k+1) is ||r_k||/||b||, including the initial residual.
%   AINV_RESIDUAL(k+1) is the relative A^(-1)-norm residual.

if nargin < 3 || isempty(tol)
    tol = 1e-10; 
end

if nargin < 4 || isempty(maxit)
    maxit = min(1000,size(A,1)); 
end

if nargin < 5 || isempty(x0)
    x0 = zeros(size(b));
    zero_initial_guess = true;
else
    zero_initial_guess = ~any(x0(:));
end

compute_Ainv_residual = nargout >= 4;
Ainv_residual = [];
Ainv_evaluation_time = 0;
has_exact_solution = nargin >= 7 && ~isempty(exact_solution);
if compute_Ainv_residual && ~has_exact_solution && ...
        (nargin < 6 || isempty(A_decomposition))
    A_decomposition = decomposition(A);
end

x = x0;
if zero_initial_guess
    r = b;
else
    r = b-A*x;
end
p = r;

% r'*r = norm(r)^2
rr = r'*r;
bnorm = max(norm(b),eps);
residual = zeros(maxit+1,1);
residual(1) = sqrt(rr)/bnorm;
if compute_Ainv_residual
    Ainv_timer = tic;
    if has_exact_solution
        exact_preconditioned_residual = exact_solution-x;
    else
        exact_preconditioned_residual = A_decomposition\r;
        exact_solution = x+exact_preconditioned_residual;
    end
    initial_Ainv_norm = sqrt(max( ...
        real(exact_preconditioned_residual'*(A*exact_preconditioned_residual)),realmin));
    Ainv_residual = zeros(maxit+1,1);
    Ainv_residual(1) = 1;
    Ainv_evaluation_time = toc(Ainv_timer);
end

% initial flag
flag = 1;

% check for convergence on initial guess
if residual(1) <= tol
    residual = residual(1);
    if compute_Ainv_residual
        Ainv_residual = Ainv_residual(1);
    end
    flag = 0;
    return;
end

for k = 1:maxit
    Ap = A*p;
    curvature = p'*Ap;

    if curvature <= 0
        flag = 2;
        residual = residual(1:k);
        if compute_Ainv_residual
            Ainv_residual = Ainv_residual(1:k);
        end
        warning('CG stopped: non-positive curvature at iteration %d.',k);
        return;
    end

    alpha = rr/curvature;
    x = x+alpha*p;
    r = r-alpha*Ap;

    rrnew = r'*r;
    residual(k+1) = sqrt(rrnew)/bnorm;
    if compute_Ainv_residual
        Ainv_timer = tic;
        solution_error = exact_solution-x;
        Ainv_residual(k+1) = sqrt(max(real( ...
            solution_error'*(A*solution_error)),0)) ...
            /initial_Ainv_norm;
        Ainv_evaluation_time = Ainv_evaluation_time+toc(Ainv_timer);
    end

    if residual(k+1) <= tol
        residual = residual(1:k+1);
        if compute_Ainv_residual
            Ainv_residual = Ainv_residual(1:k+1);
        end
        flag = 0;
        return;
    end

    p = r+(rrnew/rr)*p;
    rr = rrnew;

end
end
