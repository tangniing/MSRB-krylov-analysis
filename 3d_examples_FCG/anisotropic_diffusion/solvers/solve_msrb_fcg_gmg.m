function run = solve_msrb_fcg_gmg(A,b,mu,U_basis,reduced_components_basis, ...
        tol,maxit,memory,exact_solution,gmg_data,fine_config)

% Two-layer action w=s+U*(U'*A*U)^{-1}*U'*(r-A*s), with the selected fine action s (weighted Jacobi by default). After the ROM steps, use GMG.
% Fine actions and residual projection are included in solve_time.

if nargin < 11, fine_config = anisotropic_fine_config(); end
basis_count = numel(U_basis);
bnorm = max(norm(b),eps);
timer = tic;

u = zeros(size(b));
r = b;
residual_history = zeros(maxit+1,1);
residual_history(1) = norm(r)/bnorm;
Ainv_residual_history = zeros(maxit+1,1);
Ainv_residual_history(1) = 1;
inexactness = NaN(maxit,1);
rom_step_history = false(maxit,1);
fcg_diagnostics = cell(maxit,1);
d_history = cell(maxit,1);
Ad_history = cell(maxit,1);
curvature_history = zeros(maxit,1);
diagnostic_time = 0;
trajectory_build_time = 0;
completed_iterations = 0;
flag = 1;

% Assemble each reduced matrix only when its ROM step is reached.
pure_rom = strcmp(fine_config.kind,'zero');
fine_setup_time = 0;
fine_data = [];
fine_application_count = 0;
gmg_application_count = 0;
fine_application_time = 0;

rom_exhausted = false;
diagnostic_timer = tic;
exact_preconditioned_residual = exact_solution-u;
initial_Ainv_norm = sqrt(max(real( ...
    exact_preconditioned_residual'*(A*exact_preconditioned_residual)),realmin));
diagnostic_time = diagnostic_time+toc(diagnostic_timer);

if residual_history(1) <= tol
    flag = 0;
end

for iteration = 1:maxit
    if flag ~= 1
        break;
    end

    % Section 4.1: a missing or vanishing correction ends the ROM phase.
    use_rom = ~rom_exhausted && iteration <= basis_count;
    if use_rom && isempty(U_basis{iteration})
        use_rom = false;
    end
    if use_rom
        if ~pure_rom
            if isempty(fine_data)
                fine_setup_timer = tic;
                fine_data = setup_anisotropic_fine(A,fine_config,gmg_data);
                fine_setup_time = toc(fine_setup_timer);
            end

            fine_timer = tic;
            s = apply_anisotropic_fine(A,r,fine_data);
            fine_application_time = fine_application_time+toc(fine_timer);
            fine_application_count = fine_application_count+1;
            if strcmp(fine_config.kind,'gmg')
                gmg_application_count = gmg_application_count+1;
            end
        end

        trajectory_timer = tic;
        reduced_A = combine_anisotropic_stiffness(reduced_components_basis{iteration},mu);
        if pure_rom
            U = U_basis{iteration};
            w = U*(reduced_A\(U'*r));
        else
            w = apply_anisotropic_correction(A,r,s,U_basis{iteration},reduced_A);
        end
        trajectory_build_time = trajectory_build_time+toc(trajectory_timer);
        if pure_rom && ~any(w)
            use_rom = false;
        end
    end
    if ~use_rom
        rom_exhausted = true;
        fine_timer = tic;
        w = apply_anisotropic_gmg(r,gmg_data);
        fine_application_time = fine_application_time+toc(fine_timer);
        fine_application_count = fine_application_count+1;
        gmg_application_count = gmg_application_count+1;
    end

    % Diagnostic the inexactness
    diagnostic_timer = tic;
    preconditioner_error = w-exact_preconditioned_residual;
    error_energy = real(preconditioner_error'*(A*preconditioner_error));
    exact_energy = real(exact_preconditioned_residual'*(A*exact_preconditioned_residual));
    inexactness(iteration) = sqrt(max(error_energy,0)/max(exact_energy,realmin));
    diagnostic_time = diagnostic_time+toc(diagnostic_timer);

    % Truncated A-orthogonalization from Algorithm 4.
    d = w;
    history_start = max(1,iteration-memory);

    for previous = history_start:iteration-1
        denominator = curvature_history(previous);

        if denominator <= 0 || ~isfinite(denominator)
            flag = 2;
            break;
        end

        beta = real(w'*Ad_history{previous})/denominator;
        d = d-beta*d_history{previous};

    end

    if flag == 2
        break;
    end

    Ad = A*d;
    curvature = real(d'*Ad);
    if curvature <= 0 || ~isfinite(curvature)
        flag = 2;
        break;
    end

    alpha = real(d'*r)/curvature;
    if ~isfinite(alpha)
        flag = 2;
        break;
    end

    if use_rom && strcmp(fine_config.kind,'zero')
        diagnostic_timer=tic;
        D=zeros(size(b,1),0); AD=zeros(size(b,1),0);
        for previous=history_start:iteration-1
            D(:,end+1)=d_history{previous}; AD(:,end+1)=Ad_history{previous};
        end
        previous_diagnostic=[];
        if iteration>1, previous_diagnostic=fcg_diagnostics{iteration-1}; end
        fcg_diagnostics{iteration}=fcg_geometry_diagnostic( ...
            A,exact_preconditioned_residual,w,d,Ad,alpha,D,AD,iteration,previous_diagnostic);
        diagnostic_time=diagnostic_time+toc(diagnostic_timer);
    end

    u = u+alpha*d;
    r = r-alpha*Ad;
    d_history{iteration} = d;
    Ad_history{iteration} = Ad;
    curvature_history(iteration) = curvature;
    completed_iterations = iteration;
    rom_step_history(iteration) = use_rom;
    residual_history(iteration+1) = norm(r)/bnorm;

    % The high-accuracy reference solution supplies A^{-1}r approximately
    % to the reference-solve tolerance.
    diagnostic_timer = tic;
    exact_preconditioned_residual = exact_solution-u;
    Ainv_residual_history(iteration+1) = sqrt(max(real( ...
        exact_preconditioned_residual'*(A*exact_preconditioned_residual)),0))/initial_Ainv_norm;
    diagnostic_time = diagnostic_time+toc(diagnostic_timer);

    if residual_history(iteration+1) <= tol
        flag = 0;
    end

    % Only the last MEMORY directions can enter the next FCG step.
    if isfinite(memory)
        expired_direction = iteration-memory;
        if expired_direction >= 1
            d_history{expired_direction} = [];
            Ad_history{expired_direction} = [];
        end
    end
end

% Stop the core timer before final residual verification.
solve_time = toc(timer)-diagnostic_time;
true_relative_residual = norm(b-A*u)/bnorm;

run.fine_setup_time = fine_setup_time;
run.fine_config = fine_config;
run.gmg_application_count = gmg_application_count;
run.fine_application_count = fine_application_count;
run.fine_application_time = fine_application_time;
run.solution = u;
run.flag = flag;
run.iterations = completed_iterations;
run.true_relative_residual = true_relative_residual;
run.residual_history = residual_history(1:completed_iterations+1);
run.Ainv_residual_history = ...
    Ainv_residual_history(1:completed_iterations+1);
run.solve_time = solve_time;
run.trajectory_build_time = trajectory_build_time;
run.inexactness = inexactness;
run.rom_step_history = rom_step_history(1:completed_iterations);
run.fcg_diagnostics = fcg_diagnostics(1:completed_iterations);
run.inexactness_evaluation_time = diagnostic_time;
end
