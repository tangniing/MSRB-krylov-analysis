function [x,residual_history,residual_times_bnorm,inexactness,fom_residual,j,projection_directions,direction_capture_seconds,iteration_state] = msrb_fgmres_analysis(...
                                            A_fun, b, x, tol, max_iter,...
                                            SigmaScattering,...
                                            preconditioner_fun, ...
                                            pod_cor_operator_gmres_tar_list,...
                                            rho_cor_basis_gmres_tar_list,...
                                            iso_cor_basis_gmres_tar_list,...
                                            total_aware_level_rom)
  global apply_zero_initial_guess
  global spatial_dof
  projection_directions = zeros(length(x),0);
  direction_capture_seconds = 0;
  n = length(x);
  m = max_iter;

  % The optional ninth output supports independent checks after the solve.
  % It does not apply A or change the iteration/stopping criterion.
  iteration_state = struct();
  if nargout >= 9
      iteration_state.initial_solution = x;
      iteration_state.Z = zeros(n,0);
      iteration_state.V = zeros(n,0);
      iteration_state.H = zeros(1,0);
      iteration_state.R = zeros(0,0);
      iteration_state.rotated_rhs = zeros(0,1);
  end

  residual_history = zeros(max_iter+1,1);
  residual_times_bnorm = zeros(max_iter+1,1);
  fom_residual = zeros(max_iter+1,1);
  inexactness = zeros(max_iter+1,1);
  H = zeros(max_iter+1,max_iter);
  H_arnoldi = zeros(max_iter+1,max_iter);

  % Initialization
  if (apply_zero_initial_guess)
      r = b; 
  else
      r = b - A_fun(x);
  end

  r_norm = norm(r);
  b_norm = norm(b);
  if nargout >= 9
      iteration_state.initial_residual = r;
      iteration_state.r_norm = r_norm;
      iteration_state.b_norm = b_norm;
  end
  initial_residual = r_norm / b_norm;
  initial_residual_bnorm = r_norm;

  V = zeros(n,m+1);
  V(:,1) = r/r_norm;

  % Allocate memories
  Z = zeros(n,m);
  sn = zeros(m,1);
  cs = zeros(m,1);
  e1 = zeros(m+1,1);
  e1(1) = 1;

  residual_history(1) = initial_residual;
  residual_times_bnorm(1) = initial_residual_bnorm;
  fom_residual(1) = initial_residual;

  fprintf("Iter: 0, Residual: %e\n",initial_residual);

  if (initial_residual<=tol)
	  j = 0;
	return	
  end

  % Note: this is not the beta scalar in section "The method" above but
  % the beta scalar multiplied by e1
  beta_r = r_norm*e1;
  for j = 1:max_iter
    % Step 1: Arnoldi

	% ************ Step 1a: apply preconditioner and A ********************
    if (j<=total_aware_level_rom)
        if nargout >= 7
            % Capture only the ROM directions actually used, for later diagnostics.
            capture_timer = tic;
            projection_directions(:,j) = V(:,j);
            direction_capture_seconds = direction_capture_seconds+toc(capture_timer);
        end
        pod_cor_operator = pod_cor_operator_gmres_tar_list{j};
        rho_cor_basis = rho_cor_basis_gmres_tar_list{j};
        iso_cor_basis = iso_cor_basis_gmres_tar_list{j};

        Z(:,j) = M_preconditioner_inverse(...
            V(:,j),...
            pod_cor_operator,...
            rho_cor_basis,...
            iso_cor_basis);
    else
	    Z(:,j) = preconditioner_fun(V(:,j));
    end
    w = A_fun(Z(:,j));
    inexactness(j) = norm(w-V(:,j),2);

    % *********************************************************************
    % Step 1b: modified Gram-Schmidt, keeping the Hessenberg matrix
    for i = 1:j     
      H(i,j) = w'*V(:, i);
      w = w - H(i,j)*V(:, i);
    end
    norm_w = norm(w);
    H(j+1,j) = norm_w;
    H_arnoldi(1:j+1,j) = H(1:j+1,j);
    V(:,j+1) = w/norm_w;

    % Step 1c: Givens rotation to solve the minimization problem in GMRES, s.t.
    % we know the norm of the current residual

    % Eliminate the last element in H ith row and update the rotation matrix
    [H(1:j+1,j),cs(j),sn(j)] = apply_givens_rotation(H(1:j+1,j),cs,sn,j);

    % update the residual vector
    beta_r(j+1) = -sn(j) * beta_r(j);
    beta_r(j)   =  cs(j) * beta_r(j);
    residual    = abs(beta_r(j+1))/b_norm;
    residual_bnorm = abs(beta_r(j+1));

    % save the error
    residual_history(j+1) = residual;
    residual_times_bnorm(j+1) = residual_bnorm;

    rhs_fom = zeros(j,1);
    rhs_fom(1) = r_norm;
    y_fom = H_arnoldi(1:j,1:j)\rhs_fom;
    fom_residual(j+1) = abs(H_arnoldi(j+1,j)*y_fom(j))/b_norm;
    fprintf("==============================\n");
	  fprintf("Iter: %d, FGMRES Residual: %e\n",j,residual);
    fprintf("Iter: %d, FFOM Residual: %e,inexactness: %e\n",j,fom_residual(j+1),inexactness(j));
    fprintf("diff FFOM-FGMRES: %.16e\n", fom_residual(j+1)-residual);
    fprintf("==============================\n");
    if (residual<=tol)
      break;
    end
  end

  % if threshold is not reached, k = m at this point (and not m+1) 
  % calculate the result
  y = H(1:j, 1:j)\beta_r(1:j);
  if nargout >= 9
      iteration_state.Z = Z(:,1:j);
      iteration_state.V = V(:,1:j+1);
      iteration_state.H = H_arnoldi(1:j+1,1:j);
      iteration_state.R = H(1:j,1:j);
      iteration_state.rotated_rhs = beta_r(1:j);
  end
  x = x + Z(:,1:j)*y;

end

%---------------------------------------------------------------------%
%                  Applying Givens Rotation to H col                  %
%---------------------------------------------------------------------%
function [h, cs_k, sn_k] = apply_givens_rotation(h, cs, sn, k)
  % apply for ith column
  for i = 1:k-1
    temp   =  cs(i) * h(i) + sn(i) * h(i + 1);
    h(i+1) = -sn(i) * h(i) + cs(i) * h(i + 1);
    h(i)   = temp;
  end

  % update the next sin cos values for rotation
  [cs_k, sn_k] = givens_rotation(h(k), h(k + 1));

  % eliminate H(i + 1, i)
  h(k) = cs_k * h(k) + sn_k * h(k + 1);
  h(k + 1) = 0.0;
end

%%----Calculate the Givens rotation matrix----%%
function [cs, sn] = givens_rotation(v1, v2)
%  if (v1 == 0)
%    cs = 0;
%    sn = 1;
%  else
    t = sqrt(v1^2 + v2^2);

%    cs = abs(v1) / t;
%    sn = cs * v2 / v1;
    cs = v1 / t;  % see http://www.netlib.org/eispack/comqr.f
    sn = v2 / t;

%  end
end
