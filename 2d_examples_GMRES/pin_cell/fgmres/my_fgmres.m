function [x,residual_history,residual_times_bnorm,j] = my_fgmres(A_fun, b, x, tol, max_iter, preconditioner_fun)
  global apply_zero_initial_guess
  n = length(x);
  m = max_iter;

  residual_history = zeros(max_iter,1);
  residual_times_bnorm = zeros(max_iter,1);

  % Initialization
  if (apply_zero_initial_guess)
	  r = b;
  else
	  r = b - A_fun(x);
  end

  r_norm = norm(r);
  b_norm = norm(b);
  initial_residual = r_norm / b_norm;
  initial_residual_bnorm = r_norm;

  V = zeros(n,m);
  V(:,1) = r/r_norm;

  % Allocate memories
  Z  = zeros(n,m);
  sn = zeros(m,1);
  cs = zeros(m,1);
  e1 = zeros(m+1,1);
  e1(1) = 1;

  residual_history(1) = initial_residual;
  residual_times_bnorm(1) = initial_residual_bnorm;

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
	% Step 1a: apply preconditioner and A
	Z(:,j) = preconditioner_fun(V(:,j));
	w = A_fun(Z(:,j));

	% Step 1b: modified Gram-Schmidt, keeping the Hessenberg matrix
	for i = 1:j     
		H(i,j) = w'*V(:, i);
		w = w - H(i,j)*V(:, i);
	end
	norm_w = norm(w);
	H(j+1,j) = norm_w;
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

%	y = H(1:j, 1:j)\beta_r(1:j);
%	x2 = x;
%  	x2 = x2 + Z(:,1:j)*y;
%	residual2 = norm(A_fun(x2)-b)/b_norm;
%	[residual residual2]

    % save the error
    residual_history(j+1) = residual;
    residual_times_bnorm(j+1) = residual_bnorm;
	fprintf("Iter: %d, Residual: %e\n",j,residual);

    if (residual<=tol)
      break;
    end
  end

  % if threshold is not reached, k = m at this point (and not m+1) 
  % calculate the result
  y = H(1:j, 1:j)\beta_r(1:j);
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
