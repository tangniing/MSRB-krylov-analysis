function [fgmres_residual, fom_residual] = compute_flexible_residual(H, beta)
% Compute the m-th step FGMRES and flexible FOM residuals from an Arnoldi H matrix.
%
% matrix_H should be the (m+1)-by-m Hessenberg matrix from the flexible
% Arnoldi relation A*Z_m = V_{m+1}*matrix_H.
%
% beta is optional. With beta = 1, the outputs are residual factors
% normalized by the initial residual norm. Use beta = norm(r0) for absolute
% residuals, or beta = norm(r0)/norm(b) for relative residuals.

  if (nargin < 2)
      beta = 1;
  end

  [row_num,col_num] = size(H);
  if (row_num ~= col_num+1)
      error('H must be an (m+1)-by-m Hessenberg matrix.');
  end

  m = col_num;
  if (m == 0)
      fgmres_residual = abs(beta);
      fom_residual = abs(beta);
      return
  end

  % FGMRES residual from Givens rotations:
  % min_y || beta*e1 - H_m*y ||.
  H_rot = H;
  cs = zeros(m,1);
  sn = zeros(m,1);
  beta_r = zeros(m+1,1);
  beta_r(1) = beta;

  for j = 1:m
      [H_rot(1:j+1,j),cs(j),sn(j)] = apply_givens_rotation(H_rot(1:j+1,j),cs,sn,j);

      beta_r(j+1) = -sn(j) * beta_r(j);
      beta_r(j)   =  cs(j) * beta_r(j);
  end
  fgmres_residual = abs(beta_r(m+1));

  % Flexible FOM residual from the Galerkin projected problem:
  % H(1:m,1:m)*y = beta*e1.
  rhs = zeros(m,1);
  rhs(1) = beta;

  y = H(1:m,1:m)\rhs;
  fom_residual = abs(H(m+1,m)*y(m));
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
  t = sqrt(v1^2 + v2^2);
  if (t == 0)
      cs = 1.0;
      sn = 0.0;
  else
      cs = v1 / t;
      sn = v2 / t;
  end
end
