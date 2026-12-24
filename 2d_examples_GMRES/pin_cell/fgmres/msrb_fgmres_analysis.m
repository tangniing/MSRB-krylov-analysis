function [x,residual_history,residual_times_bnorm,inexactness,fom_residual,j, ...
    projection_directions,direction_capture_seconds,iteration_state] = msrb_fgmres_analysis( ...
    A_fun,b,x,tol,max_iter,~,preconditioner_fun,operators,rho_basis,iso_basis,rom_levels,options)
% Right-preconditioned FGMRES. A diagnostic replay requests the full trajectory.
global apply_zero_initial_guess
if nargin < 12
    options = struct('bounds',nargout>=4,'directions',nargout>=7,'trajectory',nargout>=9);
end
projection_directions = [];
direction_capture_seconds = 0;
iteration_state = struct('bound_seconds',0,'rom_actions',[]);
residual_history = nan(max_iter+1,1);
residual_times_bnorm = nan(max_iter+1,1);
inexactness = nan(max_iter+1,1);
fom_residual = nan(max_iter+1,1);
if apply_zero_initial_guess
    r = b;
else
    r = b-A_fun(x);
end
beta = norm(r);
scale = norm(b);
if scale==0, scale=1; end
residual_times_bnorm(1) = beta;
residual_history(1) = beta/scale;
if options.bounds
    diagnostic_timer=tic;
    fom_residual(1)=residual_history(1);
    iteration_state.bound_seconds=toc(diagnostic_timer);
end
if options.trajectory
    iteration_state.initial_solution=x;
    iteration_state.initial_residual=r;
    iteration_state.r_norm=beta;
    iteration_state.b_norm=scale;
    iteration_state.V=zeros(numel(x),0);
    iteration_state.Z=zeros(numel(x),0);
    iteration_state.H=zeros(1,0);
    iteration_state.R=zeros(0,0);
    iteration_state.rotated_rhs=zeros(0,1);
end
j=0;
if residual_history(1)<=tol || max_iter==0, return; end

V = zeros(numel(x),max_iter+1);
Z = zeros(numel(x),max_iter);
R = zeros(max_iter+1,max_iter);
cs = zeros(max_iter,1);
sn = zeros(max_iter,1);
g = zeros(max_iter+1,1);
g(1) = beta;
V(:,1) = r/beta;
record_H = options.bounds || options.trajectory;
if record_H
    diagnostic_timer=tic;
    H=zeros(size(R));
    iteration_state.bound_seconds=iteration_state.bound_seconds+toc(diagnostic_timer);
end

for j=1:max_iter
    if j<=rom_levels
        Z(:,j)=M_preconditioner_inverse(V(:,j),operators{j},rho_basis{j},iso_basis{j});
    else
        Z(:,j)=preconditioner_fun(V(:,j));
    end
    w=A_fun(Z(:,j));
    if options.bounds
        diagnostic_timer=tic;
        inexactness(j)=norm(w-V(:,j));
        iteration_state.bound_seconds=iteration_state.bound_seconds+toc(diagnostic_timer);
    end
    for k=1:j
        R(k,j)=w'*V(:,k);
        w=w-R(k,j)*V(:,k);
    end
    h=norm(w);
    R(j+1,j)=h;
    if record_H
        diagnostic_timer=tic;
        H(1:j+1,j)=R(1:j+1,j);
        iteration_state.bound_seconds=iteration_state.bound_seconds+toc(diagnostic_timer);
    end
    for k=1:j-1
        top=cs(k)*R(k,j)+sn(k)*R(k+1,j);
        R(k+1,j)=-sn(k)*R(k,j)+cs(k)*R(k+1,j);
        R(k,j)=top;
    end
    pivot=hypot(R(j,j),h);
    if pivot==0
        % The new column adds no independent direction. Retain the previous
        % least-squares solution and its nonzero residual (unhappy breakdown).
        residual_times_bnorm(j+1)=abs(g(j));
        residual_history(j+1)=abs(g(j))/scale;
        break
    end
    cs(j)=R(j,j)/pivot;
    sn(j)=h/pivot;
    R(j,j)=cs(j)*R(j,j)+sn(j)*h;
    R(j+1,j)=0;
    g(j+1)=-sn(j)*g(j);
    g(j)=cs(j)*g(j);
    residual_times_bnorm(j+1)=abs(g(j+1));
    residual_history(j+1)=abs(g(j+1))/scale;
    if h==0, break; end
    if options.trajectory || (residual_history(j+1)>tol && j<max_iter)
        V(:,j+1)=w/h;
    end
    if residual_history(j+1)<=tol, break; end
end
k=j-(pivot==0);
if k>0, x=x+Z(:,1:k)*(R(1:k,1:k)\g(1:k)); end

% Auxiliary FFOM solves are outside the timed Krylov work.
if options.bounds
    diagnostic_timer=tic;
    for m=1:j
        fom_residual(m+1)=ffom_residual_norm(H(1:m+1,1:m),beta)/scale;
    end
    iteration_state.bound_seconds=iteration_state.bound_seconds+toc(diagnostic_timer);
end
if options.directions
    capture_timer=tic;
    levels=1:min(j,rom_levels);
    projection_directions=V(:,levels);
    iteration_state.rom_actions=Z(:,levels);
    direction_capture_seconds=toc(capture_timer);
end
if options.trajectory
    iteration_state.Z=Z(:,1:j);
    iteration_state.V=V(:,1:j+1);
    iteration_state.H=H(1:j+1,1:j);
    iteration_state.R=R(1:j,1:j);
    iteration_state.rotated_rhs=g(1:j);
end
end
