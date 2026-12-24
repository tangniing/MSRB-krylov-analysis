function [x,residual_history,residual_times_bnorm,j] = my_fgmres(A_fun,b,x,tol,max_iter,preconditioner_fun)
% GMRES-DSA uses the same Arnoldi and stopping rules with no ROM steps.
options=struct('bounds',false,'directions',false,'trajectory',false);
[x,residual_history,residual_times_bnorm,~,~,j] = msrb_fgmres_analysis( ...
    A_fun,b,x,tol,max_iter,[],preconditioner_fun,{},{},{},0,options);
end
