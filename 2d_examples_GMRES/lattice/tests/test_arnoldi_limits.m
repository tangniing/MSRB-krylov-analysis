function test_arnoldi_limits
% No normalization at breakdown, no singular FFOM solves, and no extra A calls.
root=fileparts(fileparts(mfilename('fullpath')));
prior=path; restore=onCleanup(@() path(prior)); %#ok<NASGU>
addpath(fullfile(root,'fgmres'));
global apply_zero_initial_guess
apply_zero_initial_guess=true;
e=[1;0]; z=zeros(2,1); I=@(v)v;
[x,h,~,j]=my_fgmres(I,e,z,1e-12,4,I);
assert(j==1 && isequal(x,e) && h(2)==0);
[x,h,~,j]=my_fgmres(I,z,z,1e-12,4,I);
assert(j==0 && isequal(x,z) && h(1)==0);
[x,h,~,d,f,j,~,~,state]=msrb_fgmres_analysis(@(v)0*v,e,z,1e-12,4,[],I,{},{},{},0);
assert(j==1 && isequal(x,z) && h(2)==1 && d(1)==1 && isnan(f(2)));
assert(all(isfinite(state.V),'all'));
[fg,ff]=compute_flexible_residual(zeros(2,1),1);
assert(fg==1 && isnan(ff));
% The first square Hessenberg block is singular; GMRES still converges at step 2.
calls=0;
[x,h,~,d,f,j]=msrb_fgmres_analysis(@swap,e,z,1e-12,4,[],I,{},{},{},0);
assert(calls==2 && j==2 && isnan(f(2)) && f(3)==0 && h(3)==0);
assert(isequal(x,[0;1]) && all(abs(d(1:2)-sqrt(2))<1e-14));
opts=struct('bounds',false,'directions',false,'trajectory',false);
[x0,h0,~,d0,f0,~,~,capture,state]=msrb_fgmres_analysis(@swap,e,z,1e-12,4,[],I,{},{},{},0,opts);
assert(calls==4 && isequal(x,x0) && isequaln(h,h0));
assert(all(isnan([d0;f0])) && capture==0 && state.bound_seconds==0);
disp('ARNOLDI_LIMITS_PASSED');
    function w=swap(v)
        calls=calls+1;
        w=flipud(v);
    end
end
