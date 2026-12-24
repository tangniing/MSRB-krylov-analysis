function test_permanent_gmg_fallback
% Empty level or zero Galerkin projection must switch now, and stay on GMG.
root=fileparts(fileparts(mfilename('fullpath')));
oldpath=path; cleanup=onCleanup(@() path(oldpath)); %#ok<NASGU>
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'));
A=diag([1 2 4]); b=[1;1;0];
gmg=struct('A',{{A}},'coarse_lower_factor',eye(3));
fine=struct('kind','zero');
for first={zeros(3,0),[0;0;1]}
    % The second level would be usable, but must never be visited.
    U={first{1},[1;0;0]};
    AR={U{1}'*A*U{1},1};
    blocks={{0,0,0,AR{1}},{0,0,0,AR{2}}};
    q=solve_msrb_fcg_gmg(A,b,ones(1,7),U,blocks,1e-12,5,2,A\b,gmg,fine);
    assert(q.flag==0 && norm(A*q.solution-b)<1e-12);
    assert(q.iterations==2 && q.gmg_application_count==2);
    assert(~any(q.rom_step_history) && all(cellfun(@isempty,q.fcg_diagnostics)));
end
disp('PERMANENT_GMG_FALLBACK_PASSED');
end
