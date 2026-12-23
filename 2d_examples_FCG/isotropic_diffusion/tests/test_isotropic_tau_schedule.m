function test_isotropic_tau_schedule
root=fileparts(fileparts(mfilename('fullpath')));
old=path; cleanup=onCleanup(@() path(old)); %#ok<NASGU>
addpath(fullfile(root,'solvers'));
assert(norm(isotropic_tau_schedule(1e-3,10,3)-[1e-3 1e-2 1e-1],inf)<1e-15);
assert(norm(isotropic_tau_schedule(1e-1,.1,3)-[1e-1 1e-2 1e-3],inf)<1e-15);
assert(isequal(isotropic_tau_schedule(.01,1,3),[.01 .01 .01]));
for args={{.1,0,3},{.1,-1,3},{.1,10,2},{.1,1e-200,4}}
    failed=false;
    try, isotropic_tau_schedule(args{1}{:}); catch, failed=true; end
    assert(failed,'Invalid target schedule was accepted.');
end
c=correction_rank_config(struct('tau_rel_growth',.1),struct('kind','zero'));
assert(c.tau_rel_growth==.1);
fprintf('TAU SCHEDULE PASS: 321, 222, 123 and invalid targets.\n');
end
