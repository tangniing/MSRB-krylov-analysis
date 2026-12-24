function test_snapshot_cost_accounting
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(fullfile(root,'solvers'));
loaded=load(local_anisotropic_run('adaptive'),'result');
r=loaded.result; original=r.online.average_performance;
r.variants{1}.config.snapshot_dir=fullfile(anisotropic_results_dir(),'data');
timing=load(fullfile(r.variants{1}.config.snapshot_dir,'snapshot_matrix.mat'),'solve_times');
[a,costs]=anisotropic_account_snapshot_cost(original,r.variants);
b=anisotropic_account_snapshot_cost(a,r.variants);
assert(isequaln(a,b),'Snapshot charging must be idempotent.');
assert(abs(costs{1}.seconds-sum(timing.solve_times(:)))<1e-8);
assert(costs{1}.sample_count==numel(timing.solve_times));
assert(isequaln(a.snapshot_seconds,original.snapshot_seconds));
assert(a.snapshot_seconds(1)==0 && a.snapshot_seconds(2)==0);
assert(a.offline_seconds(3)==r.variants{1}.offline_seconds+costs{1}.seconds);
assert(isequaln(a.total_seconds,original.total_seconds) && isequaln(a.speedup_vs_cg,original.speedup_vs_cg));
% Exercise a failed CG run with positive savings independent of local machine speed.
baseline=original;
baseline.all_converged(:)=[false;true;true];
baseline.startup_seconds(:)=[0;100;500];
baseline.total_seconds(2)=baseline.total_seconds(3)+2;
baseline.total_seconds(1)=baseline.total_seconds(3)+1;
charged=anisotropic_account_snapshot_cost(baseline,r.variants);
saving=baseline.total_seconds(1)-baseline.total_seconds(3);
investment=a.offline_seconds(3);
assert(charged.N_BE_vs_gmg(3)==ceil(investment/(baseline.total_seconds(2)-baseline.total_seconds(3))));
assert(isequal(charged.startup_seconds,baseline.startup_seconds));
assert(charged.N_BE_vs_cg(3)==max(0,ceil(investment/saving)));
assert(isfinite(charged.N_BE_vs_cg(3)) && charged.N_BE_vs_cg_uses_failed_runs(3));
failed=original; failed.all_converged(3)=false;
failed=anisotropic_account_snapshot_cost(failed,r.variants);
assert(isnan(failed.N_BE_vs_cg(3)) && isnan(failed.N_BE_vs_gmg(3)));
slower=original; slower.total_seconds(3)=2*max(slower.total_seconds(1:2));
slower=anisotropic_account_snapshot_cost(slower,r.variants);
assert(isinf(slower.N_BE_vs_cg(3)) && isinf(slower.N_BE_vs_gmg(3)));
fprintf('Snapshot accounting checks passed: measured local snapshot cost, idempotence, unchanged online times, failed CG and ROM, and no-saving cases.\n');
end
