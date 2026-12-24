function test_adaptive_only_workflow(artifact_dir)
% End-to-end check of a single adaptive basis set with both timing baselines.
root=fileparts(fileparts(mfilename('fullpath')));
oldpath=path; path_cleanup=onCleanup(@() path(oldpath));
addpath(root,fullfile(root,'solvers'),fullfile(root,'spatial_discretization'),fullfile(root,'materials'));
work=tempname; mkdir(work); work_cleanup=onCleanup(@() rmdir(work,'s'));
snapshot_dir=fullfile(work,'snapshots'); mkdir(snapshot_dir);
nelems=[10 10 10]; ntrain=12;
[affine,mesh]=assemble_affine_components(nelems);
mu=sample_anisotropic_training_parameters(ntrain,10086);
parameters=[(1:ntrain)',mu]; snapshots=zeros(size(mesh.nodes,1),ntrain); flags=zeros(ntrain,1);
solve_times=zeros(ntrain,1);
for sample=1:ntrain
    [A,b]=assemble_anisotropic_system(affine,mu(sample,:));
    snapshot_timer=tic; snapshots(mesh.free,sample)=A\b;
    solve_times(sample)=toc(snapshot_timer);
end
save(fullfile(snapshot_dir,'snapshot_matrix.mat'),'snapshots','parameters','nelems','flags','solve_times');
config=struct('nelems',nelems,'snapshot_dir',snapshot_dir,'output_root',work, ...
    'ntest',2,'tol',1e-9,'reference_tol',1e-12,'validation_sample_count',3, ...
    'tau_rel',0.3,'tau_rel_growth',1,'online_log_stride',10,'gmg_smoother','weighted-jacobi');
r=run_entry(root,config);
assert(strcmp(r.task,'test_adaptive'));
assert(numel(r.variants)==1 && strcmp(r.variants{1}.label,'ROM-adaptive'));
assert(strcmp(r.config.update_mode,'adaptive'));
assert(~isfield(r.config,'loose_pod_tolerance') && ~isfield(r.config,'tight_pod_tolerance'));
assert(strcmp(r.config.gmg_smoother,'weighted-jacobi'));
assert(isequal(r.online.names,{'CG','GMG-FCG','ROM-adaptive'}));
assert(isequal(size(r.online.runs),[2 3]));
assert(height(r.online.performance)==6 && all(r.online.performance.converged));
assert(all(r.variants{1}.offline_costs.target_checked));
assert(numel(r.variants{1}.basis_files)==3 && all(cellfun(@isfile,r.variants{1}.basis_files)));
for level=1:numel(r.variants{1}.basis_files)
    basis=load(r.variants{1}.basis_files{level},'rank_selection');
    d=basis.rank_selection;
    assert(strcmp(d.energy_evaluator,'cholesky-captured-energy'));
    assert(d.verification_count==0 && d.verification_seconds==0);
    accepted=all(d.energy_captures(d.candidate_ranks,:)>=(1-d.tau_rel^2)*d.error_energies,2);
    assert(accepted(end) && ~any(accepted(1:end-1)));
end
assert(~isfolder(fullfile(r.output_dir,'ROM-loose')) && ~isfolder(fullfile(r.output_dir,'ROM-tight')));
assert(numel(r.online.basis_load_seconds)==1);
assert(isfile(r.worklog.pdf) && isfile(r.worklog.txt));
for folder={r.offline_output_dir,r.online_output_dir}
    assert(isfile(fullfile(folder{1},'workflow.pdf')));
    transcript=fileread(fullfile(folder{1},'workflow.txt'));
    assert(contains(transcript,'[1/2] offline_msrb_fcg') && contains(transcript,'[2/2] online_msrb_fcg'));
end
assert(startsWith(r.worklog.pdf,fullfile(work,'offline-results','worklogs','worklog_run_ad_msrb_fcg_')));
assert(startsWith(r.offline_output_dir,fullfile(work,'offline-results')));
assert(startsWith(r.online_output_dir,fullfile(work,'online-results')));
assert(all(startsWith(r.variants{1}.basis_files,r.offline_output_dir)));
assert(isfile(fullfile(r.offline_output_dir,'offline_cost_percent.csv')));
if nargin>0
    if ~isfolder(artifact_dir), mkdir(artifact_dir); end
    copyfile(r.worklog.pdf,fullfile(artifact_dir,'adaptive_worklog.pdf'));
    copyfile(r.worklog.txt,fullfile(artifact_dir,'adaptive_worklog.txt'));
end
assert(~isnan(r.online.average_performance.N_BE_vs_cg(3)));
assert(isfile(fullfile(r.output_dir,'table10_online.csv')));
assert(isfile(fullfile(r.offline_output_dir,'table9_offline_costs.csv')));
[~,run_name]=fileparts(r.output_dir);
assert(isfile(fullfile(work,'plot',run_name,'figure6_residual_energy.png')));
assert(isfile(fullfile(work,'plot',run_name,'pareto_storage_time.png')));
h=readtable(fullfile(r.output_dir,'online_iteration_history.csv'));
assert(height(h)==sum(cellfun(@(q) numel(q.residual_history),r.online.runs),'all'));
assert(numel(unique(h.method))==3 && any(strcmp(h.phase,'ROM')) && any(strcmp(h.phase,'GMG')));
saved=load(fullfile(r.output_dir,'workflow_summary.mat'),'result');
assert(isequaln(saved.result.online.performance,r.online.performance));

% The selector comparison has an offline transcript and never schedules online solves.
selector=run_selector(root,config);
assert(~isfield(selector,'online') && ~isfolder(fullfile(selector.output_dir,'online-results')));
assert(isfile(fullfile(selector.output_dir,'workflow.pdf')));
assert(isfile(fullfile(selector.variants{1}.config.output_dir,'workflow.pdf')));
assert(contains(fileread(fullfile(selector.output_dir,'workflow.txt')),'Run completed.'));

% A failed reference must leave the trained basis and offline checkpoint intact.
config.output_root=fullfile(work,'reference-failure'); config.reference_maxit=1;
failed=false;
try
    run_entry(root,config);
catch err
    assert(contains(err.message,'Reference sample 1 failed'),err.message);
    failed=true;
end
assert(failed);
f=dir(fullfile(config.output_root,'offline-results','run_ad_msrb_fcg_*','workflow_summary.mat')); assert(numel(f)==1);
saved=load(fullfile(f.folder,f.name),'result');
assert(~isfield(saved.result,'online') && numel(saved.result.variants)==1);
assert(all(cellfun(@isfile,saved.result.variants{1}.basis_files)));
assert(isfile(fullfile(f.folder,'workflow.pdf')));
assert(contains(fileread(fullfile(f.folder,'workflow.txt')),'Run failed:'));
assert(isfile(saved.result.worklog.pdf) && contains(fileread(saved.result.worklog.txt),'Run failed:'));
if nargin>0
    copyfile(saved.result.worklog.pdf,fullfile(artifact_dir,'adaptive_failure_worklog.pdf'));
end
fprintf('PASS: adaptive-only training/loading, three online methods, logs/tables/figures, convergence, break-even and offline checkpoint on reference failure.\n');
end

function result=run_selector(root,santo_cholesky_overrides)
run(fullfile(root,'run_direct_vs_incremental.m'));
result=santo_cholesky_result;
end

function result=run_entry(root,santo_test_adaptive_overrides)
run(fullfile(root,'run_ad_msrb_fcg.m'));
result=santo_test_adaptive_result;
end
