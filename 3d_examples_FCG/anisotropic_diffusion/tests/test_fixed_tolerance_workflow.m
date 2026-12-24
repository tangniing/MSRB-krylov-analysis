function test_fixed_tolerance_workflow(artifact_dir)
% Exercise the actual entry, nonuniform POD cutoffs, loading and online costs.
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
    'pod_tolerances',[0.2,0.08,0.02],'ntest',2,'tol',1e-9,'reference_tol',1e-12, ...
    'validation_sample_count',3,'online_log_stride',10);
r=run_entry(root,config);
assert(strcmp(r.task,'fixed_tolerance') && strcmp(r.config.update_mode,'fixed'));
assert(r.config.total_aware_level==3 && r.config.memory==2);
assert(numel(r.variants)==1 && numel(r.online.basis_load_seconds)==1);
assert(isequal(r.online.names,{'CG','GMG-FCG','ROM-fixed'}));
assert(~isfolder(fullfile(r.output_dir,'ROM-adaptive')));
costs=r.variants{1}.offline_costs;
assert(isequal(costs.fixed_pod_tolerance,config.pod_tolerances'));
assert(~any(costs.target_checked) && all(isnan(costs.target_met)));
assert(all(costs.evaluation_seconds==0) && all(costs.evaluation_count==0));
for level=1:3
    data=load(r.variants{1}.basis_files{level});
    d=data.rank_selection;
    % Independently check the relative singular-value-tail truncation rule.
    sigma=d.singular_values;
    tail=sqrt([flipud(cumsum(flipud(sigma(:).^2)));0]/sum(sigma(:).^2));
    expected=find(tail<=config.pod_tolerances(level),1)-1;
    expected=min(expected,d.full_rank);
    assert(size(data.U_current,2)==expected);
    assert(d.fixed_pod_tolerance==config.pod_tolerances(level));
    validate_internal_rank_metadata(data,data.rank_config,'test basis');
    data.rank_selection.fixed_pod_tolerance=0.7;
    rejected=false;
    try
        validate_internal_rank_metadata(data,data.rank_config,'mismatched tolerance');
    catch err
        assert(strcmp(err.identifier,'correction:WrongRankSelection'));
        rejected=true;
    end
    assert(rejected);
end
p=r.online.performance; a=r.online.average_performance;
assert(all(p.converged) && height(p)==6);
assert(all(p.assembly_seconds>0));
for sample=unique(p.sample)'
    assert(isscalar(unique(p.assembly_seconds(p.sample==sample))));
end
assert(all(abs(p.total_seconds-p.solve_seconds-p.gmg_setup_seconds)<1e-12));
assert(all(abs(a.speedup_vs_cg-a.total_seconds(1)./a.total_seconds)<1e-12));
expected_nbe=Inf; saving=a.total_seconds(1)-a.total_seconds(3);
if saving>0
    expected_nbe=max(0,ceil(a.offline_seconds(3)/saving));
end
assert(isequal(a.N_BE_vs_cg(3),expected_nbe));
assert(norm(r.offline_cost_percent{:,4:7}- ...
    100*costs{:,{'evaluation_seconds','svd_seconds','operator_build_seconds','fcg_mean_seconds'}}/a.total_seconds(1),'fro')<1e-10);
assert(isfile(r.worklog.txt) && isfile(r.worklog.pdf));
for folder={r.offline_output_dir,r.online_output_dir}
    assert(isfile(fullfile(folder{1},'workflow.pdf')));
    transcript=fileread(fullfile(folder{1},'workflow.txt'));
    assert(contains(transcript,'[1/2] offline_msrb_fcg') && contains(transcript,'[2/2] online_msrb_fcg'));
end
assert(startsWith(r.worklog.pdf,fullfile(work,'offline-results','worklogs','worklog_run_msrb_fcg_fixed_')));
assert(startsWith(r.offline_output_dir,fullfile(work,'offline-results')));
assert(startsWith(r.online_output_dir,fullfile(work,'online-results')));
assert(isfile(fullfile(r.offline_output_dir,'workflow_summary.mat')));
assert(isfile(fullfile(r.offline_output_dir,'offline_cost_percent.csv')));
assert(all(startsWith(r.variants{1}.basis_files,r.offline_output_dir)));
assert(~isfile(fullfile(r.output_dir,'table9_offline_costs.csv')));
if nargin>0
    if ~isfolder(artifact_dir), mkdir(artifact_dir); end
    copyfile(r.worklog.pdf,fullfile(artifact_dir,'fixed_worklog.pdf'));
    copyfile(r.worklog.txt,fullfile(artifact_dir,'fixed_worklog.txt'));
end
assert(isfile(fullfile(r.output_dir,'table10_online.csv')));
[~,run_name]=fileparts(r.output_dir);
assert(isfile(fullfile(work,'plot',run_name,'figure6_residual_energy.png')));
h=readtable(fullfile(r.output_dir,'online_iteration_history.csv'));
assert(height(h)==sum(cellfun(@(q) numel(q.residual_history),r.online.runs),'all'));
saved=load(fullfile(r.output_dir,'workflow_summary.mat'),'result');
assert(isequaln(saved.result.online.performance,p));
% Shared-kernel regression: the pre-existing scalar fixed-POD and adaptive
% configurations must still train and load without a pod_tolerances field.
legacy=rmfield(r.variants{1}.config,'pod_tolerances');
legacy.first_level_pod_tolerance=0.08; legacy.eps_svd_initial=0.08;
for mode={'fixed','adaptive'}
    legacy.update_mode=mode{1}; legacy.first_level_selection='tau-rel';
    legacy.tau_rel=0.3; legacy.tau_rel_growth=1;
    legacy.output_dir=fullfile(work,['legacy-' mode{1}]);
    legacy.basis_dir=legacy.output_dir;
    legacy.cache_history_products=strcmp(mode{1},'adaptive');
    off=train_legacy(root,legacy);
    counts=off.summary.history_product_reuse_count;
    assert(counts(1)==0 && (any(counts>0)==legacy.cache_history_products));
    fine=anisotropic_fine_config(legacy); selection=correction_rank_config(legacy,fine);
    assert(~isfield(selection,'pod_tolerances'));
    [bases,~,~]=load_projection_bases(legacy.basis_dir,legacy.nelems,legacy.memory, ...
        legacy.total_aware_level,legacy.tau_rel,fine,selection);
    assert(isequal(cellfun(@(u) size(u,2),bases),off.ranks(:)));
    if strcmp(mode{1},'fixed')
        assert(all(off.summary.fixed_pod_tolerance==0.08) && ~any(off.summary.target_checked));
    else
        assert(all(off.summary.target_checked) && all(off.summary.target_met));
    end
end
% Reload a standalone fixed-POD summary in a clean workspace.
folder=fullfile(work,'legacy-fixed');
online=run_saved(root,folder,work);
assert(isequal(online.names,{'CG','GMG-FCG','ROM-fixed'}));
assert(online.average_performance.rom_training_seconds(3)>0);
assert(all(online.average_performance.all_converged));
% An incomplete checkpoint must fail before starting another online solve.
files=dir(fullfile(folder,'basis_U_001_*.mat'));
movefile(fullfile(folder,files.name),fullfile(work,'held_basis.mat'));
try
    run_saved(root,folder,work);
    error('Missing basis was accepted.');
catch err
    assert(strcmp(err.identifier,'santo:MissingBasis'));
end
fprintf('PASS: fixed-tolerance entry, per-level POD ranks and metadata, single ROM, online convergence/timing/break-even, costs and worklog.\n');
fprintf('PASS: legacy scalar fixed-POD and adaptive training/loading compatibility.\n');
end

function result=run_entry(root,santo_fixed_tolerance_overrides)
run(fullfile(root,'run_msrb_fcg_fixed.m'));
result=santo_fixed_tolerance_result;
end

function off=train_legacy(root,chapter_config)
run(fullfile(root,'offline_msrb_fcg.m'));
off=offline_result;
end

function online=run_saved(root,model,work)
santo_online_overrides=struct('model',model,'output_root',work,'ntest',1);
run(fullfile(root,'online_msrb_fcg.m'));
online=online_result;
end
