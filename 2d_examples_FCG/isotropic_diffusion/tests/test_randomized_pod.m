function test_randomized_pod
% Approximation error, deterministic RNG, rank expansion and archive loading.
root=fileparts(fileparts(mfilename('fullpath')));
previous_path=path; previous_rng=rng;
cleanup=onCleanup(@() restore(previous_path,previous_rng)); %#ok<NASGU>
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'), ...
    fullfile(root,'materials'));
rng(48);
[L,~]=qr(randn(80,12),0); [V,~]=qr(randn(18,12),0);
S=L*diag(logspace(0,-9,12))*V';
options=struct('svd_method','randomized','randomized_svd_rank',3, ...
    'randomized_svd_oversampling',2,'randomized_svd_power_iterations',1, ...
    'randomized_svd_seed',23);
c=isotropic_svd_config(options);
before=rng;
[U,D,d]=isotropic_pod_svd(S,c,1);
[U2,D2,d2]=isotropic_pod_svd(S,c,1);
assert(isequal(before,rng) && isequal(U,U2) && isequal(D,D2) && isequal(d,d2));
assert(strcmp(d.actual_method,'randomized') && size(U,2)==5);
assert(norm(U'*U-eye(5),'fro')<1e-12);
for k=[2,5]
    explicit=norm(S-U(:,1:k)*(U(:,1:k)'*S),'fro');
    predicted=hypot(norm(diag(D(k+1:end,k+1:end))),d.discarded_tail_norm);
    assert(abs(explicit-predicted)<1e-12*norm(S,'fro'));
end
[~,~,fallback]=isotropic_pod_svd(S,c,1,18);
assert(fallback.standard_fallback && strcmp(fallback.actual_method,'standard'));
% Omitted range energy must affect POD candidate selection.
schedule=pod_tolerance_schedule([1;.01],2,.1,.1,.5);
assert(schedule.ranks(1)==2);
standard=isotropic_svd_config(struct());
[Us,Ds,ds]=isotropic_pod_svd(S,standard,1);
assert(norm(S-Us*Us'*S,'fro')<1e-12 && ds.discarded_tail_norm==0);
assert(norm(diag(Ds)-svd(S))<1e-12);

% Build independent small-grid training data and run the ordinary workflow
% plumbing with randomized POD; both stages must use matching basis metadata.
test_root=tempname('/private/tmp'); mkdir(test_root);
snapshots_dir=fullfile(test_root,'snapshots'); mkdir(snapshots_dir);
[affine,mesh]=assemble_affine_components([8 8 8]);
[m1,m2]=ndgrid(linspace(1,3,3));
parameters=[(1:numel(m1))',m1(:),m2(:)];
snapshots=zeros(size(mesh.nodes,1),size(parameters,1));
for j=1:size(parameters,1)
    A=evaluate_affine_matrix(affine,parameters(j,2));
    b=evaluate_affine_rhs(affine,parameters(j,2),parameters(j,3));
    snapshots(mesh.free,j)=A\b;
end
writematrix(snapshots,fullfile(snapshots_dir,'snapshot_matrix.txt'),'Delimiter','tab');
writematrix(parameters,fullfile(snapshots_dir,'snapshot_parameters.txt'),'Delimiter','tab');
snapshot_model=struct('model_definition',isotropic_model_definition([1 3;1 3]),'nelems',mesh.nelems, ...
    'parameters',parameters,'tolerance',1e-13);
save(fullfile(snapshots_dir,'snapshot_model.mat'),'snapshot_model');
config=struct('nelems',[8 8 8],'snapshot_dir',snapshots_dir,'output_root',test_root, ...
    'parameter_bounds',[1 3;1 3], ...
    'total_aware_level',3,'memory',2,'tau_rel',1e-3,'tau_rel_growth',1, ...
    'eps_svd_initial',.1,'alpha_svd',.1,'evaluation_sample_count',3, ...
    'validation_strategy','representative','active_tolerance',1e-11, ...
    'fcg_batch_size',3,'pod_metric','euclidean','ntest',2,'test_seed',10086, ...
    'tol',1e-11,'maxit',200,'reference_tol',1e-13,'reference_maxit',1000, ...
    'save_solution_fields',false,'run_mode','adaptive','svd_method','randomized', ...
    'randomized_svd_rank',1,'randomized_svd_oversampling',0, ...
    'randomized_svd_power_iterations',1,'randomized_svd_seed',23);

result=run_randomized_entry(config);
assert(all(result.rank_summary.target_checked) && all(result.rank_summary.target_met));
listing=dir(fullfile(result.config.output_parent,'online_summary_*.mat'));
loaded=load(fullfile(listing(1).folder,listing(1).name));
online=loaded.online_result;
assert(isequal(online.config.model_definition.parameter_bounds,config.parameter_bounds));
assert(all(online.test_parameters(:,2:3)>=config.parameter_bounds(:,1)','all') && ...
    all(online.test_parameters(:,2:3)<=config.parameter_bounds(:,2)','all'));
assert(all(online.performance.flag==0));
first=load(online.basis_files{1},'rank_selection');
assert(numel(first.rank_selection.svd.attempt_sizes)>1);
assert(first.rank_selection.reference_energy_seconds==0 && ...
    result.rank_summary.rank_direct_energy_seconds(1)>0, ...
    'Sketch expansions must reuse the initial validation energies.');
assert(first.rank_selection.equivalent_pod_tolerance<= ...
    first.rank_selection.expansion_pod_tolerance*(1+1e-10));

% Reusing the same seed/config must reproduce selected bases and ranks.
result2=run_randomized_entry(config);
assert(isequal(result.ranks,result2.ranks));
assert(isequal(result.rank_summary.max_inexactness,result2.rank_summary.max_inexactness));
fprintf('RANDOMIZED POD PASS: tail accounting, deterministic RNG, expansion, targets and online loading.\n');
end

function result = run_randomized_entry(poi_adaptive_overrides)
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root,'run_msrb_fcg_comparison.m'));
result = adaptive_workflow_result;
end

function restore(previous_path,previous_rng)
path(previous_path); rng(previous_rng);
end
