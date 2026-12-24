function test_fixed_inline_workflow
% Exercise the actual fixed entry body, run-local bounds and direct energy diagnostics.
root=fileparts(fileparts(mfilename('fullpath')));
previous_path=path; previous_rng=rng; previous_dir=pwd;
cleanup=onCleanup(@() restore(previous_path,previous_rng,previous_dir)); %#ok<NASGU>
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'), ...
    fullfile(root,'materials'));
folder=tempname('/private/tmp'); mkdir(folder);
snapshot_dir=fullfile(folder,'snapshots'); mkdir(snapshot_dir);
bounds=[1 3;1 3]; model=isotropic_model_definition(bounds);
[affine,mesh]=assemble_affine_components([8 8 8],model);
[m1,m2]=ndgrid(linspace(1,3,3));
parameters=[(1:numel(m1))',m1(:),m2(:)];
snapshots=zeros(size(mesh.nodes,1),size(parameters,1));
for j=1:size(parameters,1)
    A=evaluate_affine_matrix(affine,parameters(j,2));
    b=evaluate_affine_rhs(affine,parameters(j,2),parameters(j,3));
    snapshots(mesh.free,j)=A\b;
end
writematrix(snapshots,fullfile(snapshot_dir,'snapshot_matrix.txt'),'Delimiter','tab');
writematrix(parameters,fullfile(snapshot_dir,'snapshot_parameters.txt'),'Delimiter','tab');
snapshot_model=struct('model_definition',model,'nelems',mesh.nelems, ...
    'parameters',parameters,'tolerance',1e-13);
save(fullfile(snapshot_dir,'snapshot_model.mat'),'snapshot_model');
config=struct('nelems',[8 8 8],'parameter_bounds',bounds,'snapshot_dir',snapshot_dir, ...
    'output_root',folder,'pod_tolerances',[1e-2 1e-3 1e-4],'memory',3, ...
    'evaluation_sample_count',3,'validation_strategy','slowest', ...
    'active_tolerance',1e-11,'fcg_batch_size',3,'pod_metric','euclidean', ...
    'svd_method','standard','ntest',2,'test_seed',10086,'tol',1e-11,'maxit',200, ...
    'reference_tol',1e-13,'reference_maxit',1000,'save_solution_fields',false, ...
    'update_mode','fixed');
result=execute_entry(root,config);
assert(isfile(fullfile(result.config.output_dir,'workflow.pdf')));
assert(isfile(fullfile(result.config.output_parent,'workflow.pdf')));
assert(strcmp(result.config.validation_strategy,'slowest'));
assert(result.config.validation_sample_count==3);
assert(isequal(result.config.model_definition,model));
assert(isequal(result.rank_summary.fixed_pod_tolerance,config.pod_tolerances'));
assert(~any(result.rank_summary.target_checked) && all(result.rank_summary.evaluation_seconds==0));
listing=dir(fullfile(result.config.output_dir,'offline_summary_*.mat'));
saved=load(fullfile(listing(1).folder,listing(1).name),'result');
records=saved.result.fcg_diagnostics;
assert(nnz(~cellfun(@isempty,records(1,:)))==3);
first=load(saved.result.basis_files{1},'U_current'); U=first.U_current;
for j=find(~cellfun(@isempty,records(1,:)))
    A=evaluate_affine_matrix(affine,parameters(j,2));
    b=evaluate_affine_rhs(affine,parameters(j,2),parameters(j,3));
    e=snapshots(mesh.free,j); w=U*((U'*A*U)\(U'*b));
    remaining=e-w; expected=real(remaining'*(A*remaining))/real(e'*(A*e));
    assert(abs(records{1,j}.epsilon_squared-expected)<1e-11);
    assert(abs(records{1,j}.error_energy_before-real(e'*(A*e)))<1e-9);
end
listing=dir(fullfile(result.config.output_parent,'online_summary_*.mat'));
saved=load(fullfile(listing(1).folder,listing(1).name),'online_result');
assert(all(saved.online_result.performance.flag==0));
assert(isequal(saved.online_result.config.model_definition,model));
fprintf('FIXED INLINE PASS: front settings, POD truncation, direct energies, slowest strategy and online solve.\n');
end

function result=execute_entry(fixed_test_root,fixed_rank_workflow_config)
entry=fileread(fullfile(fixed_test_root,'run_msrb_fcg_fixed.m'));
assert(~contains(entry,'run_poi_workflow('));
start=strfind(entry,'% Complete workflow:');
body=entry(start(1):end);
body=strrep(body,"workflow_root = fileparts(mfilename('fullpath'));", ...
    'workflow_root = fixed_test_root;');
before_path=path; before_dir=pwd;
eval(body);
assert(strcmp(path,before_path) && strcmp(pwd,before_dir));
result=fixed_rank_workflow_result;
end

function restore(p,r,d)
path(p); rng(r); cd(d);
end
