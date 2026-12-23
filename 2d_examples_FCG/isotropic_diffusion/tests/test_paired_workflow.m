function test_paired_workflow
% Test the real entry, shared setup accounting and repeated-solve reproducibility.
root=fileparts(fileparts(mfilename('fullpath')));
previous_path=path; previous_rng=rng; previous_dir=pwd;
cleanup=onCleanup(@() restore(previous_path,previous_rng,previous_dir)); %#ok<NASGU>
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'), ...
    fullfile(root,'materials'));
folder=tempname('/private/tmp'); mkdir(folder);
snapshot_dir=fullfile(folder,'snapshots'); mkdir(snapshot_dir);
bounds=[1 3;1 3]; model=isotropic_model_definition(bounds);
[affine,mesh]=assemble_affine_components([16 16 16],model);
geometry=build_isotropic_gmg_geometry(mesh.nelems);
assert(~isempty(geometry.P),'This test must exercise a multilevel hierarchy.');
[m1,m2]=ndgrid(linspace(1,3,3));
parameters=[(1:numel(m1))',m1(:),m2(:)];
snapshots=zeros(size(mesh.nodes,1),size(parameters,1));
for j=1:size(parameters,1)
    A=evaluate_affine_matrix(affine,parameters(j,2));
    b=evaluate_affine_rhs(affine,parameters(j,2),parameters(j,3));
    snapshots(mesh.free,j)=A\b;
    snapshots(mesh.boundary,j)=affine.uD_constant+parameters(j,3)*affine.uD_mu2;
end
writematrix(snapshots,fullfile(snapshot_dir,'snapshot_matrix.txt'),'Delimiter','tab');
writematrix(parameters,fullfile(snapshot_dir,'snapshot_parameters.txt'),'Delimiter','tab');
snapshot_model=struct('model_definition',model,'nelems',mesh.nelems, ...
    'parameters',parameters,'tolerance',1e-13);
save(fullfile(snapshot_dir,'snapshot_model.mat'),'snapshot_model');
config=struct('nelems',mesh.nelems,'parameter_bounds',bounds,'snapshot_dir',snapshot_dir, ...
    'output_root',folder,'pod_tolerances',[1e-2 1e-3],'total_aware_level',2,'memory',1, ...
    'evaluation_sample_count',3,'validation_strategy','slowest', ...
    'active_tolerance',1e-11,'fcg_batch_size',3,'pod_metric','euclidean', ...
    'svd_method','standard','ntest',2,'test_seed',10086,'tol',1e-9,'maxit',200, ...
    'reference_tol',1e-12,'reference_maxit',1000,'save_solution_fields',true, ...
    'tau_rel',1e-2,'tau_rel_growth',2,'online_timing_repeats',3,'online_warmup',true, ...
    'gmg_smoother','weighted-jacobi','run_mode','both');
paired=execute_entry(root,config);
assert(~isfolder(fullfile(folder,'comparison-results')));
for k=1:2
    c=paired.variants{k}.config;
    [parent,name,extension]=fileparts(c.output_dir);
    name=[name extension]; % Decimal tolerances are part of the directory name.
    assert(strcmp(parent,fullfile(folder,'offline_results')));
    assert(startsWith(name,['compare-' c.update_mode '-']));
    assert(strcmp(c.output_parent,fullfile(folder,'online_results',name)));
    assert(isfile(fullfile(c.output_dir,'workflow.pdf')));
    assert(isfile(fullfile(c.output_parent,'workflow.pdf')));
    assert(isfile(fullfile(c.output_parent,'iteration_comparison.csv')));
end
p=paired.online.performance; raw=paired.online.raw_timings;
assert(height(p)==4*config.ntest && all(p.converged));
assert(height(raw)==4*config.ntest*config.online_timing_repeats);
shared=paired.online.shared_costs;
assert(all(shared.assembly_count==1 & shared.gmg_setup_count==1 & shared.reference_count==1));
assert(all(shared.reference_true_residual<=config.reference_tol));
for sample=1:config.ntest
    q=p(p.sample==sample,:);
    assert(all(q.assembly_seconds==shared.assembly_seconds(sample)));
    assert(all(q.gmg_setup_measured_seconds==shared.gmg_setup_seconds(sample)));
    assert(all(q.gmg_setup_seconds==shared.gmg_setup_seconds(sample)*(q.gmg_application_count>0)));
    assert(all(q.total_seconds==q.assembly_seconds+q.gmg_setup_seconds+q.solve_seconds));
    for method=1:4
        r=raw(raw.sample==sample & strcmp(raw.method,paired.online.names{method}),:);
        assert(q.solve_seconds(method)==median(r.solve_seconds));
        assert(numel(unique(r.position))==config.online_timing_repeats);
    end
end
iterations=readtable(fullfile(paired.output_dir,'iteration_comparison.csv'));
assert(isequal(iterations.adaptive_iterations,p.iterations(strcmp(p.method,'ROM-adaptive'))));
assert(isequal(iterations.fixed_iterations,p.iterations(strcmp(p.method,'ROM-fixed'))));
assert(paired.online.warmup_seconds>0);
% Exercise SGS through the same paired online path, using the trained ROMs.
sgs_config=paired.config; sgs_config.gmg_smoother='symmetric-gauss-seidel';
sgs_config.online_timing_repeats=1; sgs_config.online_warmup=false;
sgs_config.save_solution_fields=false;
sgs_folder=fullfile(folder,'sgs-online'); mkdir(sgs_folder);
sgs_variants=paired.variants;
for k=1:2
    sgs_variants{k}.config.gmg_smoother=sgs_config.gmg_smoother;
    sgs_variants{k}.config.save_solution_fields=false;
    sgs_variants{k}.config.output_parent=fullfile(sgs_folder,sgs_variants{k}.config.update_mode);
    mkdir(sgs_variants{k}.config.output_parent);
end
sgs=online_isotropic_paired(sgs_config,sgs_variants,sgs_folder);
assert(all(sgs.performance.converged) && sgs.warmup_seconds==0);
assert(all(strcmp(sgs.gmg_spd.smoother,'symmetric-gauss-seidel')));
assert(all(strcmp(paired.online.gmg_spd.smoother,'weighted-jacobi')));
for k=1:2
    variant=paired.variants{k};
    assert(strcmp(variant.config.validation_strategy,'slowest'));
    assert(isfile(fullfile(variant.config.output_parent,'residual_energy_protocol.pdf')));
    assert(isfile(fullfile(variant.config.output_dir,'offline_cost_percent.txt')));
    listing=dir(fullfile(variant.config.output_parent,'online_summary_*.mat'));
    saved=load(fullfile(listing(1).folder,listing(1).name),'online_result');
    energy=saved.online_result.energy_bounds;
    assert(height(energy)==sum(cellfun(@(q) q.iterations,paired.online.runs(:,k))));
    assert(all(isfinite(energy.epsilon)));
    config.run_mode=variant.config.update_mode;
    config.save_solution_fields=false;
    single=execute_entry(root,config);
    assert(isequal(single.ranks,variant.ranks));
    listing=dir(fullfile(single.config.output_parent,'online_summary_*.mat'));
    saved=load(fullfile(listing(1).folder,listing(1).name),'online_result');
    assert(isequal(saved.online_result.test_parameters,paired.online.test_parameters));
    for sample=1:config.ntest
        assert(isequal(saved.online_result.runs{sample,1}.residual_history, ...
            paired.online.runs{sample,k}.residual_history));
    end
end
fprintf('PAIRED WORKFLOW PASS: three modes, both smoothers, identical trajectories, shared costs, repeated timing and exports.\n');
fprintf('Temporary test output: %s\n',folder);
end

function result=execute_entry(entry_root,poi_adaptive_overrides)
before_path=path; before_dir=pwd;
run(fullfile(entry_root,'run_msrb_fcg_comparison.m'));
assert(strcmp(path,before_path) && strcmp(pwd,before_dir));
result=adaptive_workflow_result;
end

function restore(p,r,d)
path(p); rng(r); cd(d);
end
