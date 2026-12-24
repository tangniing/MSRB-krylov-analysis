function test_ad_msrb_fcg_sensitivity
% Integration: shared setup, per-variant memory, medians and six-group exports.
root=fileparts(fileparts(mfilename('fullpath')));
oldpath=path; oldrng=rng; olddir=pwd;
cleanup=onCleanup(@() restore(oldpath,oldrng,olddir)); %#ok<NASGU>
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'), ...
    fullfile(root,'materials'));
folder=tempname('/private/tmp'); mkdir(folder);
snap=fullfile(folder,'snapshots'); mkdir(snap);
bounds=[2 3;2 3]; model=isotropic_model_definition(bounds);
timer=tic; [affine,mesh]=assemble_affine_components([16 16 16],model); assembly=toc(timer);
[m1,m2]=ndgrid(linspace(2,3,3)); parameters=[(1:numel(m1))',m1(:),m2(:)];
S=zeros(size(mesh.nodes,1),size(parameters,1)); info=zeros(size(parameters,1),7);
for k=1:size(parameters,1)
    A=evaluate_affine_matrix(affine,parameters(k,2));
    b=evaluate_affine_rhs(affine,parameters(k,2),parameters(k,3));
    timer=tic; u=A\b; seconds=toc(timer);
    S(mesh.free,k)=u;
    S(mesh.boundary,k)=affine.uD_constant+parameters(k,3)*affine.uD_mu2;
    info(k,:)=[parameters(k,:),0,0,norm(b-A*u)/norm(b),seconds];
end
writematrix(S,fullfile(snap,'snapshot_matrix.txt'),'Delimiter','tab');
writematrix(parameters,fullfile(snap,'snapshot_parameters.txt'),'Delimiter','tab');
writematrix(info,fullfile(snap,'solver_info.txt'),'Delimiter','tab');
writematrix(assembly,fullfile(snap,'assembly_times.txt'),'Delimiter','tab');
snapshot_model=struct('model_definition',model,'nelems',mesh.nelems,'parameters',parameters,'tolerance',1e-13);
save(fullfile(snap,'snapshot_model.mat'),'snapshot_model');
overrides=struct('nelems',mesh.nelems,'parameter_bounds',bounds,'snapshot_dir',snap, ...
    'output_root',folder,'ntest',3,'diagnostic_sample',1,'evaluation_sample_count',3, ...
    'tol',1e-9,'maxit',200,'reference_tol',1e-12,'reference_maxit',1000, ...
    'online_timing_repeats',2,'online_warmup',true);
result=execute_entry(root,overrides); p=result.online.performance; raw=result.online.raw_timings;
shared=result.online.shared_costs;
assert(isfile(fullfile(result.output_dir,'workflow.pdf')));
assert(isfile(fullfile(fileparts(result.variants{1}.config.output_dir),'workflow.pdf')));
assert(numel(result.variants)==6 && isequal(result.config.settings(:,2),[1;1;1;1;1;3]));
assert(height(p)==8*overrides.ntest && all(p.converged));
assert(height(raw)==8*overrides.ntest*overrides.online_timing_repeats);
assert(all(shared.assembly_count==1 & shared.gmg_setup_count==1 & shared.reference_count==1));
for sample=1:overrides.ntest
    q=p(p.sample==sample,:);
    assert(all(q.assembly_seconds==shared.assembly_seconds(sample)));
    assert(all(q.gmg_setup_seconds(1:7)==shared.gmg_setup_seconds(sample)) && q.gmg_setup_seconds(8)==0);
    assert(all(q.total_seconds==q.assembly_seconds+q.gmg_setup_seconds+q.solve_seconds));
    for method=1:8
        r=raw(raw.sample==sample & strcmp(raw.method,result.online.names{method}),:);
        assert(q.solve_seconds(method)==median(r.solve_seconds));
        assert(numel(unique(r.position))==overrides.online_timing_repeats);
    end
end
assert(all(result.summary.assembly_seconds==result.summary.assembly_seconds(1)));
assert(all(result.summary.gmg_setup_seconds==result.summary.gmg_setup_seconds(1)));
assert(result.online.warmup_seconds>0);
% Compare the sixth method to an independent explicit t=3 solve. This catches
% accidentally using the shared baseline's t=1 in the generalized dispatcher.
c=result.variants{6}.config; fine=isotropic_fine_config(c); rank=correction_rank_config(c,fine);
[U,A0,A1]=load_projection_bases(c.basis_dir,numel(mesh.free),c.memory, ...
    c.total_aware_level,c.tau_rel,fine,rank,c.model_definition);
mu=result.online.test_parameters(1,2:3);
A=evaluate_affine_matrix(affine,mu(1)); b=evaluate_affine_rhs(affine,mu(1),mu(2));
geometry=build_isotropic_gmg_geometry(c.nelems); gmg=setup_isotropic_gmg(A,c.nelems,geometry,c);
exact=zeros(size(b));
for refinement=1:3
    tolerance=c.reference_tol; if refinement>1, tolerance=tolerance/10; end
    [exact,~,flag]=cg_solve(A,b,tolerance,c.reference_maxit,exact);
    if flag==0 && norm(b-A*exact)/norm(b)<=c.reference_tol, break; end
end
explicit=solve_msrb_fcg_gmg(A,b,mu(1),U,A0,A1,c.tol,c.maxit,3,exact,gmg,fine);
assert(isequal(explicit.residual_history,result.online.runs{1,6}.residual_history));
for k=1:6
    v=result.variants{k}; assert(~v.offline_reused);
    assert(isfile(fullfile(v.config.output_dir,'workflow.pdf')));
    assert(isfile(fullfile(v.config.output_parent,'workflow.pdf')));
    assert(isfile(fullfile(result.output_dir,'worklogs',sprintf('run%02d.txt',k))));
    assert(isfile(fullfile(result.output_dir,'worklogs',sprintf('run%02d.pdf',k))));
    files=dir(fullfile(v.config.output_parent,'online_summary_*.mat')); assert(isscalar(files));
    saved=load(fullfile(files.folder,files.name),'online_result');
    assert(isequaln(saved.online_result.runs(:,1),result.online.runs(:,k)));
    assert(isequaln(saved.online_result.runs(:,2:3),result.online.runs(:,7:8)));
end

% Table 8 and the third-step angles must come from this same six-group run.
assert(isfile(fullfile(result.output_dir,'table8_sensitivity.tex')));
assert(isfile(fullfile(result.output_dir,'angle_summary.txt')));
assert(isfile(fullfile(result.output_dir,'angle_gain.tex')));
assert(isequal(result.angles.run, result.summary.run(result.summary.Nw==3)));
assert(all(result.angles.m==2 & result.angles.sample==result.config.diagnostic_sample));

fprintf('SENSITIVITY WORKFLOW PASS: six groups, per-variant memory, shared construction, equal setup charges, rotated medians and exports.\n');
fprintf('Test output: %s\n',result.output_dir);
end

function result=execute_entry(root,poi_sensi_overrides)
run(fullfile(root,'run_ad_msrb_fcg_sensitivity.m'));
result=sensi_workflow_result;
end

function restore(p,r,d)
path(p); rng(r); cd(d);
end
