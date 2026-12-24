function test_online_reporting
% Exercise actual CG iteration-limit accounting and lossless history exports.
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
    'ntest',2,'maxit',50,'tol',1e-9,'reference_tol',1e-12, ...
    'validation_sample_count',3,'tau_rel',0.3,'tau_rel_growth',1,'online_log_stride',1);
result=run_entry(root,config);
assert(isequal(result.online.names,{'CG','GMG-FCG','ROM-adaptive'}));
assert(result.online.average_performance.failed_count(1)>0,'Fixture must hit the CG iteration limit.');
check_output(result.online,result.output_dir);
failed=result.online.performance(strcmp(result.online.performance.method,'CG') & ~result.online.performance.converged,:);
assert(all(failed.iterations==config.maxit) && all(failed.flag==1));
assert(all(failed.solve_seconds>0) && all(failed.total_seconds>0));
assert(all(result.online.average_performance.all_converged(2:end)));
assert(all(~isnan(result.online.average_performance.N_BE_vs_cg(3:end))));
assert(all(result.online.average_performance.N_BE_vs_cg_uses_failed_runs(3:end)));

% Reuse the trained bases, allow CG to converge, and subsample only stdout.
config=result.config; config.maxit=1000; config.online_log_stride=7;
% Select the local workflow checkpoint without passing any in-memory variant.
santo_online_overrides=struct('output_root',work,'maxit',config.maxit, ...
    'online_log_stride',config.online_log_stride);
run(fullfile(root,'online_msrb_fcg.m'));
converged=online_result;
output=online_output_dir;
assert(~strcmp(output,result.output_dir));
saved=load(fullfile(output,'workflow_summary.mat'),'result');
assert(isequal(saved.result.online.test_parameters,result.online.test_parameters));
assert(isequal(saved.result.variants{1}.ranks,result.variants{1}.ranks));
assert(converged.average_performance.rom_training_seconds(3)==result.variants{1}.offline_seconds);
assert(isequaln(saved.result.online.performance,converged.performance));
check_output(result.online,result.output_dir);
assert(all(converged.average_performance.all_converged));
assert(~any(converged.average_performance.N_BE_vs_cg_uses_failed_runs));
check_output(converged,output);
for sample=1:config.ntest
    for method=2:numel(converged.names)
        a=result.online.runs{sample,method}; b=converged.runs{sample,method};
        assert(isequal(a.residual_history,b.residual_history));
        assert(isequal(a.Ainv_residual_history,b.Ainv_residual_history));
    end
end
fprintf('PASS: detailed histories, ROM/GMG phases, failed CG timings and break-even, converged baseline, logging stride.\n');
end

function result=run_entry(root,santo_test_adaptive_overrides)
run(fullfile(root,'run_ad_msrb_fcg.m'));
result=santo_test_adaptive_result;
end

function check_output(o,output)
h=readtable(fullfile(output,'online_iteration_history.csv'));
p=readtable(fullfile(output,'online_per_sample.csv'));
a=o.average_performance;
assert(height(p)==numel(o.runs));
% Share one assembly measurement per parameter across all compared methods.
assert(all(p.assembly_seconds>0));
for sample=unique(p.sample)'
    assert(isscalar(unique(p.assembly_seconds(p.sample==sample))));
end
assert(all(a.assembly_seconds==a.assembly_seconds(1)));
assert(~isfield(o,'shared_affine_seconds'));
assert(all(abs(p.total_seconds-p.solve_seconds-p.gmg_setup_seconds)<1e-12));
assert(all(abs(a.total_seconds-a.solve_seconds-a.gmg_setup_seconds)<1e-12));
assert(all(abs(a.speedup_vs_cg-a.total_seconds(1)./a.total_seconds)<1e-12));
assert(all(abs(a.speedup_vs_gmg-a.total_seconds(2)./a.total_seconds)<1e-12));
assert(a.startup_seconds(1)==0);
assert(height(h)==sum(cellfun(@(q) numel(q.residual_history),o.runs),'all'));
log=fileread(fullfile(output,'online_iterations.log'));
assert(contains(log,'true_residual=') && contains(log,'solve=') && contains(log,'N_BE/CG='));
assert(contains(log,'ROM') && contains(log,'GMG'));
assert(contains(log,'assembly='));
for sample=1:size(o.runs,1)
    for method=1:numel(o.names)
        q=o.runs{sample,method}; rows=h(h.sample==sample & strcmp(h.method,o.names{method}),:);
        assert(isequal(rows.iteration,(0:q.iterations)'));
        assert(norm(rows.relative_residual-q.residual_history(:),inf)<1e-14);
        assert(norm(rows.relative_energy_error-q.Ainv_residual_history(:),inf)<1e-14);
        if method>=3
            assert(isequal(strcmp(rows.phase(2:end),'ROM'),q.rom_step_history));
        end
    end
    for method=1:numel(o.names)
        ix=p.sample==sample & strcmp(p.method,o.names{method});
        assert(abs(p.solve_seconds(ix)-o.runs{sample,method}.solve_time)<1e-12);
    end
end
for method=3:height(a)
    saving=a.total_seconds(1)-a.total_seconds(method);
    expected=Inf;
    if saving>0
        expected=max(0,ceil(a.offline_seconds(method)/saving));
    end
    assert(isequal(a.N_BE_vs_cg(method),expected));
end
assert(abs(a.total_seconds(1)-mean(p.total_seconds(strcmp(p.method,'CG'))))<1e-12);
end
