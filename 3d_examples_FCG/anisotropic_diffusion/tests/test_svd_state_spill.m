function test_svd_state_spill()
% Exercise the offline disk round trip on a small mesh, with and without cached Ad.
root=fileparts(fileparts(mfilename('fullpath')));
oldpath=path; restore=onCleanup(@() path(oldpath));
addpath(root,fullfile(root,'solvers'),fullfile(root,'spatial_discretization'),fullfile(root,'materials'));
work=tempname; mkdir(work); cleanup=onCleanup(@() rmdir(work,'s'));
nelems=[6 6 6]; ntrain=12;
[affine,mesh]=assemble_affine_components(nelems);
mu=sample_anisotropic_training_parameters(ntrain,10086);
parameters=[(1:ntrain)',mu]; snapshots=zeros(size(mesh.nodes,1),ntrain);
for j=1:ntrain
    [A,b]=assemble_anisotropic_system(affine,mu(j,:));
    snapshots(mesh.free,j)=A\b;
end
flags=zeros(ntrain,1);
save(fullfile(work,'snapshot_matrix.mat'),'snapshots','parameters','nelems','flags');
check_residual_batch(affine,mu);
cfg=struct('nelems',nelems,'snapshot_dir',work,'validation_sample_count',3, ...
    'tau_rel',0.3,'tau_rel_growth',1);
for criterion={'rom','fcg'}
    cfg.rank_criterion=criterion{1};
    for cache=[true false]
        cfg.cache_history_products=cache;
        cfg.output_dir=tempname(work);
        reference=train(cfg,false);
        cfg.output_dir=tempname(work);
        disk=train(cfg,true);
        assert(disk.completed_aware_levels==3 && isequal(reference.ranks,disk.ranks));
        assert(isequal(reference.summary.history_product_reuse_count,disk.summary.history_product_reuse_count));
        assert(any(reference.summary.history_product_reuse_count>0)==cache);
        assert(max(abs(reference.correction_norms-disk.correction_norms),[],'all')<1e-11);
        assert(isequal(reference.summary.retained_error_columns,[12;12;3]));
        assert(isequal(reference.summary.residual_rebuild_count,[0;0;9*cache]));
        check_final_step(reference,disk,ntrain);
        assert(all(reference.summary.spill_write_seconds==0 & reference.summary.spill_read_seconds==0));
        io=disk.summary.spill_write_seconds+disk.summary.spill_read_seconds;
        assert(all(io>0 & disk.summary.total_seconds>=io+disk.summary.svd_seconds));
        assert(numel(dir(fullfile(cfg.output_dir,'*.mat')))==4); % Three bases and summary.
    end
end
% Match the Table 9 replay and exercise batches containing both cached and
% reconstructed samples. A shorter history must keep the original residuals.
cfg.rank_criterion='rom';
cfg.cache_history_products=true;
cfg.fcg_batch_size=5;
cfg.compare_rank_evaluators=true;
for window=[2 1]
    cfg.memory=window;
    cfg.reuse_final_error=false;
    cfg.output_dir=tempname(work);
    original=train(cfg,false);
    cfg.reuse_final_error=true;
    cfg.output_dir=tempname(work);
    compact=train(cfg,false);
    check_final_step(compact,original,ntrain);
    assert(all(compact.rank_benchmark.same_candidates & compact.rank_benchmark.same_rank));
    assert(compact.summary.residual_rebuild_count(end)==9*(window==2));
end
cfg=rmfield(cfg,{'memory','compare_rank_evaluators','reuse_final_error','fcg_batch_size'});
cfg.rank_evaluator='direct';
cfg.output_dir=tempname(work);
direct=train(cfg,false);
cfg.rebuild_final_residual=false;
cfg.output_dir=tempname(work);
errors_only=train(cfg,false);
assert(errors_only.summary.residual_rebuild_count(end)==0);
check_final_step(direct,errors_only,ntrain);
cfg=rmfield(cfg,{'rank_evaluator','rebuild_final_residual'});
% Exercise the other basis and fine-action workspaces, without running online.
cfg.cache_history_products=true;
cfg.rank_criterion='rom';
cfg.output_dir=tempname(work);
cfg.update_mode='fixed';
cfg.pod_tolerances=[1e-3 1e-3 1e-3];
fixed=train(cfg,false);
% The first fixed basis spans all 12 snapshots, so this also checks early exit.
assert(fixed.completed_aware_levels==1 && fixed.ranks(1)==ntrain);
cfg.first_level_pod_tolerance=0.3;
cfg.pod_tolerances=[0.3 0.3 0.3];
cfg.output_dir=tempname(work);
loose=train(cfg,false);
assert(loose.completed_aware_levels==3 && loose.summary.residual_rebuild_count(end)==9);
assert(nnz(~cellfun(@isempty,loose.fcg_diagnostics(end,:)))==3);
cfg=rmfield(cfg,{'update_mode','pod_tolerances','first_level_pod_tolerance'});
cfg.output_dir=tempname(work);
cfg.fine_preconditioner='identity';
all_samples=train(cfg,false);
assert(all_samples.completed_aware_levels==3);
end

function check_final_step(actual,expected,ntrain)
a=actual.rank_diagnostics{end}; b=expected.rank_diagnostics{end};
assert(a.training_sample_count==ntrain && isequal(a.evaluation_indices,b.evaluation_indices));
assert(isequal(a.candidate_ranks,b.candidate_ranks) && isequal(actual.ranks,expected.ranks));
assert(isequal(actual.summary.cache_reuse_count,expected.summary.cache_reuse_count));
assert(isequal(actual.summary.history_product_reuse_count,expected.summary.history_product_reuse_count));
assert(norm(a.projected_residuals-b.projected_residuals,'fro')<1e-11);
assert(norm(a.error_energies-b.error_energies)<1e-11);
for j=a.evaluation_indices
    d=actual.fcg_diagnostics{end,j}; ref=expected.fcg_diagnostics{end,j};
    assert(abs(d.rho_squared_actual-ref.rho_squared_actual)<1e-11);
end
end

function check_residual_batch(affine,mu)
% Independent full recurrence, including out-of-order validation columns.
n=numel(affine.mesh.free); ns=size(mu,1);
R=zeros(n,ns);
for j=1:ns, R(:,j)=assemble_anisotropic_load(affine,mu(j,:)); end
Ad={reshape(sin(1:n*ns),n,ns),reshape(cos(1:n*ns),n,ns)};
steps=reshape(1:2*ns,2,ns)/ns;
for k=1:2, R=R-Ad{k}.*steps(k,:); end
saved=[7 3]; lookup=zeros(1,ns); lookup(saved)=1:2;
order=[5 3 9 7 2];
[batch,count]=final_residual_batch(affine,mu,order,Ad,steps,R(:,saved),lookup);
assert(count==3 && norm(batch-R(:,order),'fro')<1e-12);
end

function out=train(chapter_config,spill)
if spill, chapter_config.spill_svd_state=true; end
offline_msrb_fcg;
% Standalone script callers keep the workspace after training.
large={'A','rj','w','d','Ad','Ap','previous_d','diagnostic_D','diagnostic_AD', ...
    'U_current','Ufull','selection_cache','fine_actions','reduced_A_components', ...
    'reduced_components','reduced_A','d_history','Ad_history','r_current', ...
    'error_current','mesh','affine','affine_components','gmg_cache','S','Sigma', ...
    'selector_args','batch_r','validation_r','load_model','step_lengths'};
assert(isempty(intersect(who,large)),'Offline scratch arrays survived training.');
out=offline_result;
end
