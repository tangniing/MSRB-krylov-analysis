function result = online_anisotropic_isolated(config,variants,output)
% One assembly, reference and GMG setup per query, shared by configured methods.
% Measure full-order assembly once per parameter and report it separately.
assert(numel(variants)==1);
measure_baselines=strcmp(variants{1}.label,'ROM-adaptive');
reference_folder=fullfile(fileparts(output),'references');
if measure_baselines
    mkdir(reference_folder);
else
    prior=load(fullfile(fileparts(output),'ROM-adaptive','summary.mat'),'result');
    reference_run=prior.result;
    clear prior
end
if ~isfield(config,'online_log_stride'), config.online_log_stride=1; end
validateattributes(config.online_log_stride,{'numeric'},{'scalar','integer','positive','finite'});
log_id=fopen(fullfile(output,'online_iterations.log'),'w');
assert(log_id>=0,'Cannot open online iteration log.');
log_cleanup=onCleanup(@() fclose(log_id));
history_id=fopen(fullfile(output,'online_iteration_history.csv'),'w');
assert(history_id>=0,'Cannot open online iteration history.');
history_cleanup=onCleanup(@() fclose(history_id));
fprintf(history_id,'sample,method,iteration,phase,relative_residual,relative_energy_error\n');
log_online(log_id,['Online iterations: histories are reported after each timed solve.\n' ...
    'Online total = required GMG setup + solve. A,b assembly is reported separately.\n' ...
    'Iteration residuals are recursive; final true residuals are recomputed.\n' ...
    'CG break-even baseline includes actual times of nonconverged runs.\n']);
[affine,~]=assemble_affine_components(config.nelems);
timer=tic; cache=build_gmg_affine_cache(affine.A_components,config.nelems);
shared_setup_seconds=toc(timer);
if ~measure_baselines, shared_setup_seconds=reference_run.shared_setup_seconds; end
nv=numel(variants); nm=nv+2; ntest=config.ntest;
names=[{'CG','GMG-FCG'},cellfun(@(v) v.label,variants,'UniformOutput',false)];
bases=cell(nv,1); reduced=cell(nv,1); fine=cell(nv,1);
basis_load_seconds=zeros(nv,1);
for k=1:nv
    c=variants{k}.config; fine{k}=anisotropic_fine_config(c);
    rank=correction_rank_config(c,fine{k}); timer=tic;
    [bases{k},reduced{k}]=load_projection_bases(c.basis_dir,c.nelems,c.memory, ...
        c.total_aware_level,c.tau_rel,fine{k},rank);
    basis_load_seconds(k)=toc(timer);
end
mu_test=sample_anisotropic_parameters(ntest,config.test_seed,0.25);
runs=cell(ntest,nm); rows=cell(ntest*nm,1); spd_rows=cell(ntest,1);
reference_rows=zeros(ntest,3); geometry_rows=cell(0,1);
for sample=1:ntest
    mu=mu_test(sample,:);
    log_online(log_id,'\n[Sample %d/%d] mu=%s\n',sample,ntest,mat2str(mu,8));
    assembly_timer=tic;
    [A,b]=assemble_anisotropic_system(affine,mu);
    assembly_seconds=toc(assembly_timer);
    timer=tic; data=setup_anisotropic_gmg_from_affine_cache(A,cache,mu,config);
    setup_seconds=toc(timer);
    probe=verify_gmg_spd(data,@(r) apply_anisotropic_gmg(r,data),config.test_seed+sample);
    probe.local_setup_seconds=setup_seconds;
    if ~measure_baselines
        assert(isequal(reference_run.test_parameters(sample,2:end),mu));
        setup_seconds=reference_run.gmg_spd.setup_seconds(sample);
        if ismember('assembly_seconds',reference_run.performance.Properties.VariableNames)
            assembly_seconds=reference_run.performance.assembly_seconds( ...
                reference_run.performance.sample==sample & strcmp(reference_run.performance.method,'CG'));
        end
    end
    probe.sample=sample; probe.setup_seconds=setup_seconds; spd_rows{sample}=probe;
    ref_file=fullfile(reference_folder,sprintf('sample_%02d.mat',sample));
    if measure_baselines
    timer=tic; exact=zeros(size(b)); reference_flag=1;
    % Restart with the true residual if recursive residual drift is significant.
    for refinement=1:3
        [exact,reference_history,reference_flag]=cg_solve(A,b,config.reference_tol/10, ...
            config.reference_maxit,exact);
        reference_residual=norm(b-A*exact)/max(norm(b),eps);
        log_online(log_id,'  Reference pass %d: iterations=%d flag=%d true_residual=%.6e target=%.6e\n', ...
            refinement,numel(reference_history)-1,reference_flag,reference_residual,config.reference_tol);
        if reference_flag==0 && reference_residual<=config.reference_tol, break; end
    end
    reference_rows(sample,:)=[sample,toc(timer),reference_residual];
    assert(reference_flag==0 && isfinite(reference_residual) && reference_residual<=config.reference_tol, ...
        'Reference sample %d failed: flag=%d, true residual=%.17e, target=%.17e, ratio=%.6g.', ...
        sample,reference_flag,reference_residual,config.reference_tol,reference_residual/config.reference_tol);
    log_online(log_id,'  GMG setup=%.6fs. Starting CG...\n',setup_seconds);
    timer=tic;
    [u,h,flag,eh,diagnostic_seconds]=cg_solve(A,b,config.tol,config.maxit,[],[],exact);
    cg=struct('solve_time',toc(timer)-diagnostic_seconds,'iterations',numel(h)-1, ...
        'flag',flag,'true_relative_residual',norm(b-A*u)/max(norm(b),eps), ...
        'residual_history',h,'Ainv_residual_history',eh);
    runs{sample,1}=cg;
    rows{nm*(sample-1)+1}=report_online_run(sample,names{1},cg,assembly_seconds,0, ...
        config,log_id,history_id);
    log_online(log_id,'  Starting GMG-FCG...\n');
    gmg=run_gmg_fcg_timed(A,b,config.tol,config.maxit,config.baseline_memory,data,exact);
    runs{sample,2}=rmfield(gmg,'solution');
    rows{nm*(sample-1)+2}=report_online_run(sample,names{2},runs{sample,2},assembly_seconds,setup_seconds, ...
        config,log_id,history_id);
    save(ref_file,'exact');
    else
        load(ref_file,'exact');
        assert(norm(b-A*exact)/max(norm(b),eps)<=config.reference_tol);
        reference_rows(sample,:)=table2array(reference_run.reference(sample,:));
        for method=1:2
            runs{sample,method}=reference_run.runs{sample,method};
            rr=reference_run.performance(reference_run.performance.sample==sample & strcmp(reference_run.performance.method,names{method}),:);
            assert(height(rr)==1);
            % Normalize references from either timing convention without changing the archive.
            rr.assembly_seconds=assembly_seconds;
            rr.total_seconds=rr.gmg_setup_seconds+rr.solve_seconds;
            rows{nm*(sample-1)+method}=table2struct(rr);
        end
    end
    setup=[0,setup_seconds,zeros(1,nv)];
    for k=1:nv
        c=variants{k}.config;
        log_online(log_id,'  Starting %s: ranks=%s, t=%d...\n',names{k+2},mat2str(variants{k}.ranks(:)'),c.memory);
        rom=solve_msrb_fcg_gmg(A,b,mu,bases{k},reduced{k},config.tol,config.maxit, ...
            c.memory,exact,data,fine{k});
        setup(k+2)=setup_seconds*(rom.gmg_application_count>0);
        runs{sample,k+2}=rmfield(rom,'solution');
        rows{nm*(sample-1)+k+2}=report_online_run(sample,names{k+2},runs{sample,k+2}, ...
            assembly_seconds,setup(k+2),config,log_id,history_id);
        cumulative=1; uninterrupted=true;
        for step=1:numel(rom.fcg_diagnostics)
            q=rom.fcg_diagnostics{step};
            if isempty(q), uninterrupted=false; continue; end
            q.sample=sample; q.step=step; q.method=names{k+2}; q.memory=c.memory;
            q.cos_theta=sqrt(max(q.cos2_theta,0));
            q.measured_gain=q.epsilon_squared-q.rho_squared_actual;
            q.identity_gain=q.cos2_theta*(1-q.epsilon_squared)/(1-q.cos2_theta);
            q.relative_energy_error=rom.Ainv_residual_history(step+1);
            q.one_step_energy_bound=sqrt(max(q.epsilon_squared,0))*rom.Ainv_residual_history(step);
            cumulative=cumulative*sqrt(max(q.epsilon_squared,0));
            q.cumulative_energy_bound=NaN;
            if uninterrupted, q.cumulative_energy_bound=cumulative; end
            geometry_rows{end+1,1}=q;
        end
    end
    % Preserve completed sample timings, including CG failures, before proceeding.
    writetable(struct2table(vertcat(rows{1:nm*sample})),fullfile(output,'online_per_sample.csv'));
    log_online(log_id,'[Sample %d/%d] All method histories and timings saved.\n',sample,ntest);
end
performance=struct2table(vertcat(rows{:}));
geometry=table();
if ~isempty(geometry_rows), geometry=struct2table(vertcat(geometry_rows{:})); end
avg=cell(nm,1);
for method=1:nm
    q=performance(strcmp(performance.method,names{method}),:);
    offline=0; basis_vectors=0; startup=0;
    if method==2, startup=startup+shared_setup_seconds; end
    if method>2
        offline=variants{method-2}.offline_seconds;
        basis_vectors=sum(variants{method-2}.ranks);
        % Conservative deployment policy: provision fallback hierarchy once.
        startup=startup+shared_setup_seconds+basis_load_seconds(method-2);
    end
    avg{method}=struct('method',names{method},'test_count',height(q), ...
        'all_converged',all(q.converged),'failed_count',sum(~q.converged), ...
        'mean_iterations',mean(q.iterations),'mean_true_relative_residual',mean(q.true_relative_residual), ...
        'max_true_relative_residual',max(q.true_relative_residual), ...
        'assembly_seconds',mean(q.assembly_seconds),'gmg_setup_seconds',mean(q.gmg_setup_seconds), ...
        'solve_seconds',mean(q.solve_seconds),'total_seconds',mean(q.total_seconds), ...
        'basis_vectors',basis_vectors,'offline_seconds',offline,'startup_seconds',startup);
end
average=struct2table(vertcat(avg{:}));
average.speedup_vs_cg=average.total_seconds(1)./average.total_seconds;
average.speedup_vs_gmg=average.total_seconds(2)./average.total_seconds;
average.N_BE_vs_cg=NaN(nm,1); average.N_BE_vs_gmg=NaN(nm,1);
average.N_BE_vs_cg_uses_failed_runs=false(nm,1);
[average,snapshot_costs]=anisotropic_account_snapshot_cost(average,variants);
average.pareto_optimal=false(nm,1);
for method=3:nm
    other=3:nm;
    dominated=average.all_converged(other) & ...
        average.basis_vectors(other)<=average.basis_vectors(method) & ...
        average.total_seconds(other)<=average.total_seconds(method) & ...
        (average.basis_vectors(other)<average.basis_vectors(method) | ...
        average.total_seconds(other)<average.total_seconds(method));
    average.pareto_optimal(method)=average.all_converged(method) && ~any(dominated);
end
result=struct('config',config,'names',{names},'test_parameters',[(1:ntest)',mu_test], ...
    'runs',{runs},'performance',performance,'average_performance',average, ...
    'geometry',geometry,'gmg_spd',struct2table(vertcat(spd_rows{:})), ...
    'shared_setup_seconds',shared_setup_seconds,'basis_load_seconds',basis_load_seconds, ...
    'snapshot_costs',{snapshot_costs},'break_even_cost_version','snapshot-and-training-v2', ...
    'reference',array2table(reference_rows,'VariableNames',{'sample','seconds','true_relative_residual'}), ...
    'timing_definition','Online total = required GMG setup + solve. Full-order A,b assembly is recorded separately and excluded from speedups and break-even savings. N_BE uses snapshot solves plus ROM training. GMG hierarchy construction and basis loading are reported separately. Reporting is outside solver timing.', ...
    'cg_break_even_policy','Recorded mean CG time over all test samples, including nonconverged runs. ROM convergence remains required.', ...
    'iteration_history_file',fullfile(output,'online_iteration_history.csv'), ...
    'iteration_log_file',fullfile(output,'online_iterations.log'));
log_online(log_id,'\nCG timing baseline: %d/%d failed, mean total=%.6fs (all samples included).\n', ...
    average.failed_count(1),ntest,average.total_seconds(1));
print_anisotropic_online_average(average,log_id);
write_paper_table(average,fullfile(output,'table10_online'));
writetable(performance,fullfile(output,'online_per_sample.csv'));
writetable(result.gmg_spd,fullfile(output,'gmg_spd_setup.csv'));
writetable(result.reference,fullfile(output,'reference_verification.csv'));
writematrix(result.test_parameters,fullfile(output,'test_parameters.csv'));
if ~isempty(geometry), writetable(geometry,fullfile(output,'energy_bounds_geometry.csv')); end
[~,stem,ext]=fileparts(output);
run_name=[stem ext];
plot_dir=fullfile(anisotropic_results_dir(),'plot','table_10_baselines',run_name);
if ~isfolder(plot_dir), mkdir(plot_dir); end
plot_santo_paper(result,plot_dir);
end

function row = report_online_run(sample,method,q,assembly_seconds,setup_seconds,config,log_id,history_id)
% Report saved histories after the solver timer has stopped. No solver replay.
converged=q.flag==0 && isfinite(q.true_relative_residual) && q.true_relative_residual<=config.tol;
status='converged';
if ~converged
    if q.flag==1 && q.iterations>=config.maxit, status='iteration-limit';
    elseif q.flag==0, status='true-residual-failed';
    else, status='solver-failed'; end
end
row=struct('sample',sample,'method',method,'iterations',q.iterations,'flag',q.flag, ...
    'true_relative_residual',q.true_relative_residual,'converged',converged, ...
    'assembly_seconds',assembly_seconds,'gmg_setup_seconds',setup_seconds, ...
    'solve_seconds',q.solve_time,'total_seconds',setup_seconds+q.solve_time);
log_online(log_id,'  %s history: iteration | phase | relative residual | relative energy error\n',method);
csv_method=strrep(method,'"','""');
for index=1:numel(q.residual_history)
    iteration=index-1;
    if iteration==0, phase='initial';
    elseif strcmp(method,'CG'), phase='CG';
    elseif isfield(q,'rom_step_history') && q.rom_step_history(iteration), phase='ROM';
    else, phase='GMG'; end
    residual=q.residual_history(index); energy=q.Ainv_residual_history(index);
    line=sprintf('    %5d | %-7s | %.6e | %.6e\n',iteration,phase,residual,energy);
    fprintf(log_id,'%s',line);
    if iteration==0 || mod(iteration,config.online_log_stride)==0 || iteration==q.iterations
        fprintf(1,'%s',line);
    end
    fprintf(history_id,'%d,"%s",%d,%s,%.17g,%.17g\n',sample,csv_method,iteration,phase,residual,energy);
end
log_online(log_id,['  %s finished: iterations=%d flag=%d status=%s true_residual=%.6e; ' ...
    'assembly=%.6fs solve=%.6fs setup=%.6fs total=%.6fs\n'], ...
    method,q.iterations,q.flag,status,q.true_relative_residual,assembly_seconds,q.solve_time,setup_seconds,row.total_seconds);
if isfield(q,'trajectory_build_time')
    log_online(log_id,'    ROM construction/application=%.6fs; fine/GMG application=%.6fs; GMG steps=%d\n', ...
        q.trajectory_build_time,q.fine_application_time,q.gmg_application_count);
end
end

function log_online(log_id,varargin)
message=sprintf(varargin{:});
fprintf(1,'%s',message);
fprintf(log_id,'%s',message);
end

function plot_santo_paper(result,output)
sample=result.config.figure_sample;
validateattributes(sample,{'numeric'},{'scalar','integer','>=',1,'<=',size(result.runs,1)});
fig=figure('Visible','off','Color','w','Position',[100 100 1100 430]);
cleanup=onCleanup(@() close(fig));
tiledlayout(fig,1,2);
ax=nexttile; hold(ax,'on');
for method=1:numel(result.names)
    h=result.runs{sample,method}.residual_history;
    semilogy(ax,0:numel(h)-1,max(h,realmin),'DisplayName',result.names{method});
end
set(ax,'YScale','log'); grid(ax,'on'); xlabel(ax,'Iteration');
ylabel(ax,'Relative residual ||r_m||_2 / ||b||_2'); legend(ax,'Location','best');
ax=nexttile; hold(ax,'on');
method=find(strcmp(result.names,'ROM-adaptive'),1);
if isempty(method), method=numel(result.names); end
h=result.runs{sample,method}.Ainv_residual_history;
semilogy(ax,0:numel(h)-1,max(h,realmin),'-o','DisplayName','Measured A-energy error');
d=result.geometry;
if ~isempty(d)
    q=d(d.sample==sample & strcmp(d.method,result.names{method}),:);
    semilogy(ax,q.step,max(q.one_step_energy_bound,realmin),'--s','DisplayName','One-step energy bound');
    semilogy(ax,q.step,max(q.cumulative_energy_bound,realmin),':d','DisplayName','Product energy bound');
end
set(ax,'YScale','log'); grid(ax,'on'); xlabel(ax,'Iteration');
ylabel(ax,'||u^*-u_m||_A / ||u^*||_A'); legend(ax,'Location','best');
exportgraphics(fig,fullfile(output,'figure6_residual_energy.png'),'Resolution',200);
exportgraphics(fig,fullfile(output,'figure6_residual_energy.pdf'),'ContentType','vector');
clear cleanup
fig=figure('Visible','off'); cleanup=onCleanup(@() close(fig));
q=result.average_performance(3:end,:);
scatter(q.basis_vectors,q.total_seconds,55,'filled');
text(q.basis_vectors,q.total_seconds,string(q.method),'VerticalAlignment','bottom');
xlabel('Total retained basis vectors'); ylabel('Mean online seconds'); grid on;
exportgraphics(fig,fullfile(output,'pareto_storage_time.png'),'Resolution',200);
end
