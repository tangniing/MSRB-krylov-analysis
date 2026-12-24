function result = online_isotropic_paired(config,variants,output)
% Shared A,b,reference,GMG setup; rotated repeated solves with raw timing audit.
timer=tic; [affine,mesh]=assemble_affine_components(config.nelems,config.model_definition);
affine_seconds=toc(timer);
timer=tic; geometry=build_isotropic_gmg_geometry(config.nelems); geometry_seconds=toc(timer);

nv=numel(variants);
if isfield(config,'variant_names')
    rom_names=config.variant_names(:)';
    assert(numel(rom_names)==nv && numel(unique(rom_names))==nv);
    assert(~any(ismember(rom_names,{'GMG-FCG','CG'})));
else
    assert(nv==2); rom_names={'ROM-adaptive','ROM-fixed'};
end
names=[rom_names,{'GMG-FCG','CG'}]; nm=numel(names);

charge_all_rom=isfield(config,'gmg_setup_charge') && strcmp(config.gmg_setup_charge,'all-rom');
if isfield(config,'gmg_setup_charge')
    assert(ismember(config.gmg_setup_charge,{'used','all-rom'}));
end
figure_stem='adaptive_fixed_residual_energy';
if isfield(config,'variant_names'), figure_stem='comparison_residual_energy'; end
models=cell(1,nv); load_seconds=zeros(nv,1);
for k=1:nv
    c=variants{k}.config; fine=isotropic_fine_config(c); rank=correction_rank_config(c,fine);
    timer=tic;
    [U,A0,A1,files]=load_projection_bases(c.basis_dir,numel(mesh.free),c.memory, ...
        c.total_aware_level,c.tau_rel,fine,rank,c.model_definition);
    load_seconds(k)=toc(timer);
    assert(numel(U)==c.total_aware_level,'The paired run requires every requested ROM level.');
    models{k}=struct('config',c,'fine',fine,'rank',rank,'U',{U},'A0',{A0},'A1',{A1},'files',{files});
end

ntest=config.ntest; repeats=config.online_timing_repeats;
stream=RandStream('mt19937ar','Seed',config.test_seed);
bounds=config.model_definition.parameter_bounds;
mu_test=bounds(:,1)'+rand(stream,ntest,2).*diff(bounds,1,2)';

runs=cell(ntest,nm); rows=cell(ntest*nm,1);
raw=cell(ntest*nm*repeats,1); raw_count=0;
shared_rows=cell(ntest,1); spd_rows=cell(ntest,1); warmup_seconds=0;
solutions=cell(1,nv); nodal_residuals=cell(1,nv);
if config.save_solution_fields
    for k=1:nv
        solutions{k}=zeros(size(mesh.nodes,1),ntest);
        nodal_residuals{k}=zeros(size(mesh.nodes,1),ntest);
    end
end

for sample=1:ntest
    mu=mu_test(sample,:); timer=tic;
    A=evaluate_affine_matrix(affine,mu(1));
    b=evaluate_affine_rhs(affine,mu(1),mu(2));
    assembly_seconds=toc(timer);

    timer=tic; gmg=setup_isotropic_gmg(A,config.nelems,geometry,config);
    setup_seconds=toc(timer);
    spd=verify_gmg_spd(gmg,@(r) apply_isotropic_gmg(r,gmg),config.test_seed+sample);
    spd.sample=sample; spd.setup_seconds=setup_seconds; spd_rows{sample}=spd;

    timer=tic; exact=zeros(size(b)); reference_flag=1;
    for refinement=1:3
        tolerance=config.reference_tol;
        if refinement>1, tolerance=tolerance/10; end
        [exact,~,reference_flag]=cg_solve(A,b,tolerance,config.reference_maxit,exact);
        reference_residual=norm(b-A*exact)/max(norm(b),eps);
        if reference_flag==0 && reference_residual<=config.reference_tol, break; end
    end
    reference_seconds=toc(timer);
    assert(reference_flag==0 && isfinite(reference_residual) && reference_residual<=config.reference_tol, ...
        'poi:ReferenceNotConverged','Shared reference failed at sample %d.',sample);
    shared_rows{sample}=struct('sample',sample,'mu1',mu(1),'mu2',mu(2), ...
        'assembly_seconds',assembly_seconds,'gmg_setup_seconds',setup_seconds, ...
        'reference_seconds',reference_seconds,'reference_true_residual',reference_residual, ...
        'assembly_count',1,'gmg_setup_count',1,'reference_count',1,'reference_passes',refinement);

    if sample==1 && config.online_warmup
        timer=tic;
        for method=1:nm
            warm=solve_method(method,A,b,mu,exact,gmg,models,config); %#ok<NASGU>
        end
        warmup_seconds=toc(timer); clear warm
    end

    seconds=zeros(repeats,nm); measured=cell(1,nm);

    for repetition=1:repeats
        order=circshift(1:nm,[0,mod(sample+repetition-2,nm)]);
        for position=1:nm
            method=order(position);
            q=solve_method(method,A,b,mu,exact,gmg,models,config);
            seconds(repetition,method)=q.solve_time;
            raw_count=raw_count+1;
            raw{raw_count}=struct('sample',sample,'repetition',repetition,'position',position, ...
                'method',names{method},'solve_seconds',q.solve_time,'iterations',q.iterations, ...
                'flag',q.flag,'true_relative_residual',q.true_relative_residual);

            if repetition==1
                if method<=nv && config.save_solution_fields
                    solutions{method}(mesh.free,sample)=q.solution;
                    solutions{method}(mesh.boundary,sample)=affine.uD_constant+mu(2)*affine.uD_mu2;
                    nodal_residuals{method}(mesh.free,sample)=(b-A*q.solution)/max(norm(b),eps);
                end
                measured{method}=rmfield(q,'solution');
            else
                assert(q.iterations==measured{method}.iterations && q.flag==measured{method}.flag, ...
                    'poi:RepeatMismatch','Numerical outcome changed between timing repeats.');
                assert(q.gmg_application_count==measured{method}.gmg_application_count, ...
                    'poi:RepeatMismatch','GMG usage changed between timing repeats.');
                measured{method}.true_relative_residual=max( ...
                    measured{method}.true_relative_residual,q.true_relative_residual);
            end
        end
    end

    for method=1:nm
        q=measured{method}; q.solve_time=median(seconds(:,method));
        charged_setup=setup_seconds*(q.gmg_application_count>0);
        if charge_all_rom && method<=nv, charged_setup=setup_seconds; end
        rows{nm*(sample-1)+method}=struct('sample',sample,'method',names{method}, ...
            'iterations',q.iterations,'flag',q.flag,'true_relative_residual',q.true_relative_residual, ...
            'converged',q.flag==0 && isfinite(q.true_relative_residual) && q.true_relative_residual<=config.tol, ...
            'assembly_seconds',assembly_seconds,'gmg_setup_measured_seconds',setup_seconds, ...
            'gmg_setup_seconds',charged_setup,'gmg_application_count',q.gmg_application_count, ...
            'solve_seconds',q.solve_time,'total_seconds',assembly_seconds+charged_setup+q.solve_time);
        runs{sample,method}=q;
    end
    fprintf('[%d/%d] iterations %s: %s\n',sample,ntest,strjoin(names,', '), ...
        mat2str(cellfun(@(q) q.iterations,measured)));
end

performance=struct2table(vertcat(rows{:}));
shared=struct2table(vertcat(shared_rows{:}));
raw=struct2table(vertcat(raw{:})); spd=struct2table(vertcat(spd_rows{:}));
average=average_table(performance,names);
average.offline_seconds=[cellfun(@(v) v.offline_seconds,variants(:));0;0];
average.basis_vectors=[cellfun(@(v) sum(v.ranks),variants(:));0;0];

result=struct('config',config,'names',{names},'runs',{runs},'performance',performance, ...
    'average_performance',average,'raw_timings',raw,'shared_costs',shared, ...
    'test_parameters',[(1:ntest)',mu_test],'gmg_spd',spd, ...
    'gmg_geometry_seconds',geometry_seconds,'affine_assembly_seconds',affine_seconds, ...
    'basis_load_seconds',load_seconds,'warmup_seconds',warmup_seconds, ...
    'timing_definition_version','paired-shared-setup-median-v1');
result.gmg_setup_charge='used';
if charge_all_rom
    result.gmg_setup_charge='all-rom';
    result.timing_definition_version='sensitivity-shared-setup-all-rom-median-v1';
end
writetable(performance,fullfile(output,'performance.csv'));
writetable(average,fullfile(output,'average_performance.csv'));
writetable(shared,fullfile(output,'shared_setup_reference.csv'));
writetable(raw,fullfile(output,'timing_repeats.csv'));
writetable(spd,fullfile(output,'gmg_spd_setup.csv'));
writematrix(result.test_parameters,fullfile(output,'test_parameters.csv'));

paired=array2table([(1:ntest)',mu_test,cellfun(@(r) r.iterations,runs)], ...
    'VariableNames',[{'sample','mu1','mu2'},matlab.lang.makeValidName(strcat(names,'_iterations'))]);
if ~isfield(config,'variant_names')
    paired.Properties.VariableNames(4:5)={'adaptive_iterations','fixed_iterations'};
    paired.fixed_minus_adaptive=paired.fixed_iterations-paired.adaptive_iterations;
end
writetable(paired,fullfile(output,'iteration_comparison.csv'));

for k=1:nv
    export_variant(result,models{k},k,solutions{k},nodal_residuals{k});
end
comparison_dir=models{1}.config.plot_dir;
if isfield(config,'variant_names'), comparison_dir=config.plot_dir; end
if ~isfolder(comparison_dir), mkdir(comparison_dir); end
plot_comparison(result,comparison_dir,figure_stem);

% Shared comparison reports accompany each policy's ordinary online outputs.
shared_files={'performance.csv','average_performance.csv','shared_setup_reference.csv', ...
    'timing_repeats.csv','gmg_spd_setup.csv','test_parameters.csv','iteration_comparison.csv'};
for k=1:nv
    destination=models{k}.config.output_parent;
    if strcmp(destination,output), continue; end
    for j=1:numel(shared_files)
        copyfile(fullfile(output,shared_files{j}),fullfile(destination,shared_files{j}));
    end
end
end

function q = solve_method(method,A,b,mu,exact,gmg,models,config)
nv=numel(models);
if method<=nv
    m=models{method};
    q=solve_msrb_fcg_gmg(A,b,mu(1),m.U,m.A0,m.A1,config.tol,config.maxit, ...
        m.config.memory,exact,gmg,m.fine);
elseif method==nv+1
    memory=config.memory;
    if isfield(config,'baseline_memory'), memory=config.baseline_memory; end
    q=run_gmg_fcg_timed(A,b,config.tol,config.maxit,memory,gmg,exact);
    q.gmg_application_count=q.iterations;
else
    timer=tic;
    [u,h,flag,eh,diagnostic]=cg_solve(A,b,config.tol,config.maxit,[],[],exact);
    elapsed=toc(timer)-diagnostic;
    q=struct('solution',u,'residual_history',h,'Ainv_residual_history',eh, ...
        'flag',flag,'iterations',numel(h)-1,'solve_time',elapsed, ...
        'true_relative_residual',norm(b-A*u)/max(norm(b),eps),'gmg_application_count',0);
end
end

function average = average_table(performance,names)
rows=cell(numel(names),1);
for k=1:numel(names)
    q=performance(strcmp(performance.method,names{k}),:);
    rows{k}=struct('method',names{k},'iterations',mean(q.iterations), ...
        'true_relative_residual',mean(q.true_relative_residual), ...
        'max_true_relative_residual',max(q.true_relative_residual),'all_converged',all(q.converged), ...
        'assembly_seconds',mean(q.assembly_seconds),'gmg_setup_seconds',mean(q.gmg_setup_seconds), ...
        'solve_seconds',mean(q.solve_seconds),'total_seconds',mean(q.total_seconds));
end
average=struct2table(vertcat(rows{:}));
end

function export_variant(shared,model,k,solutions,nodal_residuals)
c=model.config; output=c.output_parent;
nv=numel(shared.names)-2;
columns=[k,nv+1,nv+2]; old_names={'Correction-ROM-FCG','GMG-FCG','CG'};
selected_names=shared.names(columns);
performance=shared.performance(ismember(shared.performance.method,selected_names),:);
for j=1:3
    performance.method(strcmp(performance.method,selected_names{j}))={old_names{j}};
end

online_result=struct('config',c,'fine_config',model.fine,'rank_config',model.rank, ...
    'runs',{shared.runs(:,columns)},'performance',performance, ...
    'average_performance',average_table(performance,old_names), ...
    'test_parameters',shared.test_parameters,'basis_files',{model.files},'gmg_spd',shared.gmg_spd, ...
    'gmg_geometry_seconds',shared.gmg_geometry_seconds, ...
    'reference_relative_residuals',shared.shared_costs.reference_true_residual, ...
    'reference_seconds',shared.shared_costs.reference_seconds, ...
    'timing_definition_version',shared.timing_definition_version, ...
    'gmg_setup_charge',shared.gmg_setup_charge);

records=cell(c.maxit,c.ntest);

for sample=1:c.ntest
    q=online_result.runs{sample,1}.fcg_diagnostics;
    records(1:numel(q),sample)=q;
end
online_result.geometry_diagnostics=fcg_diagnostic_table(records);
online_result.energy_bounds=energy_table(online_result.runs(:,1));
online_result.energy_bound_scope='all-completed-fcg-steps';

tag=sprintf('Nw_%d_taurel_%.15g_tmemory_%g%s%s', ...
    c.total_aware_level,c.tau_rel,c.memory,model.rank.tag,model.fine.tag);
file=@(stem) fullfile(output,[stem '_' tag '.txt']);
writetable(performance,file('performance'),'Delimiter','tab');
writetable(online_result.average_performance,file('average_performance'),'Delimiter','tab');
writematrix(shared.test_parameters,file('test_parameters'),'Delimiter','tab');
writematrix([c.nelems,c.total_aware_level,c.tol,c.maxit],file('plot_metadata'),'Delimiter','tab');
writetable(online_result.energy_bounds,fullfile(output,'energy_bounds.txt'),'Delimiter','tab');
writetable(shared.gmg_spd,fullfile(output,'gmg_spd_setup.csv'));

stems={'tar_fcg_gmg','gmg_fcg','cg'};
for method=1:3
    residual=NaN(c.maxit+1,c.ntest); energy=residual;

    for sample=1:c.ntest
        q=online_result.runs{sample,method};
        residual(1:numel(q.residual_history),sample)=q.residual_history;
        energy(1:numel(q.Ainv_residual_history),sample)=q.Ainv_residual_history;
    end
    writematrix(residual,file([stems{method} '_residual_history']),'Delimiter','tab');
    writematrix(energy,file([stems{method} '_Ainv_residual_history']),'Delimiter','tab');
end

if c.save_solution_fields
    writematrix(solutions,file('tar_fcg_gmg_solutions'),'Delimiter','tab');
    writematrix(nodal_residuals,file('tar_fcg_gmg_nodal_residuals'),'Delimiter','tab');
end
save(fullfile(output,['online_summary_' tag '.mat']),'online_result','-v7.3');
plot_isotropic_protocol(online_result,c.plot_dir);
end

function data = energy_table(runs)
rows=zeros(0,12);

for sample=1:numel(runs)
    q=runs{sample}; h=q.Ainv_residual_history; cumulative=h(1);
    for step=1:q.iterations
        epsilon=q.inexactness(step); cumulative=cumulative*epsilon;
        row=[sample,step,h(step+1),epsilon*h(step),cumulative,NaN, ...
            h(step+1)/h(step),NaN,NaN,NaN,epsilon,q.rom_step_history(step)];
        d=q.fcg_diagnostics{step};
        if ~isempty(d)
            row([6,8,9,10])=[sqrt(max(d.cos2_theta,0)),d.identity_defect, ...
                sqrt(max(d.rho_squared_identity,0))*h(step),d.geometry_violation];
        end
        rows(end+1,:)=row;
    end
end
data=array2table(rows,'VariableNames',{'sample','step','relative_energy_error', ...
    'one_step_energy_bound','cumulative_energy_bound','cos_theta','actual_contraction', ...
    'identity_defect','geometry_prediction','geometry_violation','epsilon','is_rom_step'});
end

function plot_comparison(result,output,stem)
fig=figure('Visible','off','Color','w','Position',[100 100 1100 430]);
cleanup=onCleanup(@() close(fig)); tiledlayout(fig,1,2);

ax=nexttile; hold(ax,'on');
for k=1:numel(result.names)
    h=result.runs{1,k}.residual_history;
    semilogy(ax,0:numel(h)-1,max(h,realmin),'DisplayName',result.names{k});
end
set(ax,'YScale','log'); grid(ax,'on'); xlabel(ax,'Iteration');
ylabel(ax,'Relative residual'); legend(ax,'Location','best');

ax=nexttile; hold(ax,'on');
for k=1:numel(result.names)-2
    h=result.runs{1,k}.Ainv_residual_history;
    semilogy(ax,0:numel(h)-1,max(h,realmin),'-o','DisplayName',result.names{k});
end
set(ax,'YScale','log'); grid(ax,'on'); xlabel(ax,'Iteration');
ylabel(ax,'Relative A-energy error'); legend(ax,'Location','best');

exportgraphics(fig,fullfile(output,[stem '.png']),'Resolution',200);
exportgraphics(fig,fullfile(output,[stem '.pdf']),'ContentType','vector');
end
