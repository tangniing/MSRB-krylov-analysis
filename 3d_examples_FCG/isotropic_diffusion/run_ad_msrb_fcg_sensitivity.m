%RUN_AD_MSRB_FCG_SENSITIVITY Six ROM configurations with one shared online experiment.
% Edit this block, then Run. Each parameter's A, b, reference and GMG are built
% once. All six ROM methods are charged the same assembly and GMG setup costs.
sensi_root=fileparts(mfilename('fullpath'));
sensi_config=struct();

% Columns: Nw, memory t, first relative target, target growth factor.
sensi_config.settings=[2 1 1e-2 1; ...      % [1e-2 1e-2]
                       3 1 1e-2 1; ...      % [1e-2 1e-2 1e-2]
                       2 1 1e-3 100; ...    % [1e-3 1e-1]
                       2 1 1e-1 1e-2; ...   % [1e-1 1e-3]
                       3 1 1e-1 1; ...      % [1e-1 1e-1 1e-1]
                       3 3 1e-1 1];         % [1e-1 1e-1 1e-1]

sensi_config.nelems=[80 80 80];
sensi_config.parameter_bounds=[2 3;2 3];
sensi_config.snapshot_dir=fullfile(isotropic_results_dir(),'data','unshifted-box2-3','grid80x80x80');
sensi_config.output_root=isotropic_results_dir();
sensi_config.reuse_batch_dir=''; % Optional previous batch; reuse matching trained bases only.

sensi_config.gmg_smoother='symmetric-gauss-seidel';
sensi_config.gmg_jacobi_weight=2/3;
sensi_config.baseline_memory=1; % Fixed GMG-FCG baseline; ROMs use their own t.
sensi_config.memory=1;

sensi_config.eps_svd_initial=1e-1;
sensi_config.alpha_svd=.1;
sensi_config.first_level_selection='tau-rel';
sensi_config.evaluation_sample_count=10;
sensi_config.validation_strategy='representative';
sensi_config.active_tolerance=1e-10;
sensi_config.fcg_batch_size=1;

sensi_config.pod_metric='euclidean';
sensi_config.svd_method='standard';

sensi_config.ntest=30;
sensi_config.test_seed=10086;
sensi_config.tol=1e-10;
sensi_config.maxit=1000;
sensi_config.reference_tol=1e-13;
sensi_config.reference_maxit=5000;

sensi_config.online_warmup=true;
sensi_config.online_timing_repeats=3;
sensi_config.save_solution_fields=false;
sensi_config.gmg_setup_charge='all-rom';
sensi_config.diagnostic_sample=18;

if exist('poi_sensi_overrides','var')
    sensi_fields=fieldnames(poi_sensi_overrides);
    for sensi_k=1:numel(sensi_fields)
        sensi_config.(sensi_fields{sensi_k})=poi_sensi_overrides.(sensi_fields{sensi_k});
    end
end

sensi_workflow_result=execute_sensitivity(sensi_root,sensi_config);

function result=execute_sensitivity(root,config)
oldpath=path; cleanup=onCleanup(@() path(oldpath)); %#ok<NASGU>
addpath(root,fullfile(root,'solvers'),fullfile(root,'spatial_discretization'), ...
    fullfile(root,'materials'));

validateattributes(config.settings,{'numeric'},{'real','finite','size',[6 4]});
validateattributes(config.nelems,{'numeric'},{'vector','numel',3,'integer','>=',2});
validateattributes(config.ntest,{'numeric'},{'scalar','integer','positive'});
validateattributes(config.online_timing_repeats,{'numeric'},{'scalar','integer','positive'});
validateattributes(config.online_warmup,{'logical'},{'scalar'});
validateattributes(config.diagnostic_sample,{'numeric'},{'scalar','integer','positive','<=',config.ntest});
validateattributes(config.tol,{'numeric'},{'scalar','>',0,'<',1});
assert(config.reference_tol>0 && config.reference_tol<config.tol);
assert(strcmp(config.gmg_setup_charge,'all-rom'),'Sensitivity comparison charges the common setup to all ROMs.');
config.model_definition=isotropic_config_model(config);
gmg_smoother_config(config);
config.update_mode='adaptive'; config.run_mode='adaptive';
config.validation_sample_count=config.evaluation_sample_count;

config.fine_preconditioner='zero'; config.rank_selection='auto';
config.rank_criterion='rom'; config.rank_evaluator='incremental';
config.compare_rank_evaluators=false;
config.variant_names=arrayfun(@(k) sprintf('AD-MSRB-FCG-%d',k),1:6,'UniformOutput',false);

% Validate all schedules before starting any numerical work.
for k=1:6
    validateattributes(config.settings(k,2),{'numeric'},{'scalar','integer','nonnegative'});
    isotropic_tau_schedule(config.settings(k,3),config.settings(k,4),config.settings(k,1));
end

snapshot_seconds=recorded_snapshot_seconds(config.snapshot_dir);
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
batch_name=['shared-six-' stamp];
offline=fullfile(config.output_root,'offline-results',batch_name);
output=fullfile(config.output_root,'online-results',batch_name);
config.plot_dir=fullfile(config.output_root,'plot',batch_name);
assert(~isfolder(output)); mkdir(output);
log=workflow_worklog('start',fullfile(output,'worklogs'),'run_ad_msrb_fcg_sensitivity');
log.archive_dirs={offline,output};
try
    variants=cell(1,6);
    fprintf('Shared sensitivity experiment: %s\n',output);
    fprintf('Settings [Nw, t, tau_1, growth]:\n'); disp(config.settings);
    fprintf(['Per parameter: one assembly, one GMG setup, one reference shared by all methods.\n' ...
        'All six ROMs are charged the same full GMG setup, including queries that converge in ROM steps.\n' ...
        'CG is charged no GMG setup. Warmup/reference/diagnostics are excluded from online costs.\n']);

    for k=1:6
        c=config; c.total_aware_level=config.settings(k,1); c.memory=config.settings(k,2);
        c.offline_total_aware_level=c.total_aware_level;
        c.tau_rel=config.settings(k,3); c.tau_rel_growth=config.settings(k,4);
        c.tau_rel_schedule=isotropic_tau_schedule(c.tau_rel,c.tau_rel_growth,c.total_aware_level);
        c.experiment_name=sprintf('run%02d_Nw%d_t%d',k,c.total_aware_level,c.memory);
        c.output_dir=fullfile(offline,c.experiment_name);
        c.output_parent=fullfile(output,c.experiment_name);
        c.plot_dir=fullfile(config.plot_dir,c.experiment_name);
        c.basis_dir=c.output_dir;
        mkdir(c.output_dir); mkdir(c.output_parent);
        isotropic_svd_config(c); correction_rank_config(c,isotropic_fine_config(c));
        variants{k}=prepare_variant(root,c,config.reuse_batch_dir);
        poi_workflow_config=variants{k}.config; %#ok<NASGU>
        save(fullfile(c.output_dir,'config.mat'),'poi_workflow_config');
        save(fullfile(c.output_parent,'config.mat'),'poi_workflow_config');
    end
    fprintf('\nShared online comparison: six ROMs, GMG-FCG and CG, %d parameters, %d repeats.\n', ...
        config.ntest,config.online_timing_repeats);

    poi_online_workflow=struct('config',config,'variants',{variants},'output_dir',output);
    run(fullfile(root,'online_msrb_fcg.m'));
    online=online_result;
    assert(all(online.performance.converged),'An online solve did not converge.');

    % Check accounting against the actual per-parameter measurements.
    for sample=1:config.ntest
        q=online.performance(online.performance.sample==sample,:);
        assert(all(q.assembly_seconds==online.shared_costs.assembly_seconds(sample)));
        assert(all(q.gmg_setup_seconds(1:7)==online.shared_costs.gmg_setup_seconds(sample)));
        assert(q.gmg_setup_seconds(8)==0);
    end

    [summary,angles]=export_sensitivity(output,config,variants,online,snapshot_seconds);
    result=struct('config',config,'output_dir',output,'variants',{variants}, ...
        'online',online,'summary',summary,'angles',angles,'snapshot_seconds',snapshot_seconds);

    save(fullfile(output,'workflow_summary.mat'),'result','-v7.3');
    fprintf('\nSensitivity summary:\n'); disp(summary);
    fprintf('\nSample %d, third ROM update (paper m=2):\n',config.diagnostic_sample); disp(angles);
    workflow_worklog('finish',log,[]);
catch exception
    workflow_worklog('finish',log,exception);
    rethrow(exception);
end

% Separate per-group reports identify the same shared experiment and costs.
for k=1:6
    c=variants{k}.config;
    group_log=workflow_worklog('start',fullfile(output,'worklogs'),sprintf('run%02d',k));
    group_log.archive_dirs={c.output_dir,c.output_parent};
    fprintf('Group %d; shared experiment: %s\n',k,output);
    fprintf('Nw=%d, t=%d, targets=%s, ranks=%s\n',c.total_aware_level,c.memory, ...
        mat2str(c.tau_rel_schedule),mat2str(variants{k}.ranks(:)'));
    fprintf('Offline source: %s\n',variants{k}.offline_source);
    fprintf('Timing: %s; GMG charge: %s\n',online.timing_definition_version,online.gmg_setup_charge);
    disp(online.performance(strcmp(online.performance.method,config.variant_names{k}),:));
    disp(summary(k,:));
    workflow_worklog('finish',group_log,[]);
    for ext={'.txt','.pdf'}
        copyfile(fullfile(c.output_parent,['workflow' ext{1}]), ...
            fullfile(output,'worklogs',sprintf('run%02d%s',k,ext{1})));
    end
end
fprintf('SHARED SIX-GROUP WORKFLOW COMPLETE: %s\n',output);
end

function variant=prepare_variant(root,c,reuse_folder)
% Reuse is explicit and affects only offline bases/costs, never online timings.
if ~isempty(reuse_folder)
    % Accept the offline batch folder or its paired online folder.
    [parent,batch]=fileparts(reuse_folder);
    [case_root,stage]=fileparts(parent);
    if strcmp(stage,'online-results'), reuse_folder=fullfile(case_root,'offline-results',batch); end
    files=dir(fullfile(reuse_folder,'*','workflow_summary.mat'));
    for k=1:numel(files)
        source=fullfile(files(k).folder,files(k).name);
        saved=load(source,'workflow_result');
        if ~isfield(saved,'workflow_result'), continue; end
        w=saved.workflow_result;
        old_snapshot={'/poi-update/snapshot_results/unshifted-box2-3/grid64x64x64', ...
            '/2d_examples_FCG/isotropic_diffusion/snapshots/unshifted-box2-3/grid80x80x80'};
        if isfield(w.config,'snapshot_dir') && endsWith(strrep(w.config.snapshot_dir,'\','/'),old_snapshot)
            w.config.snapshot_dir=fullfile(isotropic_results_dir(),'data','unshifted-box2-3','grid80x80x80');
        end
        fields={'nelems','model_definition','snapshot_dir','total_aware_level','memory', ...
            'tau_rel','tau_rel_growth','eps_svd_initial','alpha_svd','svd_method', ...
            'first_level_selection','active_tolerance','evaluation_sample_count', ...
            'validation_strategy','fcg_batch_size','pod_metric','fine_preconditioner', ...
            'rank_criterion','rank_evaluator','update_mode'};
        matching=all(cellfun(@(f) isfield(w.config,f) && isequaln(w.config.(f),c.(f)),fields));
        completed=fullfile(files(k).folder,'workflow.txt');
        if ~matching || ~isfile(completed) || ~contains(fileread(completed),'Run completed.'), continue; end
        c.basis_dir=w.config.basis_dir;
        if ~isfolder(c.basis_dir), c.basis_dir=files(k).folder; end

        variant=struct('config',c,'ranks',w.ranks,'rank_summary',w.rank_summary, ...
            'offline_seconds',w.offline_seconds,'offline_source',source,'offline_reused',true);
        save(fullfile(c.output_dir,'reused_offline.mat'),'variant');
        fprintf('Reusing %s: ranks=%s; original offline cost %.6f s.\n',source,mat2str(w.ranks(:)'),w.offline_seconds);
        return;
    end
    error('poi:MissingReusableVariant','No completed matching offline run for %s in %s.',c.experiment_name,reuse_folder);
end
fprintf('\nTraining %s: targets=%s.\n',c.experiment_name,mat2str(c.tau_rel_schedule));
variant=train_variant(root,c);
end

function variant=train_variant(root,poi_workflow_config)
timer=tic;
run(fullfile(root,'offline_msrb_fcg.m'));
wall=toc(timer);
production=wall-sum(offline_result.summary.geometry_diagnostic_seconds) ...
    -sum(offline_result.summary.rank_benchmark_seconds)-offline_result.diagnostic_reporting_seconds;
variant=struct('config',poi_workflow_config,'ranks',offline_result.ranks, ...
    'rank_summary',offline_result.summary,'offline_seconds',production, ...
    'offline_source',poi_workflow_config.output_dir,'offline_reused',false);
end

function seconds=recorded_snapshot_seconds(folder)
seconds=NaN;
info=fullfile(folder,'solver_info.txt'); assembly=fullfile(folder,'assembly_times.txt');
if isfile(info) && isfile(assembly)
    data=readmatrix(info); assert(all(data(:,4)==0),'Snapshot solves must have converged.');
    seconds=sum(data(:,7))+sum(readmatrix(assembly),'all');
else
    warning('poi:SnapshotTimingUnavailable','Snapshot timing files are missing; N_BE will be unavailable.');
end
end

function [summary,angles]=export_sensitivity(output,config,variants,online,snapshot_seconds)
p=online.average_performance; cg=p.total_seconds(strcmp(p.method,'CG'));
rows=cell(6,1); angle_rows={};
for k=1:6
    v=variants{k}; c=v.config; q=p(strcmp(p.method,config.variant_names{k}),:);
    nbe=NaN;
    if isfinite(snapshot_seconds)
        nbe=Inf;
        if cg>q.total_seconds, nbe=ceil((snapshot_seconds+v.offline_seconds)/(cg-q.total_seconds)); end
    end
    rows{k}=struct('run',k,'Nw',c.total_aware_level,'t',c.memory,'targets',mat2str(c.tau_rel_schedule), ...
        'ranks',mat2str(v.ranks(:)'),'mean_iterations',q.iterations,'mean_residual',q.true_relative_residual, ...
        'assembly_seconds',q.assembly_seconds,'gmg_setup_seconds',q.gmg_setup_seconds, ...
        'solve_seconds',q.solve_seconds,'online_seconds',q.total_seconds,'cg_seconds',cg, ...
        'speedup',cg/q.total_seconds,'offline_seconds',v.offline_seconds,'NBE',nbe, ...
        'targets_met',all(v.rank_summary.target_met==1),'offline_reused',v.offline_reused);

    run=online.runs{config.diagnostic_sample,k};
    if c.total_aware_level<3 || numel(run.fcg_diagnostics)<3 || isempty(run.fcg_diagnostics{3}), continue; end
    d=run.fcg_diagnostics{3}; epsilon=sqrt(d.epsilon_squared);
    cosine=sqrt(max(d.cos2_theta,0)); rho=sqrt(d.rho_squared_actual);
    angle_rows{end+1}=struct('run',k,'sample',config.diagnostic_sample,'m',2,'t',c.memory, ...
        'epsilon',epsilon,'cos_theta',cosine,'cos_over_epsilon',cosine/epsilon, ...
        'rho',rho,'relative_gain',1-rho/epsilon,'identity_defect',d.identity_defect); %#ok<AGROW>
end

summary=struct2table(vertcat(rows{:})); angles=table();
if ~isempty(angle_rows), angles=struct2table(vertcat(angle_rows{:})); end
writetable(summary,fullfile(output,'sensitivity_summary.txt'),'Delimiter','tab');
writetable(angles,fullfile(output,'angle_summary.txt'),'Delimiter','tab');
export_orthogonalization_angles(angles,summary,online.test_parameters,output);

warmup_text='without warmup'; if config.online_warmup, warmup_text='after warmup'; end
lines={'% Requires booktabs. Setup is measured once per parameter and charged equally to all six ROMs.', ...
    '% N_BE includes recorded snapshot assembly/solve costs and offline training; unrecorded snapshot matrix/RHS construction and file writing are excluded.', ...
    '\begin{table}[ht]','\centering', ...
    sprintf(['\\caption{Sensitivity analysis of AD-MSRB-FCG for the isotropic diffusion problem, averaged over %d test parameters. ' ...
    'All six configurations share the same matrix/RHS assembly and GMG setup costs per parameter. ' ...
    'Solve times are medians of %d repetitions %s, with rotated solver order. ' ...
    'Speedups use the shared mean total CG time ($%.6f\\,\\mathrm{s}$).}'],config.ntest,config.online_timing_repeats,warmup_text,cg), ...
    '\label{tab:iso_parameter_test}','\small','\begin{tabular}{cccccccc}','\toprule', ...
    '\multicolumn{3}{c}{Hyper-parameters} & \multicolumn{5}{c}{Performance metrics} \\', ...
    '\cmidrule(lr){1-3}\cmidrule(lr){4-8}', ...
    '$N_w$ & $t$ & $\boldsymbol{\tau}_{\mathrm{rel}}$ & $r_{\mathrm{svd}}$ & $\bar n_{\mathrm{iter}}$ & $\overline{\mathcal R}_2$ & Speedup & $N_{\mathrm{BE}}$ \\', '\midrule'};

for k=1:6
    c=variants{k}.config;
    targets=arrayfun(@number_tex,c.tau_rel_schedule,'UniformOutput',false);
    ranks=strjoin(arrayfun(@num2str,variants{k}.ranks(:)','UniformOutput',false),',');
    nbe='--'; if isfinite(summary.NBE(k)), nbe=sprintf('%d',summary.NBE(k)); elseif isinf(summary.NBE(k)), nbe='$\infty$'; end
    if ismember(k,[3 5]), lines{end+1}='\midrule'; end %#ok<AGROW>
    lines{end+1}=sprintf('%d & %d & $(%s)$ & $(%s)$ & %.1f & $%s$ & $%.2f\\times$ & %s \\\\', ...
        c.total_aware_level,c.memory,strjoin(targets,','),ranks,summary.mean_iterations(k), ...
        number_tex(summary.mean_residual(k)),summary.speedup(k),nbe); %#ok<AGROW>
end

lines=[lines,{'\bottomrule','\end{tabular}','\end{table}'}];
fid=fopen(fullfile(output,'table8_sensitivity.tex'),'w'); assert(fid>=0);
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s\n',lines{:});
end

function text=number_tex(value)
if value==0, text='0'; return; end
exponent=floor(log10(abs(value))); mantissa=value/10^exponent;
if abs(mantissa-1)<1e-12, text=sprintf('10^{%d}',exponent);
else, text=sprintf('%.3f\\times10^{%d}',mantissa,exponent); end
end
