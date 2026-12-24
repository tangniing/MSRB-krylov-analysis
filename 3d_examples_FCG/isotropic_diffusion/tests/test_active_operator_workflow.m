function test_active_operator_workflow
% Small integration checks for disjoint operator/evaluation timing and exports.
poi_root = fileparts(fileparts(mfilename('fullpath')));
previous_path = path;
previous_rng = rng;
cleanup = onCleanup(@() restore_environment(previous_path,previous_rng));
addpath(fullfile(poi_root,'solvers'),fullfile(poi_root,'spatial_discretization'), ...
    fullfile(poi_root,'materials'));
rng(71);
check_selectors;
assert(norm(isotropic_tau_schedule(1e-3,5,4)-[1e-3,5e-3,2.5e-2,1.25e-1],inf)<1e-14);
rejected=false;
try
    isotropic_tau_schedule(1e-3,5,6);
catch err
    rejected=strcmp(err.identifier,'poi:InvalidTauSchedule');
end
assert(rejected);

% Nine independently solved training snapshots on an 8-by-8-by-8 mesh.
test_root = tempname('/private/tmp');
mkdir(test_root);
snapshot_dir = fullfile(test_root,'snapshots');
mkdir(snapshot_dir);
[affine,mesh] = assemble_affine_components([8 8 8]);
[mu1,mu2] = ndgrid(linspace(1,3,3));
parameters = [(1:numel(mu1))',mu1(:),mu2(:)];
ntrain = size(parameters,1);
snapshots = zeros(size(mesh.nodes,1),ntrain);
for sample = 1:ntrain
    A = evaluate_affine_matrix(affine,parameters(sample,2));
    b = evaluate_affine_rhs(affine,parameters(sample,2),parameters(sample,3));
    snapshots(mesh.free,sample) = A\b;
end
writematrix(snapshots,fullfile(snapshot_dir,'snapshot_matrix.txt'),'Delimiter','tab');
writematrix(parameters,fullfile(snapshot_dir,'snapshot_parameters.txt'),'Delimiter','tab');
snapshot_model = struct('model_definition',isotropic_model_definition([1 3;1 3]),'nelems',mesh.nelems, ...
    'parameters',parameters,'tolerance',1e-13);
save(fullfile(snapshot_dir,'snapshot_model.mat'),'snapshot_model');

config = struct('nelems',[8 8 8],'snapshot_dir',snapshot_dir, ...
    'parameter_bounds',[1 3;1 3], ...
    'output_root',test_root,'total_aware_level',3,'memory',1, ...
    'tau_rel',1e-3,'tau_rel_growth',5,'alpha_svd',0.1, ...
    'eps_svd_initial',1e-2,'evaluation_sample_count',3,'validation_strategy','representative', ...
    'active_tolerance',1e-12,'fcg_batch_size',3,'pod_metric','euclidean', ...
    'ntest',2,'test_seed',10086,'tol',1e-10,'maxit',200, ...
    'reference_tol',1e-13,'reference_maxit',1000,'save_solution_fields',false);
base_config = config;
results = cell(3,1);
for mode_index = 1:3
    config = base_config;
    if mode_index==1
        config.run_mode = 'adaptive';
    elseif mode_index==2
        config.run_mode = 'fixed';
        config.evaluation_sample_count = 10;
        config.pod_tolerances = [1e-2 1e-3 1e-4];
    else
        config.run_mode = 'adaptive';
        config.first_level_selection = 'fixed-pod';
    end
    path_before = path;
    directory_before = pwd;

    result = run_single_mode(config);
    assert(strcmp(path,path_before) && strcmp(pwd,directory_before), ...
        'Workflow changed the caller environment.');
    check_workflow_result(result,ntrain);
    check_active_archives(result,affine,mesh);
    results{mode_index} = result;
end
assert(results{3}.ranks(1)==results{2}.ranks(1) && ...
    results{3}.ranks(1)<results{1}.ranks(1), ...
    'Origin must reproduce fixed POD at level 1, while the automatic workflow tightens it.');
assert(contains(results{3}.experiment_name,'origin-ini'));
assert(isfolder(results{1}.config.output_dir) && isfolder(results{3}.config.output_dir), ...
    'Origin and automatic-selection archives must coexist after retention.');
save(fullfile(test_root,'timing_test_results.mat'),'results','config');
fprintf('\nTIMING PASS: selectors, adaptive/origin/fixed workflows, disjoint timings, ');
fprintf('active-only archives, legacy loading, GMG accounting, energy bounds and exports.\n%s\n',test_root);
end

function result = run_single_mode(poi_adaptive_overrides)
% Isolate script variables from the operator and archive checks.
root = fileparts(fileparts(mfilename('fullpath')));
run(fullfile(root,'run_msrb_fcg_comparison.m'));
result = adaptive_workflow_result;
end

function check_selectors
% Force several POD candidates on an SPD system with nonzero out-of-space error.
n = 32; R = 12; nsample = 3;
[U,~] = qr(randn(n,R),0);
components = {diag(linspace(1,2,n)),diag(linspace(2,0.5,n))};
theta = [1 0.1;1 0.5;1 1.2];
outside = randn(n,nsample);
outside = outside-U*(U'*outside);
errors = U*randn(R,nsample)+0.03*outside;
residuals = zeros(size(errors));
for sample = 1:nsample
    A = theta(sample,1)*components{1}+theta(sample,2)*components{2};
    residuals(:,sample) = A*errors(:,sample);
end
sigma = 10.^linspace(0,-6,R)';
args = {U,components,theta,residuals,errors,1:nsample,1e-4,sigma,0.5,0.1};
[ki,Gi,di,ci] = select_galerkin_rank(args{:},'incremental');
[kn,Gn,dn,cn] = select_galerkin_rank(args{:},'naive');
assert(ki==kn && isequal(di.candidate_ranks,dn.candidate_ranks));
assert(numel(di.candidate_ranks)>=3,'The reuse test must exercise multiple rank expansions.');
check_close(di.tail_energies(isfinite(di.tail_energies)), ...
    dn.tail_energies(isfinite(dn.tail_energies)),1e-11,'Candidate energy mismatch.');
for q = 1:numel(components)
    check_close(Gi{q},Gn{q},1e-12,'Reduced operators changed between evaluators.');
    check_close(Gi{q},U(:,1:ki)'*components{q}*U(:,1:ki),1e-12, ...
        'Reduced operator disagrees with direct projection.');
end
for sample = 1:nsample
    check_close(ci.L{sample},cn.L{sample},1e-11,'Cholesky factors changed.');
    check_close(ci.y{sample},cn.y{sample},1e-11,'Forward solves changed.');
end
check_selector_times(di,false);
check_selector_times(dn,false);
assert(di.factorization_blocks==nsample*numel(di.candidate_ranks));
for k=di.candidate_ranks
    for sample=1:nsample
        A=theta(sample,1)*components{1}+theta(sample,2)*components{2};
        Uk=U(:,1:k);
        remaining=errors(:,sample)-Uk*((Uk'*A*Uk)\(Uk'*residuals(:,sample)));
        check_close(di.tail_energies(k+1,sample),real(remaining'*A*remaining), ...
            1e-11,'Cholesky tail energy disagrees with independent Galerkin solve.');
    end
end

% Empty-history FCG reduces to the same Galerkin correction on this fixture.
history = repmat({zeros(n,0)},nsample,1);
[kf,Gf,df] = select_fcg_rank(args{:},history);
assert(kf==ki && isequal(df.candidate_ranks,di.candidate_ranks));
check_close(df.tail_energies(isfinite(df.tail_energies)), ...
    di.tail_energies(isfinite(di.tail_energies)),1e-10,'Empty-history FCG energies changed.');
for q = 1:numel(components)
    check_close(Gf{q},Gi{q},1e-12,'FCG and ROM reduced operators differ.');
end
check_selector_times(df,false);

% Empty validation and zero-rank paths must not invent projection timings.
for empty_case = 1:2
    empty_args = args;
    if empty_case==1
        empty_args{6} = zeros(1,0);
        empty_history = cell(0,1);
    else
        empty_args{1} = zeros(n,0);
        empty_args{8} = zeros(0,1);
        empty_history = history;
    end
    for evaluator = {'incremental','naive'}
        [k,~,d] = select_galerkin_rank(empty_args{:},evaluator{1});
        assert(k==0);
        check_selector_times(d,true);
    end
    [k,~,d] = select_fcg_rank(empty_args{:},empty_history);
    assert(k==0);
    check_selector_times(d,true);
end
end

function check_selector_times(d,expect_zero)
values = [d.operator_build_seconds,d.residual_projection_seconds, ...
    d.projection_seconds,d.factor_seconds,d.verification_seconds];
assert(all(isfinite(values) & values>=0),'Invalid selector timing.');
check_close(d.projection_seconds,d.operator_build_seconds+d.residual_projection_seconds, ...
    1e-14,'Legacy projection aggregate does not equal its two components.');
if expect_zero
    assert(all(values(1:4)==0),'Empty selector paths must have zero timed projection/factor work.');
    if isfield(d,'direct_energy_seconds')
        assert(d.direct_energy_seconds==d.reference_energy_seconds, ...
            'Zero-rank selection may only compute the reference energy.');
    end
    assert(d.verification_seconds==0);
else
    assert(d.operator_build_seconds>0 && d.residual_projection_seconds>0);
end
if isfield(d,'direct_energy_seconds')
    assert(isfinite(d.direct_energy_seconds) && d.direct_energy_seconds>=0);
end
end

function check_workflow_result(result,ntrain)
s = result.rank_summary;
assert(height(s)==3 && isequal(s.level,(1:3)'));
assert(s.history_product_reuse_count(1)==0);
assert(s.history_product_reuse_count(2)>0 && all(s.history_product_reuse_count<=ntrain));
if strcmp(result.config.update_mode,'adaptive')
    assert(norm(s.tau_rel_target-[1e-3;5e-3;2.5e-2],inf)<1e-14);
else
    assert(all(s.tau_rel_target==1e-3));
end
required = {'evaluation_seconds','rank_selection_seconds','operator_build_seconds', ...
    'operator_affine_seconds','rank_selection_wall_seconds', ...
    'rank_residual_projection_seconds','svd_seconds','fcg_seconds','total_seconds'};
assert(all(ismember(required,s.Properties.VariableNames)));
assert(all(all(isfinite(s{:,required}) & s{:,required}>=0)));
check_close(s.evaluation_seconds,s.rank_selection_seconds,1e-14,'Evaluation alias mismatch.');
check_close(s.operator_build_seconds,s.operator_affine_seconds, ...
    1e-14,'Operator total must contain only active within-level projections.');
assert(~ismember('operator_cross_seconds',s.Properties.VariableNames));
assert(strcmp(result.timing_definition_version,'active-operators-v2'));
if strcmp(result.config.update_mode,'adaptive')
    checked = s.target_checked;
    if strcmp(result.config.first_level_selection,'fixed-pod')
        assert(~checked(1) && all(checked(2:end)) && s.evaluation_seconds(1)==0);
        assert(s.fixed_pod_tolerance(1)==result.config.eps_svd_initial && ...
            isnan(s.target_met(1)) && s.evaluation_count(1)==0);
        assert(all(s.target_met(2:end)) && all(s.evaluation_seconds(2:end)>0));
    else
        assert(all(checked) && s.evaluation_seconds(1)>0);
        assert(s.target_met(1) && s.max_inexactness(1)<=s.tau_rel_target(1));
        assert(isnan(s.fixed_pod_tolerance(1)) && ...
            s.expansion_pod_tolerance(1)<result.config.eps_svd_initial, ...
            'The first-level fixture must reject the search seed and tighten it.');
    end
    check_close(s.rank_selection_wall_seconds(checked), ...
        s.evaluation_seconds(checked)+s.operator_affine_seconds(checked),1e-12, ...
        'Adaptive selection wall time was not separated into evaluation and operators.');
    check_close(s.rank_projection_seconds(checked), ...
        s.operator_affine_seconds(checked)+s.rank_residual_projection_seconds(checked), ...
        1e-12,'Legacy rank projection aggregate mismatch.');
else
    assert(all(s.evaluation_seconds==0) && ~any(s.target_checked));
    check_close(s.fixed_pod_tolerance,result.config.pod_tolerances(:),1e-14, ...
        'Fixed workflow ignored the prescribed per-level POD tolerances.');
end
disjoint = s.fine_seconds+s.svd_seconds+s.evaluation_seconds+ ...
    s.operator_build_seconds+s.fcg_seconds;
assert(all(disjoint<=s.total_seconds+1e-8), ...
    'Disjoint production components exceed independently measured level wall time.');

seconds = result.offline_cost_seconds;
percent = result.offline_cost_percent;
normalization = result.offline_cost_normalization;
assert(normalization.training_sample_count==ntrain && ~normalization.averaged_over_levels);
assert(strcmp(normalization.baseline_method,'CG') && ...
    strcmp(normalization.baseline_time_component,'total_seconds'));
assert(isequal(normalization.training_average_columns, ...
    {'fcg_mean_seconds','fcg_mean_percent'}));
cg_row = strcmp(string(result.average_performance.method),'CG');
cg_time = result.average_performance.total_seconds(cg_row);
check_close(normalization.baseline_seconds,cg_time,1e-14,'Incorrect CG normalization.');
expected_seconds = [s.evaluation_seconds,s.svd_seconds,s.operator_build_seconds,s.fcg_seconds/ntrain];
check_close(seconds{:,4:7},expected_seconds,1e-14, ...
    'Only FCG may be divided by the original training-sample count.');
check_close(percent{:,4:7},100*expected_seconds/cg_time,1e-12,'Percentage normalization mismatch.');
check_close(seconds.level,s.level,1e-14,'Export lost per-level rows.');
check_close(seconds.rank,s.rank,1e-14,'Exported ranks disagree with offline summary.');

output_dir = result.config.output_dir;
for file = {'offline_cost_seconds.txt','offline_cost_percent.txt','offline_cost_table.tex', ...
        'workflow_summary.mat','workflow.pdf','workflow.txt'}
    assert(isfile(fullfile(output_dir,file{1})),'Missing export: %s',file{1});
end
saved_seconds = readtable(fullfile(output_dir,'offline_cost_seconds.txt'));
saved_percent = readtable(fullfile(output_dir,'offline_cost_percent.txt'));
check_close(saved_seconds{:,:},seconds{:,:},1e-11,'Seconds text export mismatch.');
check_close(saved_percent{:,:},percent{:,:},1e-11,'Percent text export mismatch.');
stored = load(fullfile(output_dir,'workflow_summary.mat'),'workflow_result');
assert(isequaln(stored.workflow_result.offline_cost_seconds,seconds));
assert(isequaln(stored.workflow_result.offline_cost_percent,percent));
assert(isequaln(stored.workflow_result.offline_cost_normalization,normalization));

% Check displayed percentages numerically, allowing only the stated 2-decimal rounding.
tex = fileread(fullfile(output_dir,'offline_cost_table.tex'));
rows = regexp(tex,'(?m)^\d+ & [^\r\n]+','match');
assert(numel(rows)==height(s),'LaTeX table must preserve every aware level.');
for level = 1:height(s)
    cells = strsplit(rows{level},' & ');
    assert(numel(cells)==7 && str2double(cells{1})==s.level(level));
    assert(str2double(cells{3})==s.rank(level));
    for column = 4:7
        if column==4 && ~s.target_checked(level)
            assert(strcmp(cells{column},'--'));
        else
            printed = str2double(regexp(cells{column},'^[0-9.eE+-]+','match','once'));
            assert(abs(printed-percent{level,column})<=0.00500001, ...
                'LaTeX percentage differs from archived unrounded data.');
        end
    end
end
end

function check_close(actual,expected,tolerance,message)
assert(isequal(size(actual),size(expected)),message);
scale = max(1,max(abs(expected(:))));
assert(all(abs(actual(:)-expected(:))<=tolerance*scale),message);
end

function restore_environment(previous_path,previous_rng)
path(previous_path);
rng(previous_rng);
end

function check_active_archives(result,affine,mesh)
cfg=result.config;
fine=isotropic_fine_config(cfg); selection=correction_rank_config(cfg,fine);
[U,A0,A1,files]=load_projection_bases(cfg.basis_dir,numel(mesh.free), ...
    cfg.memory,cfg.total_aware_level,cfg.tau_rel,fine,selection,isotropic_config_model(cfg));
for i=1:numel(files)
    info=whos('-file',files{i});
    assert(~any(startsWith({info.name},'cross_')) && ~ismember('reduced_A2',{info.name}));
    check_close(A0{i},U{i}'*(affine.A0*U{i}),1e-11,'A0 projection mismatch.');
    check_close(A1{i},U{i}'*(affine.A1*U{i}),1e-11,'A1 projection mismatch.');
end
if strcmp(cfg.update_mode,'adaptive') && strcmp(cfg.first_level_selection,'tau-rel')
    first = load(files{1});
    d = first.rank_selection;
    assert(strcmp(d.evaluation_scope,'internal-validation') && ~isempty(d.evaluation_indices));
    parameters = readmatrix(fullfile(cfg.snapshot_dir,'snapshot_parameters.txt'));
    seed_rank = pod_rank_from_tolerance(d.singular_values,d.full_rank,selection.eps_svd_initial);
    seed_space = U{1}(:,1:seed_rank);
    actual = zeros(size(d.evaluation_indices));
    seed_error = actual;
    for v=1:numel(d.evaluation_indices)
        mu = parameters(d.evaluation_indices(v),2:3);
        A = evaluate_affine_matrix(affine,mu(1));
        b = evaluate_affine_rhs(affine,mu(1),mu(2));
        reference = A\b;
        remaining = reference-U{1}*((U{1}'*A*U{1})\(U{1}'*b));
        actual(v) = sqrt((remaining'*A*remaining)/(reference'*A*reference));
        remaining = reference-seed_space*((seed_space'*A*seed_space)\(seed_space'*b));
        seed_error(v) = sqrt((remaining'*A*remaining)/(reference'*A*reference));
    end
    assert(max(actual)<=cfg.tau_rel*(1+1e-6), ...
        'Selected first-level space misses tau_rel in a direct Galerkin solve.');
    assert(max(seed_error)>cfg.tau_rel, ...
        'The first-level fixture must distinguish fixed POD from energy selection.');
    check_close(max(actual),d.max_inexactness,1e-8,'First-level energy diagnostic mismatch.');
    fprintf('FIRST-LEVEL PASS: seed epsilon %.6g -> selected epsilon %.6g (target %.6g), POD tolerance %.6g.\n', ...
        max(seed_error),max(actual),cfg.tau_rel,d.expansion_pod_tolerance);
    for invalid_case=1:2
        invalid = first;
        if invalid_case==1
            invalid.rank_selection_method = 'fixed-first-rom-tolerance-v6';
        else
            invalid.rank_selection.evaluation_scope = 'fixed-pod';
            invalid.rank_selection.target_checked = false;
        end
        rejected=false;
        try
            validate_internal_rank_metadata(invalid,selection,files{1});
        catch err
            rejected=strcmp(err.identifier,'correction:WrongRankSelection');
        end
        assert(rejected,'A fixed-first adaptive basis was accepted by all-level selection.');
    end
end
% Matching-model archives may contain unused cross-level operators.
% Phase-dependent archives must be rejected, even at the same dimension.
legacy_dir=tempname('/private/tmp'); mkdir(legacy_dir);
for i=1:numel(files)
    [~,name,ext]=fileparts(files{i}); file=fullfile(legacy_dir,[name ext]);
    copyfile(files{i},file);
    cross_reduced_A0='unused legacy payload'; cross_reduced_A1=NaN; cross_reduced_A2={};
    reduced_A2='unused legacy zero component';
    save(file,'cross_reduced_A0','cross_reduced_A1','cross_reduced_A2','reduced_A2','-append');
end
[legacy_U,legacy_A0,legacy_A1]=load_projection_bases(legacy_dir,numel(mesh.free), ...
    cfg.memory,cfg.total_aware_level,cfg.tau_rel,fine,selection,isotropic_config_model(cfg));
assert(isequal(U,legacy_U) && isequal(A0,legacy_A0) && isequal(A1,legacy_A1));
model_definition=struct('version','mu1-phase-v1');
save(file,'model_definition','-append');
rejected=false;
try
    load_projection_bases(legacy_dir,numel(mesh.free), ...
        cfg.memory,cfg.total_aware_level,cfg.tau_rel,fine,selection,isotropic_config_model(cfg));
catch err
    rejected=strcmp(err.identifier,'poi:WrongBasisModel');
end
assert(rejected,'A phase-dependent basis was accepted by the original-PDE solver.');
listing=dir(fullfile(cfg.output_parent,'online_summary_*.mat'));
data=load(fullfile(listing(1).folder,listing(1).name),'online_result'); online=data.online_result;
assert(all(online.performance.flag==0));
assert(isequal(online.config.model_definition,isotropic_config_model(cfg)));
previous_rng=rng; rng(cfg.test_seed,'twister');
expected_mu=cfg.parameter_bounds(:,1)'+rand(cfg.ntest,2).*diff(cfg.parameter_bounds,1,2)';
rng(previous_rng);
check_close(online.test_parameters(:,2:3),expected_mu,1e-14,'Wrong online parameter domain.');
assert(strcmp(online.timing_definition_version,'selectable-gmg-protocol-v5'));
assert(isfinite(online.gmg_geometry_seconds) && online.gmg_geometry_seconds>=0);
assert(result.online_shared_geometry_seconds==online.gmg_geometry_seconds);
assert(all(online.performance.true_relative_residual<2*cfg.tol));
for sample=1:cfg.ntest
    run=online.runs{sample,1};
    rows=online.performance(online.performance.sample==sample,:);
    correction=rows(strcmp(rows.method,'Correction-ROM-FCG'),:);
    baseline=rows(strcmp(rows.method,'GMG-FCG'),:);
    assert(correction.gmg_setup_seconds==baseline.gmg_setup_seconds*(run.gmg_application_count>0));
    assert(run.fine_setup_time==0 && run.fine_application_count==run.gmg_application_count);
    bounds=online.energy_bounds(online.energy_bounds.sample==sample,:);
    assert(all(bounds.relative_energy_error<=bounds.one_step_energy_bound+1e-10));
    assert(all(bounds.relative_energy_error<=bounds.cumulative_energy_bound+1e-10));
end
% Full space: one ROM step solves the system, no zero-action allocation/setup
% or GMG call is needed. An unused later basis deliberately has no operators.
mu=[2.3,2.7]; A=evaluate_affine_matrix(affine,mu(1));
b=evaluate_affine_rhs(affine,mu(1),mu(2)); exact=A\b;
full=eye(size(A));
run=solve_msrb_fcg_gmg(A,b,mu(1),{full,full}, ...
    {affine.A0,[]},{affine.A1,[]},1e-10,10,1,exact,[],fine);
assert(run.flag==0 && run.iterations==1 && run.gmg_application_count==0);
assert(run.fine_application_count==0 && run.fine_application_time==0 && run.fine_setup_time==0);
check_close(run.solution,exact,1e-10,'Full-space ROM changed the solution.');
% Empty first ROM space must invoke the fallback and account for it.
run=solve_msrb_fcg_gmg(A,b,mu(1),{zeros(size(A,1),0)},{zeros(0)},{zeros(0)}, ...
    cfg.tol,cfg.maxit,1,exact,setup_isotropic_gmg(A,cfg.nelems),fine);
assert(run.flag==0 && run.gmg_application_count==run.iterations);
assert(all(~run.rom_step_history));
end
