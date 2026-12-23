clc; clear;
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);
data_root=anisotropic_results_dir();
out=fullfile(data_root,'paper_results','table_10_baselines');
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'),fullfile(root,'materials'));
% Use the same local settings as the completed Table 10 workflows.
if ~isfolder(out), mkdir(out); end
adaptive_config = latest_config(data_root,'adaptive');
fixed_config = latest_config(data_root,'fixed');
save(fullfile(out,'run_configs.mat'),'adaptive_config','fixed_config');
diary(fullfile(out,'workflow.log'));
fprintf('CLEAN WORKSPACE: Table 9 paired selector benchmark\n');
santo_cholesky_overrides=struct('gmg_smoother','weighted-jacobi','gmg_jacobi_weight',2/3,'tau_rel',1e-4,'tau_rel_growth',10,'benchmark_repeats',3,'output_root',out);
run(fullfile(root,'run_direct_vs_incremental.m'));
assert(all(santo_cholesky_result.variants{1}.offline_costs.target_met));
clc; clear;
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);
data_root=anisotropic_results_dir();
out=fullfile(data_root,'paper_results','table_10_baselines');
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'),fullfile(root,'materials'));
fprintf('CLEAN WORKSPACE: Table 10 train ROM-loose\n');
saved=load(fullfile(out,'run_configs.mat'),'fixed_config');
c=saved.fixed_config; c.snapshot_dir=fullfile(data_root,'snapshots'); c.gmg_smoother='weighted-jacobi'; c.gmg_jacobi_weight=2/3; c.output_root=out; c.output_dir=fullfile(out,'ROM-loose'); c.basis_dir=c.output_dir; mkdir(c.output_dir);
c.compare_rank_evaluators=false;
c.pod_tolerances=repmat(0.001,1,3); c.eps_svd_initial=0.001; c.first_level_pod_tolerance=0.001;
assert(c.ntest==30 && c.memory==2 && c.baseline_memory==2 && c.total_aware_level==3 && c.validation_sample_count==10 && c.test_seed==10086 && c.maxit==1000);
gmg_smoother_config(c);
save(fullfile(c.output_dir,'config.mat'),'c');
train_case(root,c,'ROM-loose');
clc; clear;
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);
data_root=anisotropic_results_dir();
out=fullfile(data_root,'paper_results','table_10_baselines');
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'),fullfile(root,'materials'));
fprintf('CLEAN WORKSPACE: Table 10 train ROM-adaptive\n');
saved=load(fullfile(out,'run_configs.mat'),'adaptive_config');
c=saved.adaptive_config; c.snapshot_dir=fullfile(data_root,'snapshots'); c.gmg_smoother='weighted-jacobi'; c.gmg_jacobi_weight=2/3; c.output_root=out; c.output_dir=fullfile(out,'ROM-adaptive'); c.basis_dir=c.output_dir; mkdir(c.output_dir);
c.compare_rank_evaluators=false;
assert(c.ntest==30 && c.memory==2 && c.baseline_memory==2 && c.total_aware_level==3 && c.validation_sample_count==10 && c.test_seed==10086 && c.maxit==1000);
gmg_smoother_config(c);
save(fullfile(c.output_dir,'config.mat'),'c');
train_case(root,c,'ROM-adaptive');
clc; clear;
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);
data_root=anisotropic_results_dir();
out=fullfile(data_root,'paper_results','table_10_baselines');
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'),fullfile(root,'materials'));
fprintf('CLEAN WORKSPACE: Table 10 train ROM-tight\n');
saved=load(fullfile(out,'run_configs.mat'),'fixed_config');
c=saved.fixed_config; c.snapshot_dir=fullfile(data_root,'snapshots'); c.gmg_smoother='weighted-jacobi'; c.gmg_jacobi_weight=2/3; c.output_root=out; c.output_dir=fullfile(out,'ROM-tight'); c.basis_dir=c.output_dir; mkdir(c.output_dir);
c.compare_rank_evaluators=false;
c.pod_tolerances=repmat(1e-05,1,3); c.eps_svd_initial=1e-05; c.first_level_pod_tolerance=1e-05;
assert(c.ntest==30 && c.memory==2 && c.baseline_memory==2 && c.total_aware_level==3 && c.validation_sample_count==10 && c.test_seed==10086 && c.maxit==1000);
gmg_smoother_config(c);
save(fullfile(c.output_dir,'config.mat'),'c');
train_case(root,c,'ROM-tight');
clc; clear;
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);
data_root=anisotropic_results_dir();
out=fullfile(data_root,'paper_results','table_10_baselines');
addpath(fullfile(root,'solvers'),fullfile(root,'spatial_discretization'),fullfile(root,'materials'));
diary off;
run(fullfile(fileparts(mfilename('fullpath')),'resume_online.m'));
function train_case(root,chapter_config,label)
    timer=tic;
    run(fullfile(root,'offline_msrb_fcg.m'));
    wall=toc(timer); off=offline_result;
    production=wall-sum(off.summary.geometry_diagnostic_seconds)-sum(off.summary.rank_benchmark_seconds)-off.diagnostic_reporting_seconds;
    assert(production>0 && off.training_sample_count==600);
    variant=struct('label',label,'config',chapter_config,'ranks',off.ranks,'basis_files',{off.basis_files},'offline_seconds',production,'offline_wall_seconds',wall);
    save(fullfile(chapter_config.output_dir,'variant.mat'),'variant');
    fprintf('TRAINED %s: ranks=%s production=%.6f s\n',label,mat2str(off.ranks(:)'),production);
end

function config = latest_config(data_root,mode)
% A completed run has a summary and a matching offline configuration.
    runs = dir(fullfile(data_root,'online_results','run_*','workflow_summary.mat'));
    [~,order] = sort([runs.datenum],'descend');
    for k = order
        [~,name] = fileparts(runs(k).folder);
        file = fullfile(data_root,'offline_results',name,'config.mat');
        if ~isfile(file), continue; end
        saved = load(file,'santo_config');
        if ~isfield(saved,'santo_config'), continue; end
        c = saved.santo_config;
        if ~strcmp(c.update_mode,mode) || ~isequal(c.nelems,[80 80 80]) || ...
                c.ntest~=30 || c.memory~=2 || c.baseline_memory~=2 || c.total_aware_level~=3 || ...
                c.validation_sample_count~=10 || c.test_seed~=10086 || c.maxit~=1000
            continue;
        end
        if strcmp(mode,'adaptive') && (c.tau_rel~=1e-4 || c.tau_rel_growth~=10), continue; end
        fprintf('Table 10 %s settings from %s\n',mode,file);
        config = c;
        return;
    end
    error('santo:MissingLocalConfig', ...
        'No completed %s run with Table 10 settings in %s. Run run_ad_msrb_fcg and run_msrb_fcg_fixed first.', ...
        mode,data_root);
end
