function test_result_retention
% Completed-pair retention must preserve different configs and failed runs.
root=fileparts(fileparts(mfilename('fullpath')));
previous_path=path; restore=onCleanup(@() path(previous_path));
addpath(fullfile(root,'solvers'));
test_root=tempname('/private/tmp');mkdir(test_root);
cleanup=onCleanup(@() rmdir(test_root,'s'));
cfg=struct('update_mode','adaptive','nelems',[8 8 8],'memory',1, ...
    'total_aware_level',3,'eps_svd_initial',0.01,'tau_rel',0.001, ...
    'tol',1e-11,'ntest',2,'test_seed',10086,'save_solution_fields',false);
a='adaptive-grid8x8x8-Nw3-memory1-ini0.01-rel0.001-20261202_100000_000';
b='adaptive-grid8x8x8-Nw3-memory1-ini0.01-rel0.001-20261202_110000_000';
c='adaptive-grid8x8x8-Nw3-memory1-ini0.01-rel0.001-20261202_120000_000';
d='adaptive-grid8x8x8-Nw3-memory1-ini0.01-rel0.001-20261202_130000_000';
e='fixed-grid8x8x8-Nw3-memory1-pods-0.01-0.001-0.001-20261202_110000_000';
write_pair(test_root,a,cfg,true);
cfg.save_solution_fields=true;
cfg.nelems=cfg.nelems'; % The same numerical vector with different orientation.
write_pair(test_root,b,cfg,true);
write_pair(test_root,c,cfg,false); % Newer failed run cannot evict b.
cfg.tol=1e-10;
write_pair(test_root,d,cfg,true); % Different solver tolerance survives.
cfg.update_mode='fixed';cfg.pod_tolerances=[0.01 0.001 0.001];
write_pair(test_root,e,cfg,true);
preview=prune_isotropic_results(test_root);
assert(isequal(preview.removed,{a}) && isfolder(fullfile(test_root,'offline-results',a)));
assert(ismember(c,preview.skipped) && numel(preview.kept)==3);
report=prune_isotropic_results(test_root,false);
assert(isequal(report.removed,{a}));
for tree={'offline-results','online-results'}
    assert(~isfolder(fullfile(test_root,tree{1},a)));
    for name={b,c,d,e},assert(isfolder(fullfile(test_root,tree{1},name{1})));end
end
latest=load(fullfile(test_root,'offline-results','latest_adaptive.mat'));
assert(strcmp(latest.workflow_name,d));
latest=load(fullfile(test_root,'offline-results','latest_fixed.mat'));
assert(strcmp(latest.workflow_name,e));
assert(isempty(prune_isotropic_results(test_root).removed),'Cleanup must be idempotent.');
% A later successful retry now replaces b, while the distinct tolerance stays.
cfg.update_mode='adaptive';cfg=rmfield(cfg,'pod_tolerances');cfg.tol=1e-11;
write_pair(test_root,c,cfg,true);
retry=prune_isotropic_results(test_root,false);
assert(isequal(retry.removed,{b}) && isfolder(fullfile(test_root,'offline-results',d)));
fprintf('RETENTION PASS: preview, paired deletion, parameter grouping, export switches, failed-run preservation, pointers and repeated cleanup.\n');
end
function write_pair(root,name,poi_workflow_config,completed)
poi_workflow_config.output_dir=fullfile(root,'offline-results',name);
poi_workflow_config.basis_dir=poi_workflow_config.output_dir;
poi_workflow_config.output_parent=fullfile(root,'online-results',name);
for folder={poi_workflow_config.output_dir,poi_workflow_config.output_parent}
    if ~isfolder(folder{1}),mkdir(folder{1});end
    save(fullfile(folder{1},'config.mat'),'poi_workflow_config');
    fid=fopen(fullfile(folder{1},'workflow.txt'),'w');
    if completed,fprintf(fid,'Run completed.\n');else,fprintf(fid,'Run failed.\n');end
    fclose(fid);
end
workflow_result=struct('config',poi_workflow_config);
online_result=struct('config',poi_workflow_config);
save(fullfile(poi_workflow_config.output_dir,'workflow_summary.mat'),'workflow_result');
save(fullfile(poi_workflow_config.output_parent,'online_summary_test.mat'),'online_result');
end
