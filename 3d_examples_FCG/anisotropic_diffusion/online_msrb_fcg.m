% Compare anisotropic MSRB-FCG, GMG-FCG and CG using a trained model.
% Run directly, or set santo_online_overrides before running this script.
% A paired workflow passes its checkpoint in memory and owns its exports.
if exist('santo_online_workflow','var')
    online_request=santo_online_workflow;
    clear santo_online_workflow
    online_result=online_anisotropic_diffusion(online_request.config, ...
        online_request.variants,online_request.online_output_dir);
    clear online_request
else
    online_root=fileparts(mfilename('fullpath'));
    addpath(online_root,fullfile(online_root,'solvers'), ...
        fullfile(online_root,'spatial_discretization'),fullfile(online_root,'materials'));
    % Empty model selects the newest local offline checkpoint.
    online_options=struct('model','','output_root',online_root);
    % Optional example: online_options.ntest=10;
    if exist('santo_online_overrides','var')
        for online_field=fieldnames(santo_online_overrides)'
            online_options.(online_field{1})=santo_online_overrides.(online_field{1});
        end
    end
    [online_result,online_output_dir]=run_saved_model(online_options);
end

function [online_result,output]=run_saved_model(options)
% Preserve training settings and only allow online settings to change.
defaults=setup_anisotropic_fcg();
online_fields={'ntest';'test_seed';'tol';'maxit';'reference_tol';'reference_maxit'; ...
    'baseline_memory';'figure_sample';'online_log_stride'};
allowed=[online_fields;{'model';'snapshot_dir';'output_root'}];
unknown=setdiff(fieldnames(options),allowed);
assert(isempty(unknown),'santo:OnlineOptions','Unknown online options: %s',strjoin(unknown,', '));

file=select_checkpoint(options.model,options.output_root);
fprintf('Loading offline model from %s\n',file);
variant=read_variant(file);
santo_config=variant.config;
for field=online_fields'
    key=field{1};
    if ~isfield(santo_config,key), santo_config.(key)=defaults.(key); end
end
for field=setdiff(fieldnames(options),{'model'})'
    santo_config.(field{1})=options.(field{1});
end
validateattributes(santo_config.ntest,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(santo_config.figure_sample,{'numeric'},{'scalar','integer','positive','<=',santo_config.ntest});
validateattributes(santo_config.reference_tol,{'numeric'},{'scalar','positive','<',santo_config.tol});
variant.config=santo_config;
anisotropic_snapshot_cost(santo_config);

parent=fullfile(santo_config.output_root,'online-results');
stem=['online_msrb_fcg_' datestr(now,'yyyymmdd_HHMMSS_FFF')];
output=fullfile(parent,stem);
index=1;
while isfolder(output)
    index=index+1;
    output=fullfile(parent,sprintf('%s_%d',stem,index));
end
mkdir(output);
save(fullfile(output,'config.mat'),'santo_config');
online_result=online_anisotropic_diffusion(santo_config,{variant},output);
result=struct('task','online_only','config',santo_config,'variants',{{variant}}, ...
    'offline_output_dir',santo_config.basis_dir,'offline_checkpoint',file, ...
    'output_dir',output,'online_output_dir',output,'online',online_result);
save(fullfile(output,'workflow_summary.mat'),'result','-v7.3');
print_anisotropic_online_average(online_result.average_performance);
fprintf('Saved online results to %s\n',output);
end

function file=select_checkpoint(model,root)
if strlength(model)==0
    folder=fullfile(root,'offline-results');
    entries=[dir(fullfile(folder,'offline_summary_*.mat')); ...
        dir(fullfile(folder,'run_*','workflow_summary.mat')); ...
        dir(fullfile(folder,'table_09_*','workflow_summary.mat'))];
    assert(~isempty(entries),'santo:MissingCheckpoint', ...
        'No offline model under %s. Set santo_online_overrides.model to a checkpoint.',folder);
    [~,k]=max([entries.datenum]);
    file=fullfile(entries(k).folder,entries(k).name);
elseif isfolder(model)
    file=fullfile(model,'workflow_summary.mat');
    if ~isfile(file)
        entries=dir(fullfile(model,'offline_summary_*.mat'));
        assert(isscalar(entries),'santo:SelectCheckpoint', ...
            'Expected one offline summary in %s. Specify the MAT file explicitly.',model);
        file=fullfile(entries.folder,entries.name);
    end
else
    file=model;
end
assert(isfile(file),'santo:MissingCheckpoint','Offline checkpoint not found: %s',file);
end

function variant=read_variant(file)
saved=load(file,'result');
r=saved.result;
folder=fileparts(file);
if isfield(r,'variants')
    assert(isscalar(r.variants),'santo:SelectVariant','Expected a single trained model.');
    variant=r.variants{1};
    % Table 9 keeps the adaptive bases below its workflow checkpoint.
    if strcmp(r.task,'cholesky'), folder=fullfile(folder,'ROM-adaptive','offline'); end
else
    variant=struct('label',['ROM-' r.config.update_mode],'config',r.config, ...
        'ranks',r.ranks,'basis_files',{r.basis_files});
    if isfield(r,'training_seconds')
        variant.offline_seconds=r.training_seconds;
    else
        % Older offline-only runs saved their outer timer separately.
        cost_file=fullfile(folder,'workflow_costs.mat');
        if ~isfile(cost_file), cost_file=fullfile(folder,'training.mat'); end
        assert(isfile(cost_file) && isscalar(dir(fullfile(folder,'offline_summary_*.mat'))), ...
            'santo:MissingTrainingCost','Missing unambiguous training time for %s.',file);
        costs=load(cost_file,'production');
        variant.offline_seconds=costs.production;
    end
end
validateattributes(variant.offline_seconds,{'numeric'},{'scalar','finite','nonnegative'});
variant.config.basis_dir=folder;
variant.config.output_dir=folder;
for k=1:numel(variant.basis_files)
    [~,name,ext]=fileparts(variant.basis_files{k});
    variant.basis_files{k}=fullfile(folder,[name ext]);
    assert(isfile(variant.basis_files{k}),'santo:MissingBasis', ...
        'Missing basis for level %d: %s',k,variant.basis_files{k});
end
end
