function report = prune_isotropic_results(output_root,dry_run)
% Retain the newest completed offline/online pair for each numerical config.
% Preview by default. Locations and output-only switches do not define a run.
if nargin < 2, dry_run = true; end
validateattributes(dry_run,{'logical'},{'scalar'});
offline_root = fullfile(output_root,'offline-results');
online_root = fullfile(output_root,'online-results');
folders = dir(offline_root);
entries = struct('name',{},'config',{},'parameters',{},'stamp',{},'repeat',{});
report = struct('kept',{{}},'removed',{{}},'skipped',{{}},'dry_run',dry_run);
for k = 1:numel(folders)
    folder = folders(k);
    if ~folder.isdir || startsWith(folder.name,'.'), continue; end
    % A paired run links two policies; single-run pruning must keep it intact.
    if startsWith(folder.name,'compare-')
        report.skipped{end+1}=folder.name;
        continue;
    end
    off = fullfile(offline_root,folder.name);
    on = fullfile(online_root,folder.name);
    token = regexp(folder.name,'-(\d{8}_\d{6}_\d{3})(?:-repeat(\d+))?$','tokens','once');
    if isempty(token) || ~isfile(fullfile(off,'config.mat')) || ...
            ~isfile(fullfile(on,'config.mat')) || ...
            ~isfile(fullfile(off,'workflow_summary.mat')) || ...
            isempty(dir(fullfile(on,'online_summary_*.mat'))) || ...
            ~isfile(fullfile(off,'workflow.txt')) || ...
            ~isfile(fullfile(on,'workflow.txt'))
        report.skipped{end+1} = folder.name;
        continue;
    end

    % An interrupted or failed run must never evict a completed pair.
    if ~contains(fileread(fullfile(off,'workflow.txt')),'Run completed.') || ...
            ~contains(fileread(fullfile(on,'workflow.txt')),'Run completed.')
        report.skipped{end+1} = folder.name;
        continue;
    end
    try
        a = load(fullfile(off,'config.mat'),'poi_workflow_config');
        b = load(fullfile(on,'config.mat'),'poi_workflow_config');
        parameters = numerical_parameters(a.poi_workflow_config);
        if ~isequaln(parameters,numerical_parameters(b.poi_workflow_config))
            report.skipped{end+1} = folder.name;
            continue;
        end
        stamp = datenum(datetime(token{1},'InputFormat','yyyyMMdd_HHmmss_SSS'));
        repeat = 1;
        if numel(token)>1 && ~isempty(token{2}), repeat=str2double(token{2}); end
        entries(end+1) = struct('name',folder.name,'config',a.poi_workflow_config, ...
            'parameters',parameters,'stamp',stamp,'repeat',repeat);
    catch exception
        warning('poi:RetentionUnreadable','Keeping unreadable archive %s: %s', ...
            folder.name,exception.message);
        report.skipped{end+1} = folder.name;
    end
end
if isempty(entries), return; end
[~,order] = sortrows([[entries.stamp]',[entries.repeat]'],[-1 -2]);
entries = entries(order);
keep = [];
for k = 1:numel(entries)
    duplicate = false;
    for j = keep
        if isequaln(entries(k).parameters,entries(j).parameters)
            duplicate = true;
            break;
        end
    end
    if duplicate
        report.removed{end+1} = entries(k).name;
    else
        keep(end+1) = k;
        report.kept{end+1} = entries(k).name;
    end
end
if dry_run, return; end

% Update the pointers before removing anything they may have referenced.
for mode = {'adaptive','fixed'}
    for k = keep
        if strcmp(entries(k).config.update_mode,mode{1})
            workflow_name = entries(k).name;
            poi_workflow_config = entries(k).config;
            pointer = [tempname(output_root) '.mat'];
            save(pointer,'workflow_name','poi_workflow_config');
            [ok,message] = movefile(pointer,fullfile(offline_root,['latest_' mode{1} '.mat']),'f');
            assert(ok,'poi:RetentionPointer','Could not update latest pointer: %s',message);
            break;
        end
    end
end
for k = 1:numel(report.removed)
    name = report.removed{k};

    % Both paths are immediate children discovered above, never supplied by a config.
    [ok,message] = rmdir(fullfile(offline_root,name),'s');
    assert(ok,'poi:RetentionDelete','Could not remove old offline archive: %s',message);
    [ok,message] = rmdir(fullfile(online_root,name),'s');
    assert(ok,'poi:RetentionDelete','Could not remove old online archive: %s',message);
end
end

function parameters = numerical_parameters(config)
assert(isstruct(config) && isscalar(config) && ...
    all(isfield(config,{'update_mode','nelems','memory','total_aware_level', ...
    'eps_svd_initial','tau_rel','tol','ntest','test_seed'})), ...
    'poi:RetentionConfig','Incomplete experiment configuration.');
parameters = config;
ignored = {'output_dir','basis_dir','output_parent','output_root', ...
    'save_solution_fields','compare_rank_evaluators'};
parameters = rmfield(parameters,intersect(fieldnames(parameters),ignored));

% Row/column storage of parameter vectors does not define a different setup.
for name = {'nelems','pod_tolerances'}
    if isfield(parameters,name{1}), parameters.(name{1})=parameters.(name{1})(:)'; end
end
parameters = orderfields(parameters);
end
