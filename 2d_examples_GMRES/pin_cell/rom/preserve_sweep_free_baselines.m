function preserve_sweep_free_baselines(source_dirs,output_dir)
% Retain the newest available measurement of each baseline independently of
% whether the latest ROM experiment enabled that baseline. Never relabel it
% as a new measurement or mix it into the latest online timing tables.
metric_fields={'sidsa_results','gmres_dsa_results'};
history_fields={'relative_residual_sidsa','relative_residual_gmres_dsa'};
cache_names={'baseline_sidsa.mat','baseline_gmres_dsa.mat'};
files=[];
for i=1:numel(source_dirs)
    files=[files;dir(fullfile(source_dirs{i},'online_comparison-*.mat')); ...
        dir(fullfile(source_dirs{i},'baseline_*.mat'))]; %#ok<AGROW>
end
[~,order]=sort([files.datenum],'descend');
files=files(order);
for method=1:2
    for i=1:numel(files)
        filename=fullfile(files(i).folder,files(i).name);
        fields={'sigma_s_test','sigma_a_test','rho_gmres_tol', ...
            metric_fields{method},history_fields{method},'baseline_config','source_metadata'};
        entries=whos('-file',filename);
        available={entries.name};
        required=fields(1:5);
        if ~all(ismember(required,available)), continue; end
        saved=load(filename,fields{ismember(fields,available)});
        if isempty(saved.(metric_fields{method})) || isempty(saved.(history_fields{method})), continue; end
        if ~isfield(saved,'baseline_config')
            online_root=fileparts(files(i).folder);
            [~,experiment,extension]=fileparts(files(i).folder);
            offline_root=strrep(online_root,'online-results','offline-results');
            config_file=fullfile(offline_root,[experiment extension],'config.mat');
            if ~isfile(config_file), continue; end
            data=load(config_file);
            for key={'model_config','nosweep_workflow_config','epsilon_workflow_config','config'}
                if isfield(data,key{1}), saved.baseline_config=data.(key{1}); break; end
            end
            if ~isfield(saved,'baseline_config'), continue; end
            saved.source_metadata=struct('file',filename,'recorded_datenum',files(i).datenum);
        end
        if ~isfolder(output_dir), mkdir(output_dir); end
        destination=fullfile(output_dir,cache_names{method});

        % A published cache already survives a file-wise update.
        if strcmp(files(i).name,cache_names{method}), break; end
        if ~strcmp(filename,destination)
            save(destination,'-struct','saved');
            java.io.File(destination).setLastModified(java.io.File(filename).lastModified());
        end
        break;
    end
end
end
