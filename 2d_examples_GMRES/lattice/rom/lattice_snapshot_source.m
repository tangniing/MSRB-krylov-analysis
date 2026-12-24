function info = lattice_snapshot_source(file,dataset)
% Match the timing record to this dataset. Never substitute a paper constant.
info = struct('dataset',string(file),'solver',"unknown",'seconds',NaN);
if isstruct(dataset) && isfield(dataset,'solver')
    info.solver = string(dataset.solver);
end
if info.solver~="gmres_dsa"
    warning('fgmres:SnapshotSolver', ...
        'Lattice snapshots use %s. The paper uses GMRES-DSA. Dataset: %s',info.solver,file);
end
[folder,stem] = fileparts(file);
timing = fullfile(folder,[strrep(stem,'snapshot_dataset','timing-summary') '.txt']);
if isfile(timing)
    t = readtable(timing,'Delimiter','\t','TextType','string');
    names = t.Properties.VariableNames;
    if height(t)==1 && (~ismember('solver',names) || string(t.solver)==info.solver) && ...
            (~ismember('training_samples',names) || ...
            (isfield(dataset,'training_parameters') && t.training_samples==size(dataset.training_parameters,1)))
        if info.solver=="gmres_dsa" && ismember('total_before_metadata',names)
            info.seconds = t.total_before_metadata;
        elseif info.solver=="sidsa" && ismember('solver',names) && ismember('total_seconds',names)
            info.seconds = t.total_seconds;
        end
    end
end
if ~isnumeric(info.seconds) || ~isfinite(info.seconds) || info.seconds<=0
    info.seconds = NaN;
    warning('fgmres:SnapshotTiming','Missing or mismatched snapshot time for %s. Total cost unavailable.',file);
end
end
