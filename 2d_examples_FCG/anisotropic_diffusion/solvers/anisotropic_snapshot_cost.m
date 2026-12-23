function cost = anisotropic_snapshot_cost(config)
% Snapshot solve costs only, consistent with assembly-excluded accounting.
% Load timing metadata without loading the multi-gigabyte snapshot matrix.
file=fullfile(config.snapshot_dir,'snapshot_matrix.mat');
% Read pre-rename summaries without changing the archived configuration.
if ~isfile(file) && endsWith(strrep(config.snapshot_dir,'\','/'), ...
        {'/santo-update/snapshot_results','/2d_examples_FCG/anisotropic_diffusion/snapshots'})
    file=fullfile(anisotropic_results_dir(),'snapshots','snapshot_matrix.mat');
end
assert(isfile(file),'santo:MissingSnapshotTiming','Snapshot archive not found: %s',file);
variables=whos('-file',file);
assert(any(strcmp({variables.name},'solve_times')),'santo:MissingSnapshotTiming', ...
    'Snapshot solve_times are missing from %s; do not assume zero generation cost.',file);
data=load(file,'solve_times','nelems');
assert(isfield(data,'nelems') && isequal(data.nelems(:),config.nelems(:)), ...
    'santo:SnapshotTimingMesh','Snapshot timing mesh does not match the workflow.');
validateattributes(data.solve_times,{'numeric'},{'vector','nonempty','finite','real','nonnegative'});
snapshot=variables(strcmp({variables.name},'snapshots'));
assert(numel(snapshot)==1 && numel(data.solve_times)==snapshot.size(2), ...
    'santo:SnapshotTimingCount','Expected one saved solve time per training snapshot.');
cost=struct('seconds',sum(data.solve_times(:)),'sample_count',numel(data.solve_times), ...
    'source_file',file,'definition', ...
    'Sum of recorded training snapshot solve_times; excludes full-order assembly, verification, reporting and file I/O.');
end
