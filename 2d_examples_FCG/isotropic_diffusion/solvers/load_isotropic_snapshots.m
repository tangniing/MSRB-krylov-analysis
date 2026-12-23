function [u_star,parameters] = load_isotropic_snapshots(root_dir,snapshot_dir,mesh,model_definition)
% Return free-node solutions and parameter rows [sample, mu1, mu2].
if nargin<4, model_definition=isotropic_model_definition(); end
parameter_bounds=model_definition.parameter_bounds;
if strcmp(snapshot_dir,fullfile(root_dir,'data'))
    snapshot_dir = fullfile(isotropic_results_dir(),'snapshots','unshifted-box2-3','grid80x80x80');
end
model_file = fullfile(snapshot_dir,'snapshot_model.mat');
metadata = [];
if isfile(model_file)
    metadata = load(model_file,'snapshot_model');
    if ~isfield(metadata,'snapshot_model') || ...
            ~isfield(metadata.snapshot_model,'model_definition') || ...
            ~isequaln(metadata.snapshot_model.model_definition,model_definition)
        error('poi:SnapshotModelMismatch', ...
            'Snapshots use a different isotropic diffusion coefficient/domain. Expected bounds %s; select matching snapshots or regenerate: %s', ...
            mat2str(parameter_bounds),model_file);
    end
    assert(isequal(metadata.snapshot_model.nelems(:),mesh.nelems(:)), ...
        'poi:SnapshotGridMismatch','Snapshot mesh differs from the requested mesh.');
else
    error('poi:SnapshotModelMismatch', ...
        'Generate snapshots for bounds %s first; model metadata is missing: %s', ...
        mat2str(parameter_bounds),model_file);
end
filename = sprintf('snapshots_%dx%dx%d_train11x11_tol1e-13.mat',mesh.nelems);
snapshot_file = fullfile(snapshot_dir,filename);
if isfile(snapshot_file)
    data = load(snapshot_file,'grid','solutions','parameters','tolerance');
    assert(isequal(data.grid(:),mesh.nelems(:)) && data.tolerance == 1e-13, ...
        'Snapshot grid or reference tolerance does not match %s.',snapshot_file);
    assert(size(data.parameters,2) == 2, ...
        'Expected two parameter columns [mu1, mu2] in %s.',snapshot_file);
    u_star = data.solutions;
    parameters = [(1:size(data.parameters,1))',data.parameters];
else
    % The original generator writes full nodal solutions as tab-separated text.
    matrix_file = fullfile(snapshot_dir,'snapshot_matrix.txt');
    parameter_file = fullfile(snapshot_dir,'snapshot_parameters.txt');
    if ~isfile(matrix_file) || ~isfile(parameter_file)
        error('poi:MissingSnapshots','Expected %s or both %s and %s.', ...
            snapshot_file,matrix_file,parameter_file);
    end
    snapshot_file = matrix_file;
    snapshots = readmatrix(matrix_file);
    parameters = readmatrix(parameter_file);
    assert(size(snapshots,1) == size(mesh.nodes,1) && size(parameters,2) >= 3, ...
        'Expected full nodal solutions and indexed parameters in %s.',snapshot_dir);
    u_star = snapshots(mesh.free,:);
    parameters = parameters(:,1:3);
end

assert(~isempty(parameters) && all(isfinite(parameters),'all') && ...
    all(parameters(:,2) >= parameter_bounds(1,1) & parameters(:,2) <= parameter_bounds(1,2)) && ...
    all(parameters(:,3) >= parameter_bounds(2,1) & parameters(:,3) <= parameter_bounds(2,2)), ...
    'Expected training parameters within bounds %s in %s.',mat2str(parameter_bounds),snapshot_file);

% Text exports round nonterminating grid values (e.g. 5/3); allow I/O roundoff.
if ~isempty(metadata)
    assert(isequal(size(parameters),size(metadata.snapshot_model.parameters)) && ...
        all(abs(parameters-metadata.snapshot_model.parameters)<=1e-12,'all'), ...
        'poi:SnapshotParameterMismatch','Snapshot parameters do not match the model metadata.');
end
assert(isequal(size(u_star),[numel(mesh.free),size(parameters,1)]) && ...
    all(isfinite(u_star),'all'),'Invalid snapshot dimensions or values in %s.',snapshot_file);
fprintf('Loaded %d training snapshots from %s\n',size(parameters,1),snapshot_file);
end
