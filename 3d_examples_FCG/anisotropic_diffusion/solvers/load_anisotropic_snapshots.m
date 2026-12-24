function [u_star,parameters] = load_anisotropic_snapshots(snapshot_dir,mesh)
% Read this experiment's MAT snapshots or the original anisotropic diffusion nodal TXT files.
filename = fullfile(snapshot_dir,'snapshot_matrix.mat');
if isfile(filename)
    data = load(filename,'snapshots','parameters','nelems','flags');
    assert(isfield(data,'nelems') && isequal(data.nelems(:),mesh.nelems(:)), ...
        'Snapshot mesh differs from offline mesh.');
    assert(~isfield(data,'flags') || all(data.flags==0),'Reference snapshots did not converge.');
    snapshots = data.snapshots; parameters = data.parameters;
else
    filename = fullfile(snapshot_dir,'snapshot_matrix.txt');
    parameter_file = fullfile(snapshot_dir,'snapshot_parameters.txt');
    if ~isfile(filename) || ~isfile(parameter_file)
        error('santo:MissingSnapshots','Generate snapshots or set snapshot_dir to existing anisotropic diffusion data.');
    end
    snapshots = readmatrix(filename); parameters = readmatrix(parameter_file);
end
assert(size(parameters,2)==8 && ~isempty(parameters), ...
    'Expected columns [sample, nu1, nu2, nu3, y01, y02, y03, sigma].');
assert(size(snapshots,1)==size(mesh.nodes,1) && size(snapshots,2)==size(parameters,1), ...
    'Snapshot dimensions differ from the mesh or parameter count.');
assert(all(isfinite(snapshots),'all') && all(isfinite(parameters),'all'), ...
    'Nonfinite reference data.');
domain = anisotropic_parameter_domain();
mu = parameters(:,2:8);
assert(all(mu>=domain.lower & mu<=domain.upper,'all'), ...
    'Training parameters must lie in the anisotropic diffusion parameter domain.');
u_star = snapshots(mesh.free,:);
fprintf('Loaded %d training snapshots from %s\n',size(parameters,1),filename);
end
