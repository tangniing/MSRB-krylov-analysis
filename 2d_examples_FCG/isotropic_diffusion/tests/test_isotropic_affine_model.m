function test_isotropic_affine_model
% Compare the affine path with direct quadrature, then generate/load snapshots.
root_dir = fileparts(fileparts(mfilename('fullpath')));
old_path = path;
work = tempname('/private/tmp'); mkdir(work);
cleanup = onCleanup(@() restore_test(old_path,work)); %#ok<NASGU>
addpath(fullfile(root_dir,'solvers'),fullfile(root_dir,'spatial_discretization'), ...
    fullfile(root_dir,'materials'));
grid = [4 5 4];
[affine,mesh] = assemble_affine_components(grid);
mu = [2 2;2.25 2.4;2.7 3;2.375 2.3;3 2.6];
[B,UD] = evaluate_affine_rhs(affine,mu(:,1),mu(:,2));
for j=1:size(mu,1)
    [A_direct,b_direct,direct_mesh,uD] = assemble_isotropic_3d(grid,mu(j,1),mu(j,2));
    A = evaluate_affine_matrix(affine,mu(j,1));
    assert(isequal(mesh.free,direct_mesh.free));
    assert(norm(A-A_direct,'fro')/norm(A_direct,'fro')<1e-12);
    assert(norm(B(:,j)-b_direct)/norm(b_direct)<1e-12);
    assert(norm(UD(:,j)-uD(mesh.boundary))<1e-12);
    chol(A);
    assert(min(eig(full(A-affine.A0)))>-1e-10);
    assert(min(eig(full((1+10^mu(j,1))*affine.A0-A)))>-1e-8);
    [kappa,source,dirichlet] = isotropic_coefficients(mu(j,1),mu(j,2));
    x=[0.13 0.47]; y=[0.29 0.66]; z=[0.31 0.82];
    phi=(x-.5).^2+4*(y-.5).^2+(z-.5).^2;
    expected=1+10^mu(j,1)*sin(20*pi*phi).^2;
    assert(max(abs(kappa(x,y,z)-expected))<1e-11);
    assert(max(abs(source(x,y,z)-300*pi^2*sin(pi*x).*sin(pi*y).*sin(pi*z)))<1e-11);
    gd=(3-mu(j,2))*cos(10*pi*phi)+(mu(j,2)-2)*cos(10*pi*(x+y+z));
    assert(max(abs(dirichlet(x,y,z)-gd))<1e-12);
end
assert(norm(evaluate_affine_rhs(affine,mu(:,1),2)- ...
    evaluate_affine_rhs(affine,mu(:,1),2*ones(size(mu,1),1)),'fro')<1e-12);

% Execute the real snapshot generator with temporary small-grid settings.
default_model=isotropic_model_definition(); bounds=default_model.parameter_bounds;
snapshot_config = struct('nelems',[4 4 4],'mu1_values',linspace(bounds(1,1),bounds(1,2),3), ...
    'mu2_values',bounds(2,:),'snapshot_tolerance',1e-13, ...
    'snapshot_max_iterations',500,'output_dir',fullfile(work,'snapshots'));
generator = fileread(fullfile(root_dir,'generate_snapshot_isotropic.m'));
body_start = strfind(generator,'result = struct();');
eval(generator(body_start(1):end));
[~,small_mesh] = assemble_affine_components(snapshot_config.nelems);
[reference,params] = load_isotropic_snapshots(root_dir,snapshot_config.output_dir,small_mesh);
assert(isequal(params,snapshot_result.parameters));
assert(norm(reference-snapshot_result.snapshots(small_mesh.free,:),'fro')<1e-12);
for j=1:size(params,1)
    [direct_A,direct_b] = assemble_isotropic_3d(snapshot_config.nelems,params(j,2),params(j,3));
    assert(norm(direct_b-direct_A*reference(:,j))/norm(direct_b)<1e-11);
end

% Previous boundary weights, phase-model and unversioned snapshots are rejected.
model_file=fullfile(snapshot_config.output_dir,'snapshot_model.mat');
snapshot_model.model_definition.version = 'unshifted-dirichlet-sum2-v2';
snapshot_model.model_definition.dirichlet = ...
    '(3-mu2)*cos(10*pi*phi)+(mu2-1)*cos(10*pi*(x+y+z))';
save(model_file,'snapshot_model');
assert_rejected(root_dir,snapshot_config.output_dir,small_mesh);
snapshot_model.model_definition.version = 'mu1-phase-v1';
save(model_file,'snapshot_model');
assert_rejected(root_dir,snapshot_config.output_dir,small_mesh);
delete(model_file);
assert_rejected(root_dir,snapshot_config.output_dir,small_mesh);
fprintf('ORIGINAL_POI_AFFINE_MODEL_PASSED: coefficient, stiffness, boundary loads, CG snapshots and cache identity.\n');
end

function assert_rejected(root,snapshot_dir,mesh)
rejected=false;
try
    load_isotropic_snapshots(root,snapshot_dir,mesh);
catch err
    rejected=strcmp(err.identifier,'poi:SnapshotModelMismatch');
end
assert(rejected,'Incompatible snapshot model was accepted.');
end

function restore_test(old_path,work)
path(old_path);
rmdir(work,'s');
end
