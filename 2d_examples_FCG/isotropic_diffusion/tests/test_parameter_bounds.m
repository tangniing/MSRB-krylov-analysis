function test_parameter_bounds
% Run-local domains, including distinct ranges, must propagate to data checks.
root=fileparts(fileparts(mfilename('fullpath')));
previous_path=path;
cleanup=onCleanup(@() path(previous_path)); %#ok<NASGU>
addpath(fullfile(root,'solvers'),fullfile(root,'materials'));
original=isotropic_model_definition();
bounds=[1 2;3 4];
model=isotropic_config_model(struct('parameter_bounds',bounds));
assert(isequal(model.parameter_bounds,bounds));
assert(isequal(isotropic_config_model(struct()),original));
assert(isequal(isotropic_model_definition(),original),'Run-local options changed global defaults.');
for bad={ones(1,4),[2 1;3 4],[1 Inf;3 4]}
    rejected=false;
    try, isotropic_model_definition(bad{1}); catch, rejected=true; end
    assert(rejected);
end
folder=tempname('/private/tmp'); mkdir(folder);
mesh=struct('nodes',zeros(2,3),'free',[1;2],'nelems',[1 1 1]);
parameters=[1 1 3;2 2 4];
snapshot_model=struct('model_definition',model,'nelems',mesh.nelems, ...
    'parameters',parameters,'tolerance',1e-13);
save(fullfile(folder,'snapshot_model.mat'),'snapshot_model');
writematrix(eye(2),fullfile(folder,'snapshot_matrix.txt'),'Delimiter','tab');
writematrix(parameters,fullfile(folder,'snapshot_parameters.txt'),'Delimiter','tab');
[u,p]=load_isotropic_snapshots(root,folder,mesh,model);
assert(isequal(u,eye(2)) && isequal(p,parameters));
rejected=false;
try
    load_isotropic_snapshots(root,folder,mesh,isotropic_model_definition([1 3;1 3]));
catch err
    rejected=strcmp(err.identifier,'poi:SnapshotModelMismatch');
end
assert(rejected,'Snapshots from a different domain were accepted.');
parameters(2,3)=4.1;
writematrix(parameters,fullfile(folder,'snapshot_parameters.txt'),'Delimiter','tab');
rejected=false;
try, load_isotropic_snapshots(root,folder,mesh,model); catch, rejected=true; end
assert(rejected,'Out-of-domain training parameters were accepted.');
fprintf('PARAMETER BOUNDS PASS: local ranges, validation, metadata mismatch and data bounds.\n');
end
