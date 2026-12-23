% Generate converged isotropic diffusion training snapshots. Edit the parameters below, then Run.
% --------------------------- parameter settings ---------------------------
snapshot_config = struct();
snapshot_config.nelems = [80 80 80];
snapshot_config.mu1_values = linspace(2,3,11);
snapshot_config.mu2_values = linspace(2,3,11);

snapshot_config.snapshot_tolerance = 1e-13;
snapshot_config.snapshot_max_iterations = 500;

root_dir = fileparts(mfilename('fullpath'));
snapshot_config.output_dir = fullfile(isotropic_results_dir(),'snapshots','unshifted-box2-3','grid80x80x80');
% --------------------------------------------------------------------------

if exist('poi_snapshot_overrides','var')
    override_fields=fieldnames(poi_snapshot_overrides);
    for override_index=1:numel(override_fields)
        override_field=override_fields{override_index};
        snapshot_config.(override_field)=poi_snapshot_overrides.(override_field);
    end
end
result = struct();

% Generate CG snapshots for the original isotropic diffusion problem
% over training points within the parameter domain in isotropic_model_definition.

% input
nelems = snapshot_config.nelems;
output_dir = snapshot_config.output_dir;

% add path
addpath(fullfile(root_dir,'materials'));
addpath(fullfile(root_dir,'spatial_discretization'));
addpath(fullfile(root_dir,'solvers'));

if ~exist(output_dir,'dir')
    mkdir(output_dir); 
end

% parameter settings for training
model_definition = isotropic_model_definition();
parameter_bounds = model_definition.parameter_bounds;
validateattributes(snapshot_config.mu1_values,{'numeric'}, ...
    {'vector','nonempty','real','finite','>=',parameter_bounds(1,1),'<=',parameter_bounds(1,2)}, ...
    mfilename,'snapshot_config.mu1_values');
validateattributes(snapshot_config.mu2_values,{'numeric'}, ...
    {'vector','nonempty','real','finite','>=',parameter_bounds(2,1),'<=',parameter_bounds(2,2)}, ...
    mfilename,'snapshot_config.mu2_values');
mu1_values = snapshot_config.mu1_values;
mu2_values = snapshot_config.mu2_values;
nparams = numel(mu1_values)*numel(mu2_values);

snapshot_tolerance = snapshot_config.snapshot_tolerance;

snapshot_max_iterations = snapshot_config.snapshot_max_iterations;

% Assemble the parameter-independent stiffness and load components once.
assembly_timer = tic;
[affine,mesh0] = assemble_affine_components(nelems);
affine_assembly_time = toc(assembly_timer);
nnode = size(mesh0.nodes,1);
snapshots = zeros(nnode,nparams);

% Columns: snapshot column number, mu1, mu2.
parameters = zeros(nparams,3);
flags = zeros(nparams,1);
iterations = zeros(nparams,1);
relative_residuals = zeros(nparams,1);
solve_times = zeros(nparams,1);

fprintf('Generating %d snapshots on a %dx%dx%d mesh (%d nodes).\n', ...
    nparams,nelems(1),nelems(2),nelems(3),nnode);

column = 0;

for i = 1:numel(mu1_values)
    mu1 = mu1_values(i);

    for j = 1:numel(mu2_values)
        mu2 = mu2_values(j);
        column = column+1;

        A = evaluate_affine_matrix(affine,mu1);
        [b,uD_boundary] = evaluate_affine_rhs(affine,mu1,mu2);

        snapshot_timer = tic;
        [u_free,residual_history,flag] = cg_solve( ...
            A,b,snapshot_tolerance,snapshot_max_iterations, ...
            zeros(numel(mesh0.free),1));
        solve_times(column) = toc(snapshot_timer);

        iterations(column) = numel(residual_history)-1;
        relative_residuals(column) = norm(b-A*u_free)/max(norm(b),eps);
        flags(column) = flag;

        if flag ~= 0 || relative_residuals(column) > 10*snapshot_tolerance
            error('poi:SnapshotNotConverged', ...
                'Reference snapshot %d failed; increase snapshot_max_iterations.',column);
        end
        snapshots(mesh0.free,column) = u_free;
        snapshots(mesh0.boundary,column) = uD_boundary;
        parameters(column,:) = [column mu1 mu2];

        if flag == 0
            snapshot_status = 'converged';
        elseif iterations(column) >= snapshot_max_iterations
            snapshot_status = 'maximum iterations reached';
        else
            snapshot_status = sprintf('stopped with flag=%d',flag);
        end

        fprintf(['[%3d/%3d] mu1=%.1f, mu2=%.1f, CG snapshot stored ' ...
            '(%s): it=%d, relres=%.3e\n'],column,nparams,mu1,mu2, ...
            snapshot_status,iterations(column),relative_residuals(column));
    end
end

snapshot_file = fullfile(output_dir,'snapshot_matrix.txt');
parameter_file = fullfile(output_dir,'snapshot_parameters.txt');
metadata_file = fullfile(output_dir,'snapshot_metadata.txt');
writematrix(snapshots,snapshot_file,'Delimiter','tab');
writematrix(parameters,parameter_file,'Delimiter','tab');
writematrix([nelems,snapshot_tolerance,snapshot_max_iterations], ...
    metadata_file,'Delimiter','tab');

fprintf('Snapshot matrix size: %d x %d (nodes x parameters).\n',size(snapshots));
fprintf('Saved snapshots  -> %s\n',snapshot_file);
fprintf('Saved parameters -> %s\n',parameter_file);
fprintf('Saved metadata   -> %s\n',metadata_file);

result.model_definition = model_definition;
result.mesh = mesh0;
result.snapshots = snapshots;
result.parameters = parameters;
result.snapshot_file = snapshot_file;
result.parameter_file = parameter_file;
result.metadata_file = metadata_file;

result.flags = flags;
result.iterations = iterations;
result.relative_residuals = relative_residuals;
result.assembly_times = affine_assembly_time;
result.solve_times = solve_times;

solver_info = [(1:nparams)', parameters(:,2:3), ...
    flags, iterations, relative_residuals, solve_times];

solver_info_file = fullfile(output_dir,'solver_info.txt');
writematrix(solver_info,solver_info_file,'Delimiter','tab');

assembly_file = fullfile(output_dir,'assembly_times.txt');

writematrix(affine_assembly_time,assembly_file,'Delimiter','tab');

snapshot_model = struct('model_definition',model_definition,'nelems',nelems, ...
    'parameters',parameters,'tolerance',snapshot_tolerance);
save(fullfile(output_dir,'snapshot_model.mat'),'snapshot_model');
snapshot_result = result;
