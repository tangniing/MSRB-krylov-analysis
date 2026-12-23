% Generate converged reference solutions for the seven-parameter anisotropic diffusion model.
% --------------------------- parameter settings ---------------------------
snapshot_config = struct();
snapshot_config.nelems = [80 80 80];
snapshot_config.ntrain = 600;
snapshot_config.training_seed = 10086;

snapshot_config.snapshot_tolerance = 1e-13;
snapshot_config.snapshot_max_iterations = 5000;

root_dir = fileparts(mfilename('fullpath'));
snapshot_config.output_dir = fullfile(anisotropic_results_dir(),'snapshots');
% --------------------------------------------------------------------------

addpath(fullfile(root_dir,'materials'), ...
    fullfile(root_dir,'spatial_discretization'),fullfile(root_dir,'solvers'));

nelems = snapshot_config.nelems;
output_dir = snapshot_config.output_dir;
if ~isfolder(output_dir), mkdir(output_dir); end
[mu_train,unit_parameters,sampling_generator] = sample_anisotropic_training_parameters( ...
    snapshot_config.ntrain,snapshot_config.training_seed);

assembly_timer = tic;
[affine,mesh] = assemble_affine_components(nelems);
affine_assembly_seconds = toc(assembly_timer);

ntrain = size(mu_train,1); nfree = numel(mesh.free);
parameters = [(1:ntrain)',mu_train];
snapshots = zeros(size(mesh.nodes,1),ntrain);
flags = zeros(ntrain,1); iterations = zeros(ntrain,1);
relative_residuals = zeros(ntrain,1); solve_times = zeros(ntrain,1);

for sample = 1:ntrain
    [A,b] = assemble_anisotropic_system(affine,mu_train(sample,:));

    solve_timer = tic;
    [u,history,flag] = cg_solve(A,b,snapshot_config.snapshot_tolerance, ...
        snapshot_config.snapshot_max_iterations,zeros(nfree,1));
    solve_times(sample) = toc(solve_timer);

    flags(sample) = flag;
    iterations(sample) = numel(history)-1;
    relative_residuals(sample) = norm(b-A*u)/max(norm(b),eps);

    % Accept CG's convergence decision; record the recomputed residual separately.
    if flag ~= 0 || ~isfinite(relative_residuals(sample))
        error('santo:SnapshotNotConverged', ...
            'Reference sample %d failed (flag=%d, residual=%.3e).', ...
            sample,flag,relative_residuals(sample));
    end
    snapshots(mesh.free,sample) = u;
    fprintf('[%d/%d] CG iterations=%d, true relative residual=%.3e\n', ...
        sample,ntrain,iterations(sample),relative_residuals(sample));
end

parameter_order = affine.parameter_order;
snapshot_file = fullfile(output_dir,'snapshot_matrix.mat');
save(snapshot_file,'snapshots','parameters','nelems','parameter_order', ...
    'snapshot_config','unit_parameters','sampling_generator','flags', ...
    'iterations','relative_residuals','solve_times','affine_assembly_seconds','-v7.3');

writematrix(parameters,fullfile(output_dir,'snapshot_parameters.txt'),'Delimiter','tab');
writematrix([nelems,snapshot_config.snapshot_tolerance, ...
    snapshot_config.snapshot_max_iterations], ...
    fullfile(output_dir,'snapshot_metadata.txt'),'Delimiter','tab');
writematrix([(1:ntrain)',mu_train,flags,iterations,relative_residuals,solve_times], ...
    fullfile(output_dir,'solver_info.txt'),'Delimiter','tab');

snapshot_result = struct('config',snapshot_config,'snapshot_file',snapshot_file, ...
    'parameters',parameters,'flags',flags,'iterations',iterations, ...
    'relative_residuals',relative_residuals,'solve_times',solve_times);
fprintf('Saved anisotropic diffusion reference snapshots: %s\n',snapshot_file);
