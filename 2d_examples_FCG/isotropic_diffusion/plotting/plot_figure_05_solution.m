%PLOT_FIGURE_05_SOLUTION Plot saved MSRB-FCG solution and residual fields.
% Run directly from any working directory after saving online solution fields.
% The archive's filenames/metadata determine the configuration automatically.

% --------------------------- user settings -------------------------------
test_index = 18;
experiment_name = ''; % Empty: newest paired adaptive run with saved fields.
figure_visible = 'on';
title_y_offset = 0.04; % Upward title shift as a fraction of the axes height.
% -------------------------------------------------------------------------

plot_dir = fileparts(mfilename('fullpath'));
root_dir = fileparts(plot_dir);
addpath(root_dir,fullfile(root_dir,'spatial_discretization'), ...
    fullfile(root_dir,'materials'),fullfile(root_dir,'solvers'));
[data_dir,result_tag] = select_field_archive(isotropic_results_dir(),experiment_name);
tagged_input_file = @(stem) fullfile(data_dir,sprintf( ...
    '%s_%s.txt',stem,result_tag));
fprintf('3-D fields: %s\nSample: %d\n',data_dir,test_index);

metadata = read_required_matrix(tagged_input_file('plot_metadata'));
if numel(metadata) < 3
    error('The plot metadata must contain the three mesh dimensions.');
end
nelems = metadata(1:3);
solutions = read_required_matrix( ...
    tagged_input_file('tar_fcg_gmg_solutions'));
residuals = read_required_matrix( ...
    tagged_input_file('tar_fcg_gmg_nodal_residuals'));
test_parameters = read_required_matrix( ...
    tagged_input_file('test_parameters'));
ntest = size(solutions,2);
validate_sample_index(test_index,ntest);
if size(residuals,2) ~= ntest
    error('Solution and residual files contain different sample counts.');
end
if size(test_parameters,1) ~= ntest || size(test_parameters,2) < 3
    error(['test_parameters must contain one row per solution and the ' ...
        'columns [sample index, mu1, mu2].']);
end

mesh = tensor_hex_mesh(nelems);
full_solution = solutions(:,test_index);
full_residual = residuals(:,test_index);
mu1 = test_parameters(test_index,2);
mu2 = test_parameters(test_index,3);
stored_config = load(fullfile(data_dir,'config.mat'),'poi_workflow_config');
export_config = stored_config.poi_workflow_config;
expected_model = isotropic_config_model(export_config);
assert(isfield(export_config,'model_definition') && ...
    isequaln(export_config.model_definition,expected_model), ...
    'poi:PlotModelMismatch', ...
    'Saved fields use a different model; select or generate results for the current boundary formula.');

% Older field exports stored only free-node values and left boundary rows zero.
% Restore the prescribed Dirichlet data for a physical full-domain plot.
[~,~,dirichlet] = isotropic_coefficients(mu1,mu2);
boundary_xyz = mesh.nodes(mesh.boundary,:);
full_solution(mesh.boundary) = dirichlet( ...
    boundary_xyz(:,1),boundary_xyz(:,2),boundary_xyz(:,3));
parameter_title = sprintf( ...
    '$\\mu_1=%.4f,\\quad\\mu_2=%.4f$',mu1,mu2);
output_dir = fullfile(isotropic_results_dir(),'figures');
if ~isfolder(output_dir), mkdir(output_dir); end
% Repeated runs and sample selections replace the figures for this setting.
if isfield(export_config,'first_level_selection') && ...
        strcmp(export_config.first_level_selection,'tau-rel')
    output_prefix = fullfile(output_dir,sprintf( ...
        'figure_05_field_auto-start%.15g-rel%.15g-growth%g-t%g',export_config.eps_svd_initial, ...
        export_config.tau_rel,export_config.tau_rel_growth,export_config.memory));
else
    output_prefix = fullfile(output_dir,sprintf( ...
        'figure_05_field_ini%.15g-rel%.15g-t%g',export_config.eps_svd_initial, ...
        export_config.tau_rel,export_config.memory));
end
solution_png = [output_prefix '_solution.png'];
residual_png = [output_prefix '_residual.png'];
solution_eps = [output_prefix '_solution.eps'];
residual_eps = [output_prefix '_residual.eps'];

nnode = size(mesh.nodes,1);
if numel(full_solution) ~= nnode || numel(full_residual) ~= nnode
    error('Solution and residual vectors must contain one value per node.');
end

shape = mesh.shape;
x = linspace(0,1,shape(1));
y = linspace(0,1,shape(2));
z = linspace(0,1,shape(3));
[X,Y,Z] = meshgrid(x,y,z);

% tensor_hex_mesh stores x as its fastest index; slice/interp3 expects the
% meshgrid ordering y-by-x-by-z.
solution_grid = permute(reshape(full_solution,shape),[2 1 3]);
residual_grid = permute(reshape(full_residual,shape),[2 1 3]);

% Save the solution and residual as two independent figures.  In each
% figure the axes and colorbar occupy disjoint, explicitly reserved areas.
solution_figure = figure('Color','w','Visible',figure_visible, ...
    'Position',[80 80 900 760]);
solution_axes = axes(solution_figure,'Units','normalized', ...
    'Position',[0.18 0.22 0.48 0.56]);

plot_cutaway_field(solution_axes,X,Y,Z,solution_grid);

solution_title = title(solution_axes,['Full-cube solution: ' parameter_title], ...
    'Interpreter','latex','FontSize',15);

colormap(solution_axes,parula(256));
solution_colorbar = colorbar(solution_axes,'eastoutside');

drawnow;

set(solution_axes,'Position',[0.18 0.22 0.48 0.56], ...
    'TickLabelInterpreter','latex','FontName','Times New Roman');
set(solution_colorbar,'Units','normalized', ...
    'Position',[0.75 0.29 0.022 0.42], ...
    'TickLabelInterpreter','latex','FontName','Times New Roman');
drawnow;
solution_title.Units = 'normalized';
solution_title.Position(2) = solution_title.Position(2) + title_y_offset;

% Complete both exports before creating the residual figure. Some MATLAB
% graphics backends invalidate a second open figure while writing EPS.
exportgraphics(solution_figure,solution_png, ...
    'Resolution',250,'BackgroundColor','white');

exportgraphics(solution_figure,solution_eps, ...
    'ContentType','image','Resolution',300,'BackgroundColor','white');

residual_figure = figure('Color','w','Visible',figure_visible, ...
    'Position',[80 80 900 760]);

residual_axes = axes(residual_figure,'Units','normalized', ...
    'Position',[0.18 0.22 0.48 0.56]);

plot_cutaway_field(residual_axes,X,Y,Z,residual_grid);

residual_title = title(residual_axes, ...
    'Relative nodal residual', ...
    'Interpreter','latex','FontSize',13);
colormap(residual_axes,soft_diverging(256));
residual_colorbar = colorbar(residual_axes,'eastoutside');

residual_limit = max(abs(full_residual));

if residual_limit > 0
    clim(residual_axes,[-residual_limit,residual_limit]);
end

drawnow;

set(residual_axes,'Position',[0.18 0.22 0.48 0.56], ...
    'TickLabelInterpreter','latex','FontName','Times New Roman');
set(residual_colorbar,'Units','normalized', ...
    'Position',[0.75 0.29 0.022 0.42], ...
    'TickLabelInterpreter','latex','FontName','Times New Roman');
drawnow;
residual_title.Units = 'normalized';
residual_title.Position(2) = residual_title.Position(2) + title_y_offset;

exportgraphics(residual_figure,residual_png, ...
    'Resolution',250,'BackgroundColor','white');

exportgraphics(residual_figure,residual_eps, ...
    'ContentType','image','Resolution',300,'BackgroundColor','white');
drawnow;

files = struct( ...
    'solution_png',solution_png, ...
    'residual_png',residual_png, ...
    'solution_eps',solution_eps, ...
    'residual_eps',residual_eps);
fprintf('3-D figures saved:\n%s\n%s\n%s\n%s\n', ...
    solution_png,residual_png,solution_eps,residual_eps);

function [data_dir,result_tag] = select_field_archive(root_dir,experiment_name)
results_dir = fullfile(root_dir,'online_results');
if isempty(experiment_name)
    % The paired workflow writes fixed fields last. Figure 5 uses the adaptive run.
    candidates = dir(fullfile(results_dir,'compare-adaptive-*','tar_fcg_gmg_solutions_*.txt'));
else
    candidates = dir(fullfile(results_dir,experiment_name,'tar_fcg_gmg_solutions_*.txt'));
end
if isempty(candidates)
    error('poi:MissingSolutionFields', ...
        ['No matching saved 3-D fields in %s. Select experiment_name or set run_mode to both and save_solution_fields=true ' ...
         'in the workflow configuration and rerun the online stage.'],results_dir);
end
[~,order] = sort([candidates.datenum],'descend');
for index = order
    file = candidates(index);
    tag = extractBetween(file.name,'tar_fcg_gmg_solutions_','.txt');
    tag = tag{1};
    required = {'tar_fcg_gmg_nodal_residuals','plot_metadata','test_parameters'};
    complete = isfile(fullfile(file.folder,'config.mat'));
    if isempty(experiment_name)
        complete = complete && isfile(fullfile(file.folder,'workflow_summary.mat'));
    end
    for j = 1:numel(required)
        complete = complete && isfile(fullfile(file.folder, ...
            sprintf('%s_%s.txt',required{j},tag)));
    end
    if complete
        data_dir = file.folder;
        result_tag = tag;
        return;
    end
end
error('poi:IncompleteSolutionFields', ...
    'Saved solution fields lack matching residuals/metadata/parameters in %s.',results_dir);
end

function matrix = read_required_matrix(file_name)

if exist(file_name,'file') ~= 2
    error('Required text file not found: %s. Run online_msrb_fcg.m first.', ...
        file_name);
end
matrix = readmatrix(file_name);

end

function validate_sample_index(sample_index,ntest)

if ~isscalar(sample_index) || sample_index ~= round(sample_index) || ...
        sample_index < 1 || sample_index > ntest
    error('Sample index must be an integer between 1 and %d.',ntest);
end

end

function plot_cutaway_field(axes_handle,X,Y,Z,field)
% Remove the upper octant nearest the camera (x large, y large, z large).
% The remaining outer faces and the three newly exposed mid-planes are
% plotted separately, producing a genuine cutaway instead of overlapping
% full-domain slices.

x_values = squeeze(X(1,:,1));
y_values = squeeze(Y(:,1,1));
z_values = squeeze(Z(1,1,:));
[~,ix_cut] = min(abs(x_values-0.5));
[~,iy_cut] = min(abs(y_values-0.5));
[~,iz_cut] = min(abs(z_values-0.5));
hold(axes_handle,'on');

% Outer face x=0 remains intact.
[Xs,Ys,Zs,Cs] = x_face(X,Y,Z,field,1);
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);

% Outer face x=1. Use two index-aligned rectangles to retain everything
% except y >= y_cut and z >= z_cut.
[Xs,Ys,Zs,Cs] = x_face(X,Y,Z,field,size(X,2));
plot_surface_piece(axes_handle, ...
    Xs(:,1:iz_cut),Ys(:,1:iz_cut),Zs(:,1:iz_cut),Cs(:,1:iz_cut));
plot_surface_piece(axes_handle, ...
    Xs(1:iy_cut,iz_cut:end),Ys(1:iy_cut,iz_cut:end), ...
    Zs(1:iy_cut,iz_cut:end),Cs(1:iy_cut,iz_cut:end));

% Outer face y=0 remains intact.
[Xs,Ys,Zs,Cs] = y_face(X,Y,Z,field,1);
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);

% Outer face y=1, split along the same x and z grid lines.
[Xs,Ys,Zs,Cs] = y_face(X,Y,Z,field,size(X,1));
plot_surface_piece(axes_handle, ...
    Xs(:,1:iz_cut),Ys(:,1:iz_cut),Zs(:,1:iz_cut),Cs(:,1:iz_cut));
plot_surface_piece(axes_handle, ...
    Xs(1:ix_cut,iz_cut:end),Ys(1:ix_cut,iz_cut:end), ...
    Zs(1:ix_cut,iz_cut:end),Cs(1:ix_cut,iz_cut:end));

% Bottom face remains intact.
[Xs,Ys,Zs,Cs] = z_face(X,Y,Z,field,1);
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);

% Top face, split along the same x and y grid lines.
[Xs,Ys,Zs,Cs] = z_face(X,Y,Z,field,size(X,3));
plot_surface_piece(axes_handle, ...
    Xs(1:iy_cut,:),Ys(1:iy_cut,:),Zs(1:iy_cut,:),Cs(1:iy_cut,:));
plot_surface_piece(axes_handle, ...
    Xs(iy_cut:end,1:ix_cut),Ys(iy_cut:end,1:ix_cut), ...
    Zs(iy_cut:end,1:ix_cut),Cs(iy_cut:end,1:ix_cut));

% Three internal faces exposed by removing the octant. Their first rows
% and columns are exactly the same cut-grid nodes used by the outer faces.
[Xs,Ys,Zs,Cs] = x_face(X,Y,Z,field,ix_cut);
plot_surface_piece(axes_handle, ...
    Xs(iy_cut:end,iz_cut:end),Ys(iy_cut:end,iz_cut:end), ...
    Zs(iy_cut:end,iz_cut:end),Cs(iy_cut:end,iz_cut:end));

[Xs,Ys,Zs,Cs] = y_face(X,Y,Z,field,iy_cut);
plot_surface_piece(axes_handle, ...
    Xs(ix_cut:end,iz_cut:end),Ys(ix_cut:end,iz_cut:end), ...
    Zs(ix_cut:end,iz_cut:end),Cs(ix_cut:end,iz_cut:end));

[Xs,Ys,Zs,Cs] = z_face(X,Y,Z,field,iz_cut);
plot_surface_piece(axes_handle, ...
    Xs(iy_cut:end,ix_cut:end),Ys(iy_cut:end,ix_cut:end), ...
    Zs(iy_cut:end,ix_cut:end),Cs(iy_cut:end,ix_cut:end));

hold(axes_handle,'off');

axis(axes_handle,[0 1 0 1 0 1]);
axis(axes_handle,'equal');
axis(axes_handle,'vis3d');
view(axes_handle,135,24);
grid(axes_handle,'off');
box(axes_handle,'off');
xlabel(axes_handle,'$x$','Interpreter','latex');
ylabel(axes_handle,'$y$','Interpreter','latex');
z_axis_label = zlabel(axes_handle,'$z$','Interpreter','latex', ...
    'FontSize',13,'Color',[0 0 0]);
set(z_axis_label,'Units','normalized', ...
    'Position',[-0.072 0.72 0], ...
    'Rotation',90,'Clipping','off','Visible','on');
set(axes_handle,'Projection','perspective', ...
    'TickLabelInterpreter','latex','FontName','Times New Roman', ...
    'ZColor',[0 0 0],'ZTick',0:0.2:1);

% Leave more space around the cube without moving the axes or colorbar.
camzoom(axes_handle,0.9);

end

function [Xs,Ys,Zs,Cs] = x_face(X,Y,Z,C,index)

Xs = squeeze(X(:,index,:));
Ys = squeeze(Y(:,index,:));
Zs = squeeze(Z(:,index,:));
Cs = squeeze(C(:,index,:));

end

function [Xs,Ys,Zs,Cs] = y_face(X,Y,Z,C,index)

Xs = squeeze(X(index,:,:));
Ys = squeeze(Y(index,:,:));
Zs = squeeze(Z(index,:,:));
Cs = squeeze(C(index,:,:));

end

function [Xs,Ys,Zs,Cs] = z_face(X,Y,Z,C,index)

Xs = X(:,:,index);
Ys = Y(:,:,index);
Zs = Z(:,:,index);
Cs = C(:,:,index);

end

function plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs)

surf(axes_handle,Xs,Ys,Zs,Cs, ...
    'FaceColor','interp', ...
    'EdgeColor',[0.30 0.32 0.36], ...
    'LineWidth',0.18, ...
    'FaceAlpha',0.98, ...
    'EdgeAlpha',0.42);

end

function colors = soft_diverging(number_of_colors)

anchors = [ ...
    0.25 0.43 0.70; ...
    0.67 0.78 0.88; ...
    0.96 0.95 0.91; ...
    0.88 0.69 0.61; ...
    0.70 0.30 0.30];
anchor_positions = linspace(0,1,size(anchors,1));
query_positions = linspace(0,1,number_of_colors);
colors = interp1(anchor_positions,anchors,query_positions,'pchip');
colors = min(max(colors,0),1);

end
