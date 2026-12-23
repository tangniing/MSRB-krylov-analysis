%PLOT_FIGURE_06_SOLUTION anisotropic diffusion solution fields: isosurfaces, cube faces and three mid-sections.
% Migrated from three_dimension_santo/plotting/plot_figure_05_solution.m.
% New paper summaries omit full solution vectors. Reconstruct only the selected
% adaptive sample with its saved bases/settings once, then reuse a field cache.
% This visualization replay never changes the saved benchmark timings/results.

%% Editable settings
plot_root = fileparts(mfilename('fullpath'));
plot3d_config = struct();
plot3d_config.results_dir = fullfile(anisotropic_results_dir(),'online_results');
plot3d_config.experiment = '';       % Latest completed adaptive run, or its folder name.

plot3d_config.sample_index = 6;      % Same numbering as plot_figure_06_residual_bounds.m.
plot3d_config.output_dir = fullfile(anisotropic_results_dir(),'figures','solution_fields');
plot3d_config.rebuild_solution = false; % True recomputes this sample and refreshes its cache.
plot3d_config.visible = 'on';        % Display and keep the five figures open; 'off' exports only.

plot3d_config.figure_size = [8.0 6.4]; % Inches.
plot3d_config.view = [132 20];
plot3d_config.isosurface_fractions = [0.18 0.38 0.58 0.78 0.92];
plot3d_config.isosurface_alphas = [0.46 0.54 0.63 0.74 0.86];
plot3d_config.slice_coordinate = 0.5;
plot3d_config.resolution = 250;

if exist('santo_plot3d_overrides','var')
    names=fieldnames(santo_plot3d_overrides);
    for k=1:numel(names)
        assert(isfield(plot3d_config,names{k}),'santo:InvalidPlot3DOption', ...
            'Unknown 3D plotting option: %s.',names{k});
        plot3d_config.(names{k})=santo_plot3d_overrides.(names{k});
    end
end
validateattributes(plot3d_config.sample_index,{'numeric'},{'scalar','integer','positive'});
validateattributes(plot3d_config.figure_size,{'numeric'},{'vector','numel',2,'positive','finite'});
validateattributes(plot3d_config.view,{'numeric'},{'vector','numel',2,'real','finite'});
validateattributes(plot3d_config.isosurface_fractions,{'numeric'}, ...
    {'vector','nonempty','real','finite','>',0,'<',1,'increasing'});
validateattributes(plot3d_config.isosurface_alphas,{'numeric'}, ...
    {'vector','real','finite','>=',0,'<=',1,'numel',numel(plot3d_config.isosurface_fractions)});
validateattributes(plot3d_config.slice_coordinate,{'numeric'},{'scalar','real','finite','>=',0,'<=',1});
validateattributes(plot3d_config.resolution,{'numeric'},{'scalar','integer','positive'});
addpath(fullfile(plot_root,'spatial_discretization'),fullfile(plot_root,'materials'), ...
    fullfile(plot_root,'solvers'));

%% Read the chosen experiment and restore/reconstruct its nodal solution
[archive,variant,source_file] = select_plot3d_archive(plot3d_config);
assert(plot3d_config.sample_index<=size(archive.online.runs,1), ...
    'santo:InvalidPlotSample','Sample index exceeds the archived test set.');
test_index=plot3d_config.sample_index;
mu=archive.online.test_parameters(test_index,2:end);
nelems=variant.config.nelems;
mesh=tensor_hex_mesh(nelems);
assert(numel(mu)==7 && all(isfinite(mu)),'Expected seven anisotropic diffusion parameters.');
[folder,~]=fileparts(source_file); [~,experiment_name]=fileparts(folder);
if ~isfolder(plot3d_config.output_dir), mkdir(plot3d_config.output_dir); end
field_label=erase(experiment_name,'figure_06_');
output_prefix=fullfile(plot3d_config.output_dir,sprintf('figure_06_%s_sample%02d',field_label,test_index));
cache_file=[output_prefix '-field.mat'];
source_stat=dir(source_file);
cache_key=struct('source_file',source_file,'source_bytes',source_stat.bytes, ...
    'source_datenum',source_stat.datenum,'sample_index',test_index,'mu',mu, ...
    'config',variant.config,'basis_files',{variant.basis_files});
field_data=[]; used_cached_solution=false;
if isfile(cache_file) && ~plot3d_config.rebuild_solution
    cached=load(cache_file,'field_data');
    if isfield(cached,'field_data') && isequaln(cached.field_data.cache_key,cache_key)
        field_data=cached.field_data; used_cached_solution=true;
        fprintf('Using cached nodal solution: %s\n',cache_file);
    end
end
if isempty(field_data)
    fprintf('Reconstructing only sample %d from %s\nmu=%s\n',test_index,source_file,mat2str(mu,8));
    local_bases=fullfile(fileparts(plot3d_config.results_dir),'offline_results',experiment_name);
    field_data=reconstruct_sample(archive,variant,test_index,mu,mesh,local_bases);
    field_data.cache_key=cache_key;
    save(cache_file,'field_data','-v7.3');
end
full_solution=field_data.full_solution;
assert(numel(full_solution)==size(mesh.nodes,1) && all(isfinite(full_solution)), ...
    'santo:InvalidPlotField','Cached field must contain finite values at every node.');
assert(field_data.true_relative_residual<=archive.online.config.tol, ...
    'santo:InvalidPlotField','The reconstructed field failed true-residual verification.');
fprintf('Sample %d: AD-MSRB-FCG, %d iterations, true residual %.6e; mesh %s\n', ...
    test_index,field_data.iterations,field_data.true_relative_residual,mat2str(nelems));
y0 = mu(4:6);
sigma = mu(7);
v = mu(1:3);
shape = mesh.shape;
x1 = linspace(0,1,shape(1));
x2 = linspace(0,1,shape(2));
x3 = linspace(0,1,shape(3));

% tensor_hex_mesh stores x1 as its fastest index. SOLUTION_ND follows
% ndgrid order; SOLUTION_GRID follows meshgrid order for surface routines.
solution_nd = reshape(full_solution,shape);
solution_grid = permute(solution_nd,[2 1 3]);
[X1,X2,X3] = meshgrid(x1,x2,x3);
solution_limits = finite_color_limits(full_solution);

slice_x1_x2 = interpolate_dimension(solution_nd,x3,3,plot3d_config.slice_coordinate);
slice_x1_x3 = interpolate_dimension(solution_nd,x2,2,plot3d_config.slice_coordinate);
slice_x2_x3 = interpolate_dimension(solution_nd,x1,1,plot3d_config.slice_coordinate);

parameter_title = sprintf( ...
    ['$\\mathbf{v}=(%.4f,%.4f,%.4f),\\quad' ...
     '\\mathbf{r}_0=(%.4f,%.4f,%.4f),\\quad\\sigma=%.4f$'], ...
    v(1),v(2),v(3),y0(1),y0(2),y0(3),sigma);
parameterized_prefix = output_prefix;

% (1) Full-cube three-dimensional grid plot.
cube_figure = new_figure(plot3d_config);
cube_axes = axes(cube_figure,'Units','normalized', ...
    'Position',[0.13 0.10 0.60 0.72]);
plot_full_cube_field(cube_axes,X1,X2,X3,solution_grid,solution_limits,plot3d_config);
add_solution_colorbar(cube_axes,[0.75 0.24 0.025 0.50]);
add_field_title(cube_figure,'Full-cube solution',parameter_title,cube_axes);

% (2) x1-x2 color section at x3=0.5.
slice_x1_x2_figure = new_figure(plot3d_config);
slice_x1_x2_axes = axes(slice_x1_x2_figure,'Units','normalized', ...
    'Position',[0.14 0.12 0.62 0.70]);
imagesc(slice_x1_x2_axes,x1,x2,slice_x1_x2.');
configure_color_section(slice_x1_x2_axes,solution_limits,'$x$','$y$');
add_field_title(slice_x1_x2_figure,sprintf('$z=%g$',plot3d_config.slice_coordinate),parameter_title);
add_solution_colorbar(slice_x1_x2_axes,[0.78 0.20 0.025 0.60]);

% (3) x1-x3 color section at x2=0.5.
slice_x1_x3_figure = new_figure(plot3d_config);
slice_x1_x3_axes = axes(slice_x1_x3_figure,'Units','normalized', ...
    'Position',[0.14 0.12 0.62 0.70]);
imagesc(slice_x1_x3_axes,x1,x3,slice_x1_x3.');
configure_color_section(slice_x1_x3_axes,solution_limits,'$x$','$z$');
add_field_title(slice_x1_x3_figure,sprintf('$y=%g$',plot3d_config.slice_coordinate),parameter_title);
add_solution_colorbar(slice_x1_x3_axes,[0.78 0.20 0.025 0.60]);

% (4) x2-x3 color section at x1=0.5.
slice_x2_x3_figure = new_figure(plot3d_config);
slice_x2_x3_axes = axes(slice_x2_x3_figure,'Units','normalized', ...
    'Position',[0.14 0.12 0.62 0.70]);
imagesc(slice_x2_x3_axes,x2,x3,slice_x2_x3.');
configure_color_section(slice_x2_x3_axes,solution_limits,'$y$','$z$');
add_field_title(slice_x2_x3_figure,sprintf('$x=%g$',plot3d_config.slice_coordinate),parameter_title);
add_solution_colorbar(slice_x2_x3_axes,[0.78 0.20 0.025 0.60]);

% (5) High-contrast, moderately opaque isosurfaces.
isosurface_figure = new_figure(plot3d_config);
isosurface_axes = axes(isosurface_figure,'Units','normalized', ...
    'Position',[0.13 0.10 0.60 0.72]);
plot_solution_isosurfaces( ...
    isosurface_axes,X1,X2,X3,solution_grid,solution_limits,plot3d_config);
add_solution_colorbar(isosurface_axes,[0.75 0.24 0.025 0.50]);
add_field_title(isosurface_figure,'Isosurfaces of $u(\mathbf{r})$',parameter_title,isosurface_axes);

drawnow;
files = export_all_figures(parameterized_prefix,plot3d_config, ...
    cube_figure,slice_x1_x2_figure,slice_x1_x3_figure, ...
    slice_x2_x3_figure,isosurface_figure);

santo_plot3d_result=struct('config',plot3d_config,'source_file',source_file, ...
    'sample_index',test_index,'mu',mu,'nelems',nelems,'cache_file',cache_file, ...
    'true_relative_residual',field_data.true_relative_residual, ...
    'used_cached_solution',used_cached_solution,'files',files);
save([output_prefix '-plot-data.mat'],'santo_plot3d_result');
if strcmp(plot3d_config.visible,'off')
    close(cube_figure); close(slice_x1_x2_figure); close(slice_x1_x3_figure);
    close(slice_x2_x3_figure); close(isosurface_figure);
end
fprintf('Saved 3D figures: %s_*\n',output_prefix);

function section = interpolate_dimension(U,coordinates,dimension,value)

permutation = [dimension,setdiff(1:3,dimension,'stable')];
permuted_U = permute(U,permutation);
section = squeeze(interp1(coordinates,permuted_U,value,'linear'));

end

function figure_handle = new_figure(settings)

figure_handle = figure('Color','w','Visible',settings.visible,'Units','inches', ...
    'Position',[1 1 settings.figure_size]);
set(figure_handle,'PaperPositionMode','auto');

end

function plot_full_cube_field(axes_handle,X1,X2,X3,U,limits,settings)

hold(axes_handle,'on');

[Xs,Ys,Zs,Cs] = x1_face(X1,X2,X3,U,1);
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);
[Xs,Ys,Zs,Cs] = x1_face(X1,X2,X3,U,size(X1,2));
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);
[Xs,Ys,Zs,Cs] = x2_face(X1,X2,X3,U,1);
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);
[Xs,Ys,Zs,Cs] = x2_face(X1,X2,X3,U,size(X1,1));
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);
[Xs,Ys,Zs,Cs] = x3_face(X1,X2,X3,U,1);
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);
[Xs,Ys,Zs,Cs] = x3_face(X1,X2,X3,U,size(X1,3));
plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs);

hold(axes_handle,'off');
configure_spatial_axes(axes_handle,settings);
colormap(axes_handle,parula(256));
clim(axes_handle,limits);

end

function plot_solution_isosurfaces(axes_handle,X1,X2,X3,U,limits,settings)

hold(axes_handle,'on');
value_range = limits(2)-limits(1);
levels = limits(1)+settings.isosurface_fractions*value_range;

% Show all mesh divisions on the six boundary faces.  Drawing every
% interior edge of an 80-by-80-by-80 mesh would obscure the isosurfaces.
plot_boundary_mesh_grid(axes_handle,X1,X2,X3);

% Draw outer low values first and high-value inner surfaces last. Direct scalar
% CData and the common CLim make every face use exactly the color shown at
% the same value on the colorbar. Lighting is intentionally disabled so it
% cannot whiten or darken the colormap colors.
face_alphas = settings.isosurface_alphas;
for level_index = 1:numel(levels)
    level = levels(level_index);
    [faces,vertices] = isosurface(X1,X2,X3,U,level);
    if isempty(faces)
        continue;
    end
    patch(axes_handle,'Faces',faces,'Vertices',vertices, ...
        'FaceVertexCData',level*ones(size(vertices,1),1), ...
        'FaceColor','flat','EdgeColor',[0.12 0.12 0.12], ...
        'LineWidth',0.12,'EdgeAlpha',0.10, ...
        'FaceAlpha',face_alphas(level_index));
end

hold(axes_handle,'off');
configure_spatial_axes(axes_handle,settings);
colormap(axes_handle,turbo(256));
clim(axes_handle,limits);

end

function plot_boundary_mesh_grid(axes_handle,X1,X2,X3)

x1 = reshape(X1(1,:,1),1,[]);
x2 = reshape(X2(:,1,1),1,[]);
x3 = reshape(X3(1,1,:),1,[]);
grid_color = [0.38 0.38 0.38];
grid_style = ':';
grid_width = 0.30;
grid_alpha = 0.34;

% x1 = 0 and x1 = 1 faces.
[face_x2,face_x3] = meshgrid(x2,x3);
plot_mesh_face(axes_handle,zeros(size(face_x2)),face_x2,face_x3, ...
    grid_color,grid_style,grid_width,grid_alpha);
plot_mesh_face(axes_handle,ones(size(face_x2)),face_x2,face_x3, ...
    grid_color,grid_style,grid_width,grid_alpha);

% x2 = 0 and x2 = 1 faces.
[face_x1,face_x3] = meshgrid(x1,x3);
plot_mesh_face(axes_handle,face_x1,zeros(size(face_x1)),face_x3, ...
    grid_color,grid_style,grid_width,grid_alpha);
plot_mesh_face(axes_handle,face_x1,ones(size(face_x1)),face_x3, ...
    grid_color,grid_style,grid_width,grid_alpha);

% x3 = 0 and x3 = 1 faces.
[face_x1,face_x2] = meshgrid(x1,x2);
plot_mesh_face(axes_handle,face_x1,face_x2,zeros(size(face_x1)), ...
    grid_color,grid_style,grid_width,grid_alpha);
plot_mesh_face(axes_handle,face_x1,face_x2,ones(size(face_x1)), ...
    grid_color,grid_style,grid_width,grid_alpha);

end

function plot_mesh_face(axes_handle,X,Y,Z,color,line_style,line_width,alpha)

mesh(axes_handle,X,Y,Z, ...
    'FaceColor','none', ...
    'EdgeColor',color, ...
    'EdgeAlpha',alpha, ...
    'LineStyle',line_style, ...
    'LineWidth',line_width, ...
    'HandleVisibility','off');

end

function configure_spatial_axes(axes_handle,settings)

axis(axes_handle,[0 1 0 1 0 1]);
axis(axes_handle,'equal');
axis(axes_handle,'vis3d');
grid(axes_handle,'on');
box(axes_handle,'on');
xlabel(axes_handle,'$x$','Interpreter','latex','FontSize',15);
ylabel(axes_handle,'$y$','Interpreter','latex','FontSize',15);
zlabel(axes_handle,'$z$','Interpreter','latex','FontSize',15);
set_common_axes_style(axes_handle);
view(axes_handle,settings.view);
set(axes_handle,'Projection','orthographic');
camzoom(axes_handle,0.76);

end

function configure_color_section(axes_handle,limits,x_label,y_label)

set(axes_handle,'YDir','normal');
axis(axes_handle,'image');
box(axes_handle,'on');
xlabel(axes_handle,x_label,'Interpreter','latex','FontSize',15);
ylabel(axes_handle,y_label,'Interpreter','latex','FontSize',15);
set_common_axes_style(axes_handle);
colormap(axes_handle,parula(256));
clim(axes_handle,limits);

end

function set_common_axes_style(axes_handle)

set(axes_handle, ...
    'TickDir','out', ...
    'FontName','Times New Roman', ...
    'FontSize',12, ...
    'LineWidth',1.0);

end

function add_solution_colorbar(axes_handle,position)

colorbar_handle = colorbar(axes_handle,'eastoutside');
colorbar_handle.Label.String = '$u(\mathbf{r})$';
colorbar_handle.Label.Interpreter = 'latex';
set(colorbar_handle,'TickLabelInterpreter','latex', ...
    'FontName','Times New Roman','Units','normalized', ...
    'Position',position);

end

function [Xs,Ys,Zs,Cs] = x1_face(X1,X2,X3,U,index)

Xs = squeeze(X1(:,index,:));
Ys = squeeze(X2(:,index,:));
Zs = squeeze(X3(:,index,:));
Cs = squeeze(U(:,index,:));

end

function [Xs,Ys,Zs,Cs] = x2_face(X1,X2,X3,U,index)

Xs = squeeze(X1(index,:,:));
Ys = squeeze(X2(index,:,:));
Zs = squeeze(X3(index,:,:));
Cs = squeeze(U(index,:,:));

end

function [Xs,Ys,Zs,Cs] = x3_face(X1,X2,X3,U,index)

Xs = X1(:,:,index);
Ys = X2(:,:,index);
Zs = X3(:,:,index);
Cs = U(:,:,index);

end

function plot_surface_piece(axes_handle,Xs,Ys,Zs,Cs)

surf(axes_handle,Xs,Ys,Zs,Cs, ...
    'FaceColor','interp', ...
    'EdgeColor',[0.30 0.32 0.36], ...
    'LineWidth',0.18, ...
    'FaceAlpha',0.98, ...
    'EdgeAlpha',0.42);

end

function limits = finite_color_limits(values)

finite_values = values(isfinite(values));
if isempty(finite_values)
    error('full_solution contains no finite values.');
end

limits = [min(finite_values),max(finite_values)];
if limits(1) == limits(2)
    padding = max(1,abs(limits(1)))*eps*16;
    limits = limits+[-padding padding];
end

end

function files = export_all_figures(prefix,settings,varargin)

names = { ...
    'full_cube', ...
    sprintf('slice_xy_at_z_%g',settings.slice_coordinate), ...
    sprintf('slice_xz_at_y_%g',settings.slice_coordinate), ...
    sprintf('slice_yz_at_x_%g',settings.slice_coordinate), ...
    'isosurface'};
files = struct();

for index = 1:numel(names)
    png_file = sprintf('%s_%s.png',prefix,names{index});
    eps_file = sprintf('%s_%s.eps',prefix,names{index});

    exportgraphics(varargin{index},png_file,'Resolution',settings.resolution,'BackgroundColor','white', ...
        'Units','inches','Width',settings.figure_size(1),'Height',settings.figure_size(2),'Padding','figure');

    % EPS cannot encode alpha; raster export preserves transparent isosurfaces.
    exportgraphics(varargin{index},eps_file,'ContentType','image', ...
        'Resolution',settings.resolution,'BackgroundColor','white', ...
        'Units','inches','Width',settings.figure_size(1),'Height',settings.figure_size(2),'Padding','figure');
    fig_file=sprintf('%s_%s.fig',prefix,names{index});
    savefig(varargin{index},fig_file);
    files.([strrep(names{index},'.','p') '_fig'])=fig_file;
    files.([strrep(names{index},'.','p') '_png']) = png_file;
    files.([strrep(names{index},'.','p') '_eps']) = eps_file;
end

end

function [archive,variant,filename]=select_plot3d_archive(settings)
folder=char(settings.experiment);
if isempty(folder), folder='*'; end
candidates=dir(fullfile(settings.results_dir,folder,'workflow_summary.mat'));
[~,order]=sort([candidates.datenum],'descend'); candidates=candidates(order);
for k=1:numel(candidates)
    filename=fullfile(candidates(k).folder,candidates(k).name);
    saved=load(filename,'result');
    if ~isfield(saved,'result') || ~isfield(saved.result,'online') || ...
            ~isfield(saved.result,'variants'), continue; end
    archive=saved.result;
    if isempty(archive.online.runs) || any(cellfun(@isempty,archive.online.runs(:))), continue; end
    for v=1:numel(archive.variants)
        variant=archive.variants{v};
        if strcmp(variant.config.update_mode,'adaptive') && ...
                any(strcmp(archive.online.names,variant.label)), return; end
    end
end
error('santo:NoPlot3DArchive','No completed adaptive workflow found in %s (filter %s).',settings.results_dir,folder);
end

function field=reconstruct_sample(archive,variant,sample,mu,mesh,local_bases)
% Reuse the production assembly/solver and exact archived configuration.
c=variant.config; online=archive.online.config;
column=find(strcmp(archive.online.names,variant.label),1);
previous=archive.online.runs{sample,column};
fprintf('Assembling the saved %s mesh for one visualization sample...\n',mat2str(c.nelems));
[affine,~]=assemble_affine_components(c.nelems);
[A,b]=assemble_anisotropic_system(affine,mu);
if isfield(previous,'solution') && numel(previous.solution)==numel(b)
    run=previous;
else
    reference=zeros(size(b)); reference_residual=Inf; reference_flag=1;
    for attempt=1:3
        [reference,~,reference_flag]=cg_solve(A,b,online.reference_tol/10,online.reference_maxit,reference);
        reference_residual=norm(b-A*reference)/max(norm(b),eps);
        if reference_flag==0 && reference_residual<=online.reference_tol, break; end
    end
    assert(reference_flag==0 && reference_residual<=online.reference_tol, ...
        'santo:PlotReferenceFailure','Reference true residual %.6e exceeds %.6e.',reference_residual,online.reference_tol);
    cache=build_gmg_affine_cache(affine.A_components,c.nelems);
    gmg=setup_anisotropic_gmg_from_affine_cache(A,cache,mu,c);
    clear affine cache
    fine=anisotropic_fine_config(c); rank_config=correction_rank_config(c,fine);

    % Use the archived basis location, never the current workflow defaults.
    % Resolve bases beside the selected online run, even after moving the project.
    basis_dir=local_bases;
    [bases,reduced]=load_projection_bases(basis_dir,c.nelems,c.memory, ...
        c.total_aware_level,c.tau_rel,fine,rank_config);
    fprintf('Replaying AD-MSRB-FCG for sample %d only...\n',sample);
    run=solve_msrb_fcg_gmg(A,b,mu,bases,reduced,online.tol,online.maxit,c.memory,reference,gmg,fine);
end
true_residual=norm(b-A*run.solution)/max(norm(b),eps);
assert(run.flag==0 && isfinite(true_residual) && true_residual<=online.tol, ...
    'santo:PlotSolutionFailure','Replayed solution did not converge: flag=%d, true residual %.6e.',run.flag,true_residual);
full_solution=zeros(size(mesh.nodes,1),1); full_solution(mesh.free)=run.solution;
history_matches=numel(run.residual_history)==numel(previous.residual_history) && ...
    norm(run.residual_history(:)-previous.residual_history(:),inf)<1e-9;
if ~history_matches
    warning('santo:PlotReplayDifference','Replayed residual history differs from the saved run; true residual passed.');
end
field=struct('full_solution',full_solution,'mu',mu,'nelems',c.nelems, ...
    'method',variant.label,'iterations',run.iterations,'true_relative_residual',true_residual, ...
    'residual_history',run.residual_history,'archived_history_matches',history_matches);
end

function add_field_title(fig,heading,parameters,ax)
center=0.5;
if nargin==4
    % Project the highest cube corner through the orthographic camera so the
    % title follows the cube, rather than the whole canvas including colorbar.
    drawnow;
    ratio=ax.DataAspectRatio;
    target=ax.CameraTarget./ratio; camera=ax.CameraPosition./ratio;
    forward=target-camera; forward=forward/norm(forward);
    right=cross(forward,ax.CameraUpVector./ratio); right=right/norm(right);
    up=cross(right,forward);
    [x,y,z]=ndgrid(ax.XLim,ax.YLim,ax.ZLim);
    corners=[x(:),y(:),z(:)]./ratio-target;
    [~,highest]=max(corners*up');
    half_height=norm(camera-target)*tand(ax.CameraViewAngle/2);
    ax_pixels=getpixelposition(ax,true); fig_pixels=getpixelposition(fig);
    center=(ax_pixels(1)+ax_pixels(3)/2+ ...
        (corners(highest,:)*right')*ax_pixels(4)/(2*half_height))/fig_pixels(3);
end
width=2*min(center-0.02,0.98-center);
annotation(fig,'textbox',[center-width/2 0.94 width 0.045],'String',heading, ...
    'Interpreter','latex','HorizontalAlignment','center','VerticalAlignment','middle', ...
    'LineStyle','none','FontSize',15,'Margin',0);
annotation(fig,'textbox',[center-width/2 0.89 width 0.045],'String',parameters, ...
    'Interpreter','latex','HorizontalAlignment','center','VerticalAlignment','middle', ...
    'LineStyle','none','FontSize',11,'Margin',0);
end
