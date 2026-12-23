%PLOT_FIGURE_05_RESIDUAL_BOUNDS Compare energy histories and ROM energy bounds.
% Empty experiment names select the latest completed compare run for the current
% model. All four histories come from its shared workflow summary.
% Set result_source='independent' to compare legacy single-policy archives.

plot_root = fileparts(mfilename('fullpath'));
plot_config = struct();
plot_config.results_dir = fullfile(isotropic_results_dir(),'online_results');
plot_config.output_dir = fullfile(isotropic_results_dir(),'figures');
plot_config.result_source = 'compare'; % 'compare' or 'independent'.
plot_config.adaptive_experiment = ''; % Optional archive folder name.
plot_config.fixed_experiment = '';    % Optional archive folder name.
addpath(fullfile(plot_root,'materials'));
plot_config.model_definition = isotropic_model_definition();
plot_config.fixed_pod_tolerances = []; % Use saved tolerances; optional scalar/vector filter.

plot_config.sample_index = 18; % 1-based index into the test parameter set for this model.
plot_config.max_iteration = 20; % Maximum iteration displayed in the residual history panel.

% Set the canvas size for the complete two-panel figure.
% Figure dimensions are in inches; line widths are in points.
plot_config.figure_size = [6.8 6.3]; % [width height]; reduce height for shorter vertical axes.
plot_config.y_bottom_padding_decades = 0.5; % Extra space below the plotted curves.
plot_config.last_rom_text_offset = 0.13; % Downward offset as a fraction of axes height.
plot_config.last_rom_arrow_offsets = [0.105 0.012]; % Tail/head distances below the node; increase tail for a longer arrow.
plot_config.last_rom_bottom_margin = 0.09; % Space below the text anchor, as a fraction of axes height.

plot_config.line_width = 1.8;
plot_config.marker_size = 4;
plot_config.tick_font_size = 10;
plot_config.legend_font_size = 10;
plot_config.label_font_size = 12;
plot_config.title_font_size = 12;
plot_config.visible = 'on';

if exist('poi_plot_overrides','var')
    override_names = fieldnames(poi_plot_overrides);
    for k=1:numel(override_names)
        plot_config.(override_names{k}) = poi_plot_overrides.(override_names{k});
    end
end

% Locate the requested experiments and reject incompatible comparisons.
switch plot_config.result_source
    case 'compare'
        [adaptive_data,adaptive_file,fixed_data,fixed_file] = select_comparison_result(plot_config);
    case 'independent'
        [adaptive_data,adaptive_file] = select_online_result(plot_config,'adaptive',[]);
        [fixed_data,fixed_file] = select_online_result(plot_config,'fixed',adaptive_data);
    otherwise
        error('poi:InvalidPlotSource','result_source must be compare or independent.');
end
comparison_fields = paired_fields();
for field_index = 1:numel(comparison_fields)
    field_name = comparison_fields{field_index};
    assert(isequal(adaptive_data.config.(field_name),fixed_data.config.(field_name)), ...
        'Incompatible %s in the selected adaptive and fixed experiments.',field_name);
end
assert(isequal(adaptive_data.test_parameters,fixed_data.test_parameters), ...
    'The selected experiments must use the same paired test parameters.');
validateattributes(plot_config.sample_index,{'numeric'}, ...
    {'scalar','integer','positive','<=',size(adaptive_data.test_parameters,1)});

validateattributes(plot_config.max_iteration,{'numeric'},{'scalar','integer','positive','finite'});
sample_index = plot_config.sample_index;
adaptive_run = adaptive_data.runs{sample_index,1};
adaptive_history = adaptive_run.Ainv_residual_history(:);
completed_steps = (1:numel(adaptive_history)-1)';
assert(~isempty(completed_steps),'This sample contains no completed FCG updates.');
assert(isfield(adaptive_run,'inexactness') && numel(adaptive_run.inexactness)>=numel(completed_steps), ...
    'Per-step correction defects are missing from this archive. Rerun its online stage.');

% Older energy_bounds tables contain only ROM steps, but inexactness also
% stores the GMG steps. Reconstruct both bounds without rerunning the solver.
step_epsilon = adaptive_run.inexactness(completed_steps);
step_epsilon = step_epsilon(:);
validateattributes(step_epsilon,{'numeric'},{'real','finite','nonnegative'});
bound_data = table(repmat(sample_index,numel(completed_steps),1),completed_steps, ...
    adaptive_history(2:end),step_epsilon.*adaptive_history(1:end-1), ...
    adaptive_history(1)*cumprod(step_epsilon),step_epsilon, ...
    'VariableNames',{'sample','step','relative_energy_error','one_step_energy_bound', ...
    'cumulative_energy_bound','epsilon'});
if isfield(adaptive_run,'rom_step_history')
    bound_data.is_rom_step = adaptive_run.rom_step_history(:);
else
    % Legacy pure-ROM runs identify their ROM steps through geometry records.
    bound_data.is_rom_step = ~cellfun(@isempty,adaptive_run.fcg_diagnostics(:));
end
fprintf('Adaptive: %s\nFixed: %s\nSample %d: mu = (%.8g, %.8g)\n', ...
    adaptive_file,fixed_file,sample_index,adaptive_data.test_parameters(sample_index,2:3));
fixed_tolerances = fixed_data.config.first_level_pod_tolerance;
if isfield(fixed_data.config,'pod_tolerances'), fixed_tolerances=fixed_data.config.pod_tolerances; end
fprintf('Aware levels: %d; memory: %d; fixed POD tolerances: %s\n', ...
    adaptive_data.config.offline_total_aware_level,adaptive_data.config.memory, ...
    mat2str(fixed_tolerances));

% Upper panel uses the solver's relative 2-norm residual and stopping tolerance.
% Energy histories remain in the lower panel, where the energy bounds apply.
histories = {adaptive_data.runs{sample_index,3}.residual_history, ...
    adaptive_data.runs{sample_index,2}.residual_history, ...
    fixed_data.runs{sample_index,1}.residual_history,adaptive_run.residual_history};
method_names = {'CG','GMG-FCG','MSRB-FCG','AD-MSRB-FCG'};

% Match the GMRES history markers and palette for the corresponding methods.
colors = [0.13 0.53 0.20; 0.55 0.30 0.65; 0.00 0.40 0.70; 0.85 0.20 0.10];
markers = {'x','d','>','o'};

fig = figure('Color','white','Visible',plot_config.visible,'Units','inches', ...
    'Position',[1 1 plot_config.figure_size]);
set(fig,'PaperUnits','inches','PaperPosition',[0 0 plot_config.figure_size], ...
    'PaperSize',plot_config.figure_size);

% Enlarge both panels and keep a compact gap; only the lower panel has an x-label.
history_ax = axes('Parent',fig,'Position',[0.16 0.575 0.81 0.34]);
hold(history_ax,'on');
history_handles = gobjects(4,1);
last_plotted_iteration = 0;
for method = 1:4
    values = histories{method}(:);
    count = min(numel(values),plot_config.max_iteration+1);
    values = values(1:count);
    values(values<=0) = NaN; % Exact zeros cannot be displayed on a logarithmic axis.
    history_handles(method) = semilogy(history_ax,0:count-1,values, ...
        'Color',colors(method,:),'LineStyle','-','Marker',markers{method}, ...
        'MarkerFaceColor','none','MarkerSize',plot_config.marker_size,'LineWidth',plot_config.line_width);
    last_plotted_iteration = max(last_plotted_iteration,count-1);
end
xlim(history_ax,[0 max(1,last_plotted_iteration)]);
tolerance_handle = yline(history_ax,adaptive_data.config.tol,'k--', ...
    'LineWidth',0.7);

ylabel(history_ax,{'Relative residual'}, ...
    'Interpreter','latex','FontSize',plot_config.label_font_size);
title(history_ax,'Residual convergence','FontWeight','normal','FontSize',plot_config.title_font_size);
legend(history_ax,[history_handles;tolerance_handle], ...
    [method_names,{sprintf('Tolerance: 10^{%g}',log10(adaptive_data.config.tol))}], ...
    'Location','northeast','Interpreter','tex', ...
    'FontSize',plot_config.legend_font_size,'Box','on');

% Lower panel: the complete ROM-to-GMG trajectory and both energy bounds.
bound_ax = axes('Parent',fig,'Position',[0.16 0.13 0.81 0.34]);
hold(bound_ax,'on');
bound_steps = [0;bound_data.step];
bound_values = [adaptive_history(1)*ones(1,3); ...
    bound_data.relative_energy_error,bound_data.one_step_energy_bound,bound_data.cumulative_energy_bound];
bound_colors = [colors(4,:);colors(2,:);0.65 0.42 0.05];

% Use the GMRES bound styles: residual circle, purple plus and gold square.
bound_markers = {'o','+','s'};
bound_styles = {'-','-.','--'};
bound_handles = gobjects(3,1);

% Draw the purple one-step bound last while preserving the legend order.
for curve = [1 3 2]
    values = bound_values(:,curve);
    values(values<=0) = NaN;
    bound_handles(curve) = semilogy(bound_ax,bound_steps,values, ...
        'Color',bound_colors(curve,:),'LineStyle',bound_styles{curve}, ...
        'Marker',bound_markers{curve},'MarkerFaceColor','none', ...
        'MarkerSize',plot_config.marker_size,'LineWidth',plot_config.line_width);
end
xlim(bound_ax,[0 bound_steps(end)]);
if bound_steps(end)<=20, xticks(bound_ax,0:bound_steps(end)); end
xlabel(bound_ax,'Iteration, $m$','Interpreter','latex','FontSize',plot_config.label_font_size);
ylabel(bound_ax,{'Relative energy-error'}, ...
    'Interpreter','latex','FontSize',plot_config.label_font_size);
title(bound_ax,'Energy-error bounds','FontWeight','normal','FontSize',plot_config.title_font_size);
legend(bound_ax,bound_handles,{'AD-MSRB-FCG','One-step bound','Cumulative bound'}, ...
    'Location','northeast','FontSize',plot_config.legend_font_size,'Box','on');

last_rom_step = find(bound_data.is_rom_step,1,'last');
last_rom_value = adaptive_run.residual_history(last_rom_step+1);
for ax = [history_ax,bound_ax]
    set(ax,'YScale','log','FontName','Times New Roman', ...
        'FontSize',plot_config.tick_font_size,'Box','on','LineWidth',0.8, ...
        'XGrid','on','YGrid','on','GridAlpha',0.15, ...
        'XMinorGrid','off','YMinorGrid','off','MinorGridLineStyle','none', ...
        'TickDir','in');

    % Axes font updates can also reset title and label sizes in MATLAB.
    ax.Title.FontSize = plot_config.title_font_size;
    ax.XLabel.FontSize = plot_config.label_font_size;
    ax.YLabel.FontSize = plot_config.label_font_size;
    ylim(ax,'padded');
    limits = ax.YLim;
    lower_log = log10(limits(1))-plot_config.y_bottom_padding_decades;
    if ax==history_ax && ~isempty(last_rom_step) && last_rom_value>0
        % Reserve enough room for the label even when the ROM node is the endpoint.
        reserved_fraction = plot_config.last_rom_text_offset+plot_config.last_rom_bottom_margin;
        lower_log = min(lower_log,(log10(last_rom_value)- ...
            reserved_fraction*log10(limits(2)))/(1-reserved_fraction));
    end
    ylim(ax,[10^lower_log limits(2)]);

    % Space major ticks by five decades: 10^0, 10^-5, 10^-10, and so on.
    tick_exponents = 5*ceil(log10(ax.YLim(1))/5):5:5*floor(log10(ax.YLim(2))/5);
    yticks(ax,10.^tick_exponents);
end

% Put the label below the last ROM node, with an upward-pointing arrow.
if ~isempty(last_rom_step) && last_rom_step<=last_plotted_iteration && last_rom_value>0
    log_span = diff(log10(history_ax.YLim));
    text_y = 10^(log10(last_rom_value)-plot_config.last_rom_text_offset*log_span);
    text(history_ax,last_rom_step,text_y,'Last ROM step','HorizontalAlignment','center', ...
        'VerticalAlignment','top','FontName','Times New Roman', ...
        'FontSize',plot_config.legend_font_size,'BackgroundColor','white','Margin',1);
    drawnow;
    ax_position = history_ax.Position;
    node_x = ax_position(1)+ax_position(3)* ...
        (last_rom_step-history_ax.XLim(1))/diff(history_ax.XLim);
    node_y = ax_position(2)+ax_position(4)* ...
        (log10(last_rom_value)-log10(history_ax.YLim(1)))/log_span;
    arrow_y = node_y-ax_position(4)*plot_config.last_rom_arrow_offsets;
    annotation(fig,'arrow',[node_x node_x],arrow_y, ...
        'LineWidth',1,'HeadLength',5,'HeadWidth',5,'Color','black');
end

% Both panels are exported together to the common plot directory.
if ~isfolder(plot_config.output_dir), mkdir(plot_config.output_dir); end
[adaptive_folder,~] = fileparts(adaptive_file);
[~,adaptive_name,adaptive_suffix] = fileparts(adaptive_folder);
adaptive_name = [adaptive_name adaptive_suffix]; % Preserve decimal points in tolerance tags.

% Omit the archive timestamp; plots of the same setting replace exports.
adaptive_name = regexprep(adaptive_name,'-\d{8}_\d{6}_\d{3}$','');
figure_stem = fullfile(plot_config.output_dir,sprintf( ...
    'figure_05_residual_and_energy_bounds_%s-sample%d',adaptive_name,sample_index));

% Preserve the full canvas so automatic cropping cannot change its aspect ratio.
exportgraphics(fig,[figure_stem '.eps'],'ContentType','vector','BackgroundColor','white', ...
    'Units','inches','Width',plot_config.figure_size(1), ...
    'Height',plot_config.figure_size(2),'Padding','figure');

exportgraphics(fig,[figure_stem '.png'],'Resolution',300,'BackgroundColor','white', ...
    'Units','inches','Width',plot_config.figure_size(1), ...
    'Height',plot_config.figure_size(2),'Padding','figure');
fprintf('Figures saved:\n%s.eps\n%s.png\n',figure_stem,figure_stem);

function [adaptive,adaptive_file,fixed,fixed_file] = select_comparison_result(settings)
% A completed shared summary contains all four methods from the same run.
folder = 'compare-adaptive-*';
if ~isempty(settings.adaptive_experiment), folder=settings.adaptive_experiment; end
candidates = dir(fullfile(settings.results_dir,folder,'workflow_summary.mat'));
[~,order] = sort([candidates.datenum],'descend');
candidates = candidates(order);
for candidate = 1:numel(candidates)
    filename = fullfile(candidates(candidate).folder,candidates(candidate).name);
    loaded = load(filename,'result');
    if ~isfield(loaded,'result') || ~isfield(loaded.result,'online') || ...
            ~isfield(loaded.result,'variants'), continue; end
    result = loaded.result;
    adaptive_config = result.variants{1}.config;
    fixed_config = result.variants{2}.config;
    if ~strcmp(adaptive_config.update_mode,'adaptive') || ...
            ~strcmp(fixed_config.update_mode,'fixed') || ...
            ~isequaln(adaptive_config.model_definition,settings.model_definition)
        continue;
    end
    [~,fixed_name,fixed_suffix] = fileparts(fixed_config.output_parent);
    fixed_name = [fixed_name fixed_suffix];
    if ~isempty(settings.fixed_experiment) && ~strcmp(settings.fixed_experiment,fixed_name)
        continue;
    end
    if ~matches_fixed_tolerances(fixed_config,settings.fixed_pod_tolerances), continue; end
    shared = result.online;
    expected_names = {'ROM-adaptive','ROM-fixed','GMG-FCG','CG'};
    [found,columns] = ismember(expected_names,shared.names);
    assert(all(found),'poi:InvalidComparisonMethods', ...
        'The shared compare summary must contain adaptive, fixed, GMG-FCG and CG.');
    adaptive = struct('config',adaptive_config,'test_parameters',shared.test_parameters, ...
        'runs',{shared.runs(:,columns([1 3 4]))});
    fixed = struct('config',fixed_config,'test_parameters',shared.test_parameters, ...
        'runs',{shared.runs(:,columns([2 3 4]))});
    adaptive_file = filename;
    fixed_file = fullfile(settings.results_dir,fixed_name,'workflow_summary.mat');
    return;
end
error('poi:NoMatchingPlotResults', ...
    ['No completed compare run matches the model, experiment names and optional ' ...
     'fixed POD tolerances in %s. Both policies must belong to the same shared run.'], ...
    settings.results_dir);
end

function matching = matches_fixed_tolerances(config,requested)
if isempty(requested), matching=true; return; end
if isscalar(requested), requested=repmat(requested,1,config.offline_total_aware_level); end
if isfield(config,'pod_tolerances')
    actual=config.pod_tolerances;
else
    actual=repmat(config.first_level_pod_tolerance,1,config.offline_total_aware_level);
end
matching=isequal(actual(:),requested(:));
end

function [data,filename] = select_online_result(settings,mode,reference)
% Select from saved metadata; paired runs must have identical online settings.
explicit_name = settings.([mode '_experiment']);
if isempty(explicit_name)
    candidates = dir(fullfile(settings.results_dir,'*','online_summary_*.mat'));
else
    candidates = dir(fullfile(settings.results_dir,explicit_name,'online_summary_*.mat'));
end
[~,order] = sort([candidates.datenum],'descend');
candidates = candidates(order);
for candidate = 1:numel(candidates)
    filename = fullfile(candidates(candidate).folder,candidates(candidate).name);
    loaded = load(filename,'online_result');
    data = loaded.online_result;

    % Infer historical defaults from the saved diagnostic/protocol identity.
    if ~isfield(data.config,'gmg_smoother')
        if isfield(data,'gmg_spd') && ~isempty(data.gmg_spd)
            data.config.gmg_smoother=char(string(data.gmg_spd.smoother(1)));
        elseif isfield(data,'timing_definition_version') && strcmp(data.timing_definition_version,'sgs-gmg-protocol-v4')
            data.config.gmg_smoother='symmetric-gauss-seidel';
        else
            data.config.gmg_smoother='weighted-jacobi';
        end
    end
    if ~isfield(data.config,'gmg_jacobi_weight'), data.config.gmg_jacobi_weight=2/3; end
    config = data.config;
    matching = strcmp(config.update_mode,mode) && ...
        isfield(config,'model_definition') && ...
        isequaln(config.model_definition,settings.model_definition);
    if ~matching, continue; end
    if strcmp(mode,'fixed')
        fields = paired_fields();
        for k=1:numel(fields)
            name=fields{k};
            matching = matching && isfield(config,name) && ...
                isfield(reference.config,name) && ...
                isequaln(config.(name),reference.config.(name));
        end
        matching = matching && isequal(data.test_parameters,reference.test_parameters);
        matching = matching && matches_fixed_tolerances(config,settings.fixed_pod_tolerances);
    end
    if matching, return; end
end
error('poi:NoMatchingPlotResults', ...
    ['No compatible %s result in %s. Fixed results must match the selected ' ...
     'adaptive model, online settings and test parameters, with the requested POD tolerance.'], ...
    mode,settings.results_dir);
end

function fields = paired_fields()
fields = {'nelems','memory','ntest','test_seed','tol','maxit', ...
    'reference_tol','reference_maxit','fine_preconditioner','pod_metric', ...
    'offline_total_aware_level','model_definition','gmg_smoother','gmg_jacobi_weight'};
end
