%PLOT_FIGURE_06_RESIDUAL_BOUNDS Saved anisotropic diffusion residual histories and energy-error bounds.
% No assembly, basis loading, training or solver replay is performed.
% Compare the latest adaptive run with a compatible fixed run.
% Empty experiment names enable automatic latest-compatible selection.
% Set fixed_experiment='none' to omit the fixed curve.
% Optional batch settings: santo_plot_overrides. Outputs: santo_plot_result.

%% Editable settings
plot_root = fileparts(mfilename('fullpath'));
plot_config = struct();
plot_config.results_dir = fullfile(anisotropic_results_dir(),'online-results');
plot_config.output_dir = fullfile(anisotropic_results_dir(),'plot');
plot_config.adaptive_experiment = ''; % Newest completed adaptive run.
plot_config.fixed_pod_tolerances = []; % Prefer loose (1e-3). Set a tolerance to require it.
plot_config.fixed_experiment = '';    % Optional folder restriction; 'none' hides MSRB.

plot_config.sample_index = 6;         % One test parameter, not an average.
plot_config.max_iteration = 30;      % Limit the residual plot only. Show every step in the energy plot.

% Each plot has its own canvas and logarithmic y limits.
% Stack both panels at 0.51 linewidth beside the 0.48-linewidth solution.
plot_config.figure_size = [748 264]/72; % Shared panel width and height in inches.
plot_config.y_bottom_padding_decades = 0.5;
plot_config.last_rom_text_offset = 0.028; % Smaller values move the label upward.
plot_config.last_rom_arrow_offsets = [0.08 0.012];
plot_config.last_rom_bottom_margin = 0.135;

plot_config.line_width = 1.8;
plot_config.marker_size = 4;
plot_config.tick_font_size = 22;
plot_config.legend_font_size = 22;
plot_config.legend_right_margin = 26; % Points from the right edge of the axes.
plot_config.annotation_font_size = 21;
plot_config.label_font_size = 25;
plot_config.visible = 'on';

if exist('santo_plot_overrides','var')
    override_names = fieldnames(santo_plot_overrides);
    for k=1:numel(override_names)
        assert(isfield(plot_config,override_names{k}),'santo:InvalidPlotOption', ...
            'Unknown plotting option: %s.',override_names{k});
        plot_config.(override_names{k}) = santo_plot_overrides.(override_names{k});
    end
end

validateattributes(plot_config.max_iteration,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(plot_config.figure_size,{'numeric'},{'vector','numel',2,'positive','finite'});
validateattributes(plot_config.y_bottom_padding_decades,{'numeric'},{'scalar','nonnegative','finite'});
validateattributes(plot_config.last_rom_text_offset,{'numeric'},{'scalar','positive','finite'});
validateattributes(plot_config.last_rom_bottom_margin,{'numeric'},{'scalar','nonnegative','finite'});
assert(plot_config.last_rom_text_offset+plot_config.last_rom_bottom_margin<1, ...
    'santo:InvalidPlotOption','ROM label offsets must reserve less than the axes height.');

%% Select completed archives by metadata, never by method column position
[adaptive_data,adaptive_file] = select_online_result(plot_config,'adaptive',[]);
if ~isempty(plot_config.fixed_pod_tolerances)
    validateattributes(plot_config.fixed_pod_tolerances,{'numeric'}, ...
        {'vector','real','finite','positive','<',1});
    assert(isscalar(plot_config.fixed_pod_tolerances) || ...
        numel(plot_config.fixed_pod_tolerances)==adaptive_data.config.total_aware_level, ...
        'santo:InvalidFixedPODTolerance','Use a scalar POD tolerance or one value per ROM level.');
end
[fixed_data,fixed_file] = select_online_result(plot_config,'fixed',adaptive_data);
validateattributes(plot_config.sample_index,{'numeric'}, ...
    {'scalar','integer','positive','<=',size(adaptive_data.test_parameters,1)});
sample_index = plot_config.sample_index;
adaptive_run = adaptive_data.runs{sample_index,adaptive_data.rom_column};
adaptive_history = adaptive_run.Ainv_residual_history(:);
validateattributes(adaptive_history,{'numeric'},{'real','finite','nonnegative','nonempty'});
completed_steps = (1:numel(adaptive_history)-1)';
assert(~isempty(completed_steps),'santo:MissingPlotDiagnostics','No completed AD-FCG steps.');
assert(isfield(adaptive_run,'inexactness') && numel(adaptive_run.inexactness)>=numel(completed_steps), ...
    'santo:MissingPlotDiagnostics','Per-step correction defects are missing from %s.',adaptive_file);
assert(numel(adaptive_run.residual_history)==numel(adaptive_history), ...
    'santo:MissingPlotDiagnostics','Residual and energy histories have inconsistent lengths.');
step_epsilon = adaptive_run.inexactness(completed_steps);
step_epsilon = step_epsilon(:);
validateattributes(step_epsilon,{'numeric'},{'real','finite','nonnegative'});
assert(isfield(adaptive_run,'rom_step_history') && ...
    numel(adaptive_run.rom_step_history)==numel(completed_steps), ...
    'santo:MissingPlotDiagnostics','The saved ROM/GMG phase history is missing.');

% Unlike energy_bounds_geometry.csv (pure-ROM diagnostics only), inexactness
% covers GMG fallback too. These are reference-solution-based energy bounds;
% they are not bounds for the Euclidean residual in the upper panel.
bound_data = table(repmat(sample_index,numel(completed_steps),1),completed_steps, ...
    adaptive_history(2:end),step_epsilon.*adaptive_history(1:end-1), ...
    adaptive_history(1)*cumprod(step_epsilon),step_epsilon, ...
    logical(adaptive_run.rom_step_history(:)), ...
    'VariableNames',{'sample','step','relative_energy_error','one_step_energy_bound', ...
    'cumulative_energy_bound','epsilon','is_rom_step'});
fprintf('Adaptive: %s\nSample %d: mu = %s\n',adaptive_file,sample_index, ...
    mat2str(adaptive_data.test_parameters(sample_index,2:end),8));
fprintf('N_w=%d; t=%d; tau_rel=%g; growth=%g; smoother=%s\n', ...
    adaptive_data.config.total_aware_level,adaptive_data.config.memory, ...
    adaptive_data.config.tau_rel,adaptive_data.config.tau_rel_growth,adaptive_data.config.gmg_smoother);

%% Relative Euclidean residuals from the selected test parameter
[found,baseline_columns] = ismember({'CG','GMG-FCG'},adaptive_data.names);
assert(all(found),'santo:MissingPlotMethods','The adaptive archive must contain CG and GMG-FCG.');
histories = {adaptive_data.runs{sample_index,baseline_columns(1)}.residual_history, ...
    adaptive_data.runs{sample_index,baseline_columns(2)}.residual_history};
method_names = {'CG','GMG-FCG'};
colors = [0.13 0.53 0.20; 0.55 0.30 0.65; 0.00 0.40 0.70; 0.85 0.20 0.10];
markers = {'x','d','>','o'};
method_colors = [1 2];
fixed_tolerances = [];
if ~isempty(fixed_data)
    histories{end+1} = fixed_data.runs{sample_index,fixed_data.rom_column}.residual_history;
    method_names{end+1} = 'MSRB-FCG';
    method_colors(end+1) = 3;
    fprintf('Fixed: %s; ranks=%s\n',fixed_file,mat2str(fixed_data.ranks));
    fixed_tolerances = saved_fixed_tolerances(fixed_data.config);
    fprintf('Fixed POD tolerances: %s; smoother=%s\n', ...
        mat2str(fixed_tolerances),fixed_data.config.gmg_smoother);
end
histories{end+1} = adaptive_run.residual_history;
method_names{end+1} = 'AD-MSRB-FCG';
method_colors(end+1) = 4;

% Equal margins in points keep both iteration axes aligned on the page.
panel_size = reshape(plot_config.figure_size,1,2) * 72;
plot_rect = [94 62 panel_size(1)-112 panel_size(2)-77]./[panel_size panel_size];
history_fig = figure('Color','white','Visible',plot_config.visible,'Units','inches', ...
    'Position',[1 1 plot_config.figure_size]);
history_ax = axes('Parent',history_fig,'Position',plot_rect);
hold(history_ax,'on');
history_handles = gobjects(numel(histories),1);
last_plotted_iteration = 0;
history_floor = adaptive_data.config.tol;
history_ceiling = adaptive_data.config.tol;
for method = 1:numel(histories)
    values = histories{method}(:);
    count = min(numel(values),plot_config.max_iteration+1);
    values = values(1:count);
    values(values<=0) = NaN; % Exact zeros cannot be displayed on a logarithmic axis.
    history_handles(method) = semilogy(history_ax,0:count-1,values, ...
        'Color',colors(method_colors(method),:),'LineStyle','-','Marker',markers{method_colors(method)}, ...
        'MarkerIndices',unique([1:max(1,ceil(count/30)):count,count]), ...
        'MarkerFaceColor','none','MarkerSize',plot_config.marker_size,'LineWidth',plot_config.line_width);
    plotted = values(isfinite(values));
    history_floor = min([history_floor; plotted]);
    history_ceiling = max([history_ceiling; plotted]);
    last_plotted_iteration = max(last_plotted_iteration,count-1);
end
xlim(history_ax,[0 max(1,last_plotted_iteration)]);
tolerance_handle = yline(history_ax,adaptive_data.config.tol,'k--', ...
    'LineWidth',0.7);

ylabel(history_ax,{'Relative residual'}, ...
    'Interpreter','latex','FontSize',plot_config.label_font_size);
xlabel(history_ax,'Iteration, $m$','Interpreter','latex','FontSize',plot_config.label_font_size);
history_legend = legend(history_ax,[history_handles;tolerance_handle], ...
    [method_names,{sprintf('Tolerance: 10^{%g}',log10(adaptive_data.config.tol))}], ...
    'NumColumns',1,'Location','northeast','Interpreter','tex', ...
    'FontSize',plot_config.legend_font_size,'Box','on');

history_legend.Units = 'normalized';

% Show the complete ROM-to-GMG trajectory and both energy bounds.
bound_fig = figure('Color','white','Visible',plot_config.visible,'Units','inches', ...
    'Position',[1.25 1.25 plot_config.figure_size]);
bound_ax = axes('Parent',bound_fig,'Position',plot_rect);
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
xlim(bound_ax,[0 max(1,bound_steps(end))]);
if bound_steps(end)<=20, xticks(bound_ax,0:bound_steps(end)); end
xlabel(bound_ax,'Iteration, $m$','Interpreter','latex','FontSize',plot_config.label_font_size);
ylabel(bound_ax,{'Relative energy-error'}, ...
    'Interpreter','latex','FontSize',plot_config.label_font_size);
bound_legend = legend(bound_ax,bound_handles,{'AD-MSRB-FCG','One-step bound','Cumulative bound'}, ...
    'NumColumns',1,'Location','northeast','FontSize',plot_config.legend_font_size,'Box','on');
bound_legend.Units = 'normalized';
history_legend.ItemTokenSize = [bound_legend.ItemTokenSize(1) 14];

last_rom_step = find(bound_data.is_rom_step,1,'last');
last_rom_value = NaN;
if ~isempty(last_rom_step), last_rom_value = adaptive_run.residual_history(last_rom_step+1); end
for ax = [history_ax,bound_ax]
    set(ax,'YScale','log','FontName','Times New Roman', ...
        'FontSize',plot_config.tick_font_size,'Box','on','LineWidth',0.8, ...
        'XGrid','on','YGrid','on','GridAlpha',0.15, ...
        'XMinorGrid','off','YMinorGrid','off','MinorGridLineStyle','none', ...
        'TickDir','in');

    ax.XLabel.FontSize = plot_config.label_font_size;
    ax.YLabel.FontSize = plot_config.label_font_size;
    ylim(ax,'padded');
    limits = ax.YLim;
    lower_log = log10(limits(1))-plot_config.y_bottom_padding_decades;
    if ax==history_ax
        % Use the space between the two slowest histories and the ROM curves.
        limits(2) = history_ceiling*10^0.35;
        lower_log = log10(history_floor)-plot_config.y_bottom_padding_decades;
    end
    if ax==history_ax && ~isempty(last_rom_step) && last_rom_step<=last_plotted_iteration && last_rom_value>0
        % Reserve enough room for the label even when the ROM node is the endpoint.
        reserved_fraction = plot_config.last_rom_text_offset+plot_config.last_rom_bottom_margin;
        lower_log = min(lower_log,(log10(history_floor)- ...
            reserved_fraction*log10(limits(2)))/(1-reserved_fraction));
    end
    ylim(ax,[10^lower_log limits(2)]);
    tick_exponents = 5*ceil(log10(ax.YLim(1))/5):5:5*floor(log10(ax.YLim(2))/5);
    yticks(ax,10.^tick_exponents);
end

% Center the long energy-error label on the page to keep both ends visible.
bound_ax.YLabel.Units = 'normalized';
bound_ax.YLabel.Position(2) = (0.5-plot_rect(2))/plot_rect(4);

% Align both legends horizontally while retaining their top margins.
drawnow;
bound_legend.Position(1) = bound_ax.Position(1) + bound_ax.Position(3) ...
    - bound_legend.Position(3) - plot_config.legend_right_margin/panel_size(1);
legend_pos = history_legend.Position;
legend_pos([1 3]) = bound_legend.Position([1 3]);
history_legend.Position = legend_pos;

% Put the label below the last ROM node, with an upward-pointing arrow.
if ~isempty(last_rom_step) && last_rom_step<=last_plotted_iteration && last_rom_value>0
    log_span = diff(log10(history_ax.YLim));
    text_y = 10^(log10(history_floor)-plot_config.last_rom_text_offset*log_span);
    rom_label = text(history_ax,last_rom_step,text_y,'Last ROM step','HorizontalAlignment','center', ...
        'VerticalAlignment','top','FontName','Times New Roman', ...
        'FontSize',plot_config.annotation_font_size,'BackgroundColor','white','Margin',1);
    drawnow;
    % Keep the annotation clear of the frame for early and final ROM steps.
    rom_label.Units = 'normalized';
    label_margin = rom_label.Extent(3)/2 + 0.015;
    rom_label.Position(1) = max(label_margin,min(1-label_margin,rom_label.Position(1)));
    ax_position = history_ax.Position;
    node_x = ax_position(1)+ax_position(3)* ...
        (last_rom_step-history_ax.XLim(1))/diff(history_ax.XLim);
    node_y = ax_position(2)+ax_position(4)* ...
        (log10(last_rom_value)-log10(history_ax.YLim(1)))/log_span;
    arrow_y = node_y-ax_position(4)*plot_config.last_rom_arrow_offsets;
    annotation(history_fig,'arrow',[node_x node_x],arrow_y, ...
        'LineWidth',1,'HeadLength',5,'HeadWidth',5,'Color','black');
end

%% Export figures and the exact data/provenance used to draw them
if ~isfolder(plot_config.output_dir), mkdir(plot_config.output_dir); end
[adaptive_folder,~] = fileparts(adaptive_file);
[~,adaptive_name] = fileparts(adaptive_folder);
fixed_tag = 'no-fixed';
if ~isempty(fixed_tolerances)
    tag_tolerances = fixed_tolerances;
    if all(tag_tolerances==tag_tolerances(1)), tag_tolerances=tag_tolerances(1); end
    fixed_tag = ['fixedpod-' strjoin(arrayfun(@(v) sprintf('%.15g',v), ...
        tag_tolerances,'UniformOutput',false),'-')];
end
figure_stem = fullfile(plot_config.output_dir,sprintf( ...
    'figure_06_%s_%s_sample%d',erase(adaptive_name,'figure_06_'),fixed_tag,sample_index));

plot_figures = [history_fig bound_fig];
plot_stems = {[figure_stem '-residual'],[figure_stem '-energy-error']};
for plot_index = 1:2
    output_stem = plot_stems{plot_index};
    exportgraphics(plot_figures(plot_index),[output_stem '.eps'],'ContentType','vector', ...
        'BackgroundColor','white','Padding','figure');
    exportgraphics(plot_figures(plot_index),[output_stem '.png'],'Resolution',300, ...
        'BackgroundColor','white','Padding','figure');
    savefig(plot_figures(plot_index),[output_stem '.fig']);
    fprintf('Saved %s.eps and %s.png\n',output_stem,output_stem);
end

writetable(bound_data,[figure_stem '-bounds.csv']);
residual_tables = cell(numel(histories),1);
for method = 1:numel(histories)
    values = histories{method}(:);
    residual_tables{method} = table(repmat(sample_index,numel(values),1), ...
        repmat(string(method_names{method}),numel(values),1),(0:numel(values)-1)',values, ...
        'VariableNames',{'sample','method','iteration','relative_residual'});
end
residual_data = vertcat(residual_tables{:});
writetable(residual_data,[figure_stem '-residuals.csv']);
santo_plot_result = struct('figure',plot_figures,'plot_stems',{plot_stems}, ...
    'history_axes',history_ax,'bound_axes',bound_ax, ...
    'config',plot_config,'adaptive_file',adaptive_file,'fixed_file',fixed_file, ...
    'fixed_pod_tolerances',fixed_tolerances, ...
    'sample_parameters',adaptive_data.test_parameters(sample_index,:), ...
    'methods',{method_names},'bound_data',bound_data,'residual_data',residual_data, ...
    'last_rom_step',last_rom_step,'figure_stem',figure_stem);
plot_metadata = rmfield(santo_plot_result,{'figure','history_axes','bound_axes'});
save([figure_stem '-data.mat'],'plot_metadata');
fprintf('Saved anisotropic diffusion figures, data and provenance: %s.*\n',figure_stem);

function [data,filename] = select_online_result(settings,mode,reference)
% A summary is usable only after its complete online stage was saved.
data=[]; filename='';
requested=char(settings.([mode '_experiment']));
if strcmp(mode,'fixed') && strcmpi(requested,'none'), return; end
folder='*';
if ~isempty(requested), folder=requested; end
candidates=dir(fullfile(settings.results_dir,folder,'workflow_summary.mat'));
[~,order]=sort([candidates.datenum],'descend'); candidates=candidates(order);
mismatch='';
for k=1:numel(candidates)
    path=fullfile(candidates(k).folder,candidates(k).name);
    loaded=load(path,'result');
    if ~isfield(loaded,'result') || ~isfield(loaded.result,'online') || ...
            ~isfield(loaded.result,'variants'), continue; end
    online=loaded.result.online;
    if ~all(isfield(online,{'runs','names','test_parameters'})) || ...
            isempty(online.runs) || any(cellfun(@isempty,online.runs(:))), continue; end
    for v=1:numel(loaded.result.variants)
        variant=loaded.result.variants{v}; c=variant.config;

        if ~isfield(c,'update_mode') || ~strcmp(c.update_mode,mode), continue; end
        column=find(strcmp(online.names,variant.label),1);
        if isempty(column), continue; end
        candidate=struct('config',c,'test_parameters',online.test_parameters, ...
            'runs',{online.runs},'names',{online.names},'rom_column',column,'ranks',variant.ranks);
        if size(candidate.runs,1)~=c.ntest || size(candidate.test_parameters,1)~=c.ntest, continue; end
        if ~isempty(reference)
            if ~isempty(settings.fixed_pod_tolerances)
                wanted=settings.fixed_pod_tolerances(:);
                if isscalar(wanted), wanted=repmat(wanted,reference.config.total_aware_level,1); end
                actual=saved_fixed_tolerances(c);
                if ~isequal(actual(:),wanted), continue; end
            end
            mismatch=configuration_mismatch(candidate,reference);
            if ~isempty(mismatch), continue; end
        end
        % Keep the newest compatible model if the paper's loose run is absent.
        if strcmp(mode,'fixed') && isempty(requested) && isempty(settings.fixed_pod_tolerances) ...
                && ~all(saved_fixed_tolerances(c)==1e-3)
            if isempty(data), data=candidate; filename=path; end
            continue;
        end
        data=candidate; filename=path; return;
    end
end
if ~isempty(data)
    fprintf('Using available fixed run with POD tolerances %s.\n',mat2str(saved_fixed_tolerances(data.config)));
    return;
end
if strcmp(mode,'fixed') && isempty(requested) && isempty(settings.fixed_pod_tolerances)
    warning('santo:NoCompatibleFixedPlotResult', ...
        ['No compatible fixed-POD archive found; plotting CG, GMG-FCG and AD-MSRB-FCG only. ' ...
         'Fixed/adaptive mesh, online protocol, smoother and test parameters must match.']);
    return;
end
if ~isempty(mismatch)
    error('santo:IncompatiblePlotResults','The requested fixed archive is incompatible: %s.',mismatch);
end
if strcmp(mode,'fixed') && ~isempty(settings.fixed_pod_tolerances)
    error('santo:NoMatchingFixedTolerance', ...
        ['No completed compatible fixed result has POD tolerances %s in %s ' ...
         '(folder filter: "%s"). No other tolerance was substituted.'], ...
        mat2str(settings.fixed_pod_tolerances),settings.results_dir,requested);
end
error('santo:NoMatchingPlotResults','No completed %s archive matches "%s" in %s.', ...
    mode,requested,settings.results_dir);
end

function tolerances = saved_fixed_tolerances(config)
if isfield(config,'pod_tolerances')
    tolerances=config.pod_tolerances(:)';
else
    tolerances=config.first_level_pod_tolerance;
end
if isscalar(tolerances), tolerances=repmat(tolerances,1,config.total_aware_level); end
end

function mismatch = configuration_mismatch(candidate,reference)
fields={'nelems','memory','baseline_memory','total_aware_level','tol','maxit', ...
    'reference_tol','reference_maxit','fine_preconditioner','gmg_smoother'};
if strcmp(reference.config.gmg_smoother,'weighted-jacobi')
    fields{end+1}='gmg_jacobi_weight';
end
mismatch='';
for k=1:numel(fields)
    name=fields{k};
    if ~isfield(candidate.config,name) || ~isfield(reference.config,name) || ...
            ~isequaln(candidate.config.(name),reference.config.(name))
        mismatch=name; return;
    end
end
if ~isequaln(candidate.test_parameters,reference.test_parameters)
    mismatch='test_parameters';
end
end
