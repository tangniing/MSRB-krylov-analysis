% Plot one parameter's adaptive MSRB true residual and its two residual bounds.
residual_factor = 1e-3; % Level-1 residual reduction target.
residual_growth = 10; % Target multiplier between levels.
plot_training_count = 121;
test_index = 10;
nosweep_plot_run = ''; % Empty: newest completed matching adaptive run.
true_residual_file = ''; % Empty: newest matching diagnostic; otherwise a sampleN.mat path.
residual_axis_limits = [5e-14,1]; % Match plot_figure_04_residual_history's main y-axis.
inset_iteration_range = [1,3]; % Inclusive iteration range for the effectivity inset.
inset_position = [0.675,0.50,0.27,0.205]; % [left, bottom, width, height]; left is auto-aligned below.
inset_font_size = 14; % Compact typography for the inset.

validateattributes(residual_factor,{'numeric'},{'scalar','real','finite','>',0,'<=',1});
validateattributes(residual_growth,{'numeric'},{'scalar','real','finite','>',0});
validateattributes(plot_training_count,{'numeric'},{'scalar','integer','positive','finite'});

plot_script_dir = fileparts(mfilename('fullpath'));
plot_previous_path = path;
addpath(fullfile(plot_script_dir,'rom'));
plot_results_dir = plot_script_dir;
try
    if isempty(nosweep_plot_run)
        nosweep_plot_run = select_completed_sweep_free_run(plot_results_dir,'adaptive', ...
            plot_training_count,residual_factor,residual_growth);
    end
    fprintf('Selected adaptive experiment: %s\n',nosweep_plot_run);
    plot_paths = sweep_free_plot_paths(plot_results_dir,nosweep_plot_run);
catch plot_path_error
    path(plot_previous_path);
    rethrow(plot_path_error);
end
path(plot_previous_path);

% Diagnostics saved with the paper use the original experiment ID.
run_identifiers = {nosweep_plot_run};
index_file = fullfile(plot_results_dir,'paper_runs.csv');
if isfile(index_file)
    archive_index = readtable(index_file,'Delimiter',',','ReadVariableNames',true,'NumHeaderLines',0,'TextType','string');
    original = archive_index.original_id(archive_index.archive==string(nosweep_plot_run));
    if isscalar(original), run_identifiers{end+1} = char(original); end
end

% Both bounds are already aligned with the residual in this archive.
comparison_files = dir(fullfile(plot_paths.online,'online_comparison-*.mat'));
assert(isscalar(comparison_files), ...
    'Expected one completed online comparison archive in %s.',plot_paths.online);
comparison_file = fullfile(plot_paths.online,comparison_files.name);
plot_data = load(comparison_file,'bound_table','gmres_results','tar_variant', ...
    'rho_gmres_tol','sigma_s_test','sigma_a_test');
assert(string(plot_data.tar_variant)=="adaptive", ...
    'The selected archive must contain an adaptive experiment: %s.',comparison_file);
assert(~isempty(plot_data.bound_table), ...
    'No saved bounds in %s. Select an experiment run with enable_bound_diagnostics = true.', ...
    comparison_file);
validateattributes(test_index,{'numeric'},{'scalar','integer','positive','finite'});
metric_row = find(plot_data.gmres_results.sample==test_index);
assert(isscalar(metric_row),'Missing or duplicate sample record for sample %d.',test_index);
num_iterations = plot_data.gmres_results.iterations(metric_row);
validateattributes(num_iterations,{'numeric'},{'scalar','integer','positive','finite'});

sample_bounds = plot_data.bound_table(plot_data.bound_table.sample==test_index,:);
sample_bounds = sortrows(sample_bounds,'step');
assert(isequal(sample_bounds.step(:)',0:num_iterations), ...
    'Saved bounds must contain exactly one row for each recorded iteration.');

% Load the newest compatible diagnostic for this experiment and test sample.
% Search all sample groups so a run with test_indices = [2 5] is also usable.
if isempty(true_residual_file)
    true_residual_files = dir(fullfile(plot_paths.online,'true-residual', ...
        '**',sprintf('sample%d.mat',test_index)));
    [~,diagnostic_order] = sort([true_residual_files.datenum],'descend');
    true_residual_files = true_residual_files(diagnostic_order);
else
    true_residual_files = dir(true_residual_file);
    assert(isscalar(true_residual_files) && ~true_residual_files.isdir, ...
        'Expected a sampleN.mat diagnostic file: %s.',true_residual_file);
end

selected_true_residual_file = '';
level_tag = regexp(comparison_files.name,'-level-(\d+)\.mat$','tokens','once');
assert(~isempty(level_tag),'The online archive filename must specify its ROM level count.');
num_rom_levels = str2double(level_tag{1});
for diagnostic_index = 1:numel(true_residual_files)
    diagnostic_file = fullfile(true_residual_files(diagnostic_index).folder, ...
        true_residual_files(diagnostic_index).name);
    try
        candidate = load(diagnostic_file,'run_config','sample_info', ...
            'residual_table','archived_bound_table');
        candidate_residuals = sortrows(candidate.residual_table,'step');
        candidate_bounds = sortrows(candidate.archived_bound_table,'step');

        % Require the same parameters, ROM levels, stopping tolerance and trajectory.
        metadata_match = any(strcmp(candidate.run_config.experiment_name,run_identifiers)) ...
            && strcmp(candidate.run_config.method,'adaptive') ...
            && candidate.sample_info.sample==test_index ...
            && candidate.sample_info.sigma_s==plot_data.sigma_s_test(test_index) ...
            && candidate.sample_info.sigma_a==plot_data.sigma_a_test(test_index) ...
            && candidate.sample_info.iterations==num_iterations ...
            && candidate.run_config.total_aware_level==num_rom_levels ...
            && candidate.run_config.solve_tolerance==plot_data.rho_gmres_tol;
        steps_match = isequal(candidate_residuals.step,sample_bounds.step) ...
            && all(candidate_residuals.sample==test_index);
        if ~metadata_match || ~steps_match || ~isequaln(candidate_bounds,sample_bounds)
            continue;
        end
        history_scale = max(abs(sample_bounds.relative_residual),realmin);
        history_match = all(abs(candidate_residuals.computed_relative_residual ...
            -sample_bounds.relative_residual)<=1e-8*history_scale);
        true_values = candidate_residuals.true_relative_residual;
        if ~history_match || ~isreal(true_values) ...
                || any(~isfinite(true_values) | true_values<0)
            continue;
        end

        true_residual_data = candidate;
        true_residual_table = candidate_residuals;
        selected_true_residual_file = diagnostic_file;
        break;
    catch diagnostic_read_error
        warning('plotBound:DiagnosticRead','Skipping diagnostic %s: %s', ...
            diagnostic_file,diagnostic_read_error.message);
    end
end
assert(~isempty(selected_true_residual_file),'plotBound:MissingTrueResidual', ...
    ['No matching true residual for %s, sample %d. Run calculate_true_residual ' ...
     'with the same experiment settings and test_indices = %d, leaving ' ...
     'solve_tolerance and iteration_limit empty.'], ...
    nosweep_plot_run,test_index,test_index);
relative_residual = true_residual_table.true_relative_residual;
fprintf('True residual source: %s\n',selected_true_residual_file);

% Retain the archived upper bounds; the curve and effectivity denominator use b-A*x_m.

ffom_bound = sample_bounds.ffom_one_step_bound;
nosweep_bound = sample_bounds.nosweep_one_step_bound;
validateattributes(relative_residual,{'numeric'},{'vector','real','finite','nonnegative'});
validateattributes(ffom_bound(2:end),{'numeric'},{'vector','real','finite','nonnegative'});
assert(~any(isinf(nosweep_bound)),'The saved no-sweep bounds contain infinite values.');
has_nosweep_bound = sample_bounds.step>0 & isfinite(nosweep_bound);
assert(any(has_nosweep_bound), ...
    'No saved no-sweep bounds for this sample. Select an experiment with enable_nosweep_diagnostics = true.');
validateattributes(nosweep_bound(has_nosweep_bound),{'numeric'}, ...
    {'vector','real','finite','nonnegative'});

% At step m, these are residual bounds, not the dimensionless defect bounds:
% ffom_one_step_bound = epsilon_m * relative_ffom_residual(m-1).
% nosweep_one_step_bound uses the saved no-sweep defect bound in its place.
% Keep missing no-sweep steps as NaN; do not extrapolate past the ROM steps.
ffom_bound(1) = NaN;
nosweep_bound(1) = NaN;

% Use the saved iteration indices directly, including the initial residual at m = 0.
residual_iterations = sample_bounds.step;
fig = figure(2);
clf(fig);
ax = axes('Parent',fig);
residual_line = semilogy(ax,residual_iterations,relative_residual,'-o', ...
    'DisplayName','AD-MSRB-FGMRES','LineWidth',1.8,'MarkerSize',6, ...
    'MarkerFaceColor','none','Color',[0.85,0.20,0.10]);
hold(ax,'on');
nosweep_line = semilogy(ax,residual_iterations,nosweep_bound,'-.s', ...
    'DisplayName','Sweep-free evaluation','LineWidth',1.8,'MarkerSize',6, ...
    'MarkerFaceColor','none','Color',[0.65 0.42 0.05]);
ffom_line = semilogy(ax,residual_iterations,ffom_bound,'-.+', ...
    'DisplayName','Direct evaluation','LineWidth',1.8,'MarkerSize',6, ...
    'MarkerFaceColor','none','Color',[0.55,0.30,0.65]);

% Format the saved stopping tolerance as compilable LaTeX.
tolerance_exponent = floor(log10(plot_data.rho_gmres_tol));
tolerance_mantissa = plot_data.rho_gmres_tol/10^tolerance_exponent;
if abs(tolerance_mantissa-1)<1e-12
    tolerance_label = sprintf('Tolerance: $10^{%d}$',tolerance_exponent);
else
    tolerance_label = sprintf('Tolerance: $%g \\times 10^{%d}$', ...
        tolerance_mantissa,tolerance_exponent);
end

% Include the tolerance line in the legend.
x_range = [0,num_iterations];
tolerance_line = plot(ax,x_range,plot_data.rho_gmres_tol*[1,1],'--', ...
    'LineWidth',1,'Color','k','DisplayName',tolerance_label);

hold(ax,'off');

xlim(ax,x_range);
ylim(ax,residual_axis_limits);
xticks(ax,0:num_iterations);

% Match the rendered typography and legend dimensions of plot_figure_04_residual_history.
set(ax,'FontName','Helvetica','FontSize',16,'FontWeight','normal', ...
    'LineWidth',0.5,'TickLabelInterpreter','tex', ...
    'LabelFontSizeMultiplier',1.1,'TitleFontSizeMultiplier',1.1);
xlabel(ax,'Iteration, $m$','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','normal');
ylabel(ax,'Relative residual','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','normal');
title(ax,'Sharpness of the FGMRES true residual bounds','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','normal');

% Leave vertical space below the two-row legend for the effectivity inset.
plot_legend = legend(ax,[nosweep_line,ffom_line,residual_line,tolerance_line], ...
    'Interpreter','latex','Location','northeast', ...
    'NumColumns',2,'Orientation','horizontal', ...
    'FontName','Helvetica','FontSize',16,'FontWeight','normal', ...
    'Box','on','Color','w','EdgeColor','k','LineWidth',0.5);
plot_legend.ItemTokenSize = [18,18];
grid(ax,'on');
set(ax,'GridAlpha',0.15,'XGrid','on','YGrid','on', ...
    'XMinorGrid','off','YMinorGrid','off', ...
    'MinorGridLineStyle','none');
box(ax,'on');
figure_size = [7.6,5.5]; % Inches, including labels and legend.
set(fig,'Units','inches','Position',[1,1,figure_size]);
set(fig,'PaperUnits','inches','PaperPosition',[0,0,figure_size], ...
    'PaperSize',figure_size);
set(ax,'Units','normalized','Position',[0.15,0.14,0.815,0.775]);
% Keep two-decade spacing with the larger tick labels.
yticks(ax,10.^(2*ceil(log10(ax.YLim(1))/2):2:2*floor(log10(ax.YLim(2))/2)));

% Place the label to the left of the last ROM residual with a horizontal arrow.
% Array entry 1 is m = 0; use the trained level count saved with this run.
arrow_length = 0.06; % Arrow length as a fraction of the axes width.
last_rom_iteration = num_rom_levels;
last_rom_node = last_rom_iteration+1;
if last_rom_iteration>0 && numel(relative_residual)>=last_rom_node ...
        && relative_residual(last_rom_node)>0
    arrow_x_limits = xlim(ax);
    arrow_y_limits = ylim(ax);
    ylim(ax,arrow_y_limits);
    arrow_log_limits = log10(arrow_y_limits);
    target = [(last_rom_iteration-arrow_x_limits(1))/diff(arrow_x_limits), ...
        (log10(relative_residual(last_rom_node))-arrow_log_limits(1))/diff(arrow_log_limits)];

    % Work in axes fractions so arrow geometry is consistent on the log scale.
    arrow_tip = target+[-0.018,0]; % Stop at the left edge of the residual marker.
    arrow_start = arrow_tip+[-arrow_length,0];
    arrow_shaft = [arrow_start;arrow_tip];
    arrow_head = arrow_tip+[-0.014,-0.007; 0,0; -0.014,0.007];
    hold(ax,'on');
    plot(ax,arrow_x_limits(1)+arrow_shaft(:,1)*diff(arrow_x_limits), ...
        10.^(arrow_log_limits(1)+arrow_shaft(:,2)*diff(arrow_log_limits)), ...
        'k-','LineWidth',1,'HandleVisibility','off');
    plot(ax,arrow_x_limits(1)+arrow_head(:,1)*diff(arrow_x_limits), ...
        10.^(arrow_log_limits(1)+arrow_head(:,2)*diff(arrow_log_limits)), ...
        'k-','LineWidth',1,'HandleVisibility','off');
    text(ax,arrow_start(1)-0.012,target(2),'Last ROM step', ...
        'Units','normalized','HorizontalAlignment','right', ...
        'VerticalAlignment','middle','Interpreter','latex', ...
        'FontName','Helvetica','FontSize',15,'FontWeight','normal','Color','k');
    hold(ax,'off');
end

% Compare the archived FFOM bound with the same-step true residual.
% Leave zero-residual ratios undefined instead of dividing by zero.
inset_mask = residual_iterations>=inset_iteration_range(1) ...
    & residual_iterations<=inset_iteration_range(2);
inset_iterations = residual_iterations(inset_mask);
inset_residual = relative_residual(inset_mask);
inset_bound = ffom_bound(inset_mask);
ffom_effectivity = NaN(size(inset_residual));
valid_effectivity = inset_residual>0 & isfinite(inset_bound);
ffom_effectivity(valid_effectivity) = inset_bound(valid_effectivity)./inset_residual(valid_effectivity);
ffom_effectivity(~isfinite(ffom_effectivity)) = NaN;

if any(isfinite(ffom_effectivity))
    % Align the inset box's right edge with the rendered legend box.
    drawnow;
    plot_legend.Units = 'normalized';
    legend_position = plot_legend.Position;
    inset_position(1) = legend_position(1)+legend_position(3)-inset_position(3);
    inset_ax = axes('Parent',fig,'Units','normalized','Position',inset_position, ...
        'PositionConstraint','innerposition', ...
        'Color','w','Box','on','FontName','Times New Roman','FontSize',inset_font_size, ...
        'LineWidth',0.5,'TickLabelInterpreter','tex','YScale','linear');
    hold(inset_ax,'on'); % Preserve inset typography when drawing the first curve.
    plot(inset_ax,inset_iterations,ffom_effectivity, ...
        'LineStyle','-','Marker',ffom_line.Marker, ...
        'Color',[0,0.40,0.70],'LineWidth',1,'MarkerSize',3.5,'MarkerFaceColor','none');
    inset_x_limits = [inset_iterations(1)-0.15,inset_iterations(end)+0.15];
    plot(inset_ax,inset_x_limits,[1,1],'k--','LineWidth',0.6);
    hold(inset_ax,'off');

    % Include the ideal value 1 without clipping any observed effectivity.
    inset_y_values = [1;ffom_effectivity(isfinite(ffom_effectivity))];
    inset_y_limits = [min(inset_y_values),max(inset_y_values)];
    inset_y_padding = max(0.05,0.08*diff(inset_y_limits));
    xlim(inset_ax,inset_x_limits);
    ylim(inset_ax,[max(0,inset_y_limits(1)-inset_y_padding), ...
        inset_y_limits(2)+inset_y_padding]);
    xticks(inset_ax,inset_iterations);
    xlabel(inset_ax,'$m$','Interpreter','latex','FontSize',inset_font_size);
    ylabel(inset_ax,'Bound / Residual','Interpreter','latex','FontSize',inset_font_size);
    title(inset_ax,'Effectivity index (direct)','Interpreter','latex', ...
        'FontSize',inset_font_size,'FontWeight','normal');
    grid(inset_ax,'on');
    set(inset_ax,'GridAlpha',0.15,'XMinorGrid','off','YMinorGrid','off', ...
        'MinorGridLineStyle','none');
end

% Save both diagnostic plots in the shared plot folder.
output_dir = fullfile(plot_results_dir,'plot');
if ~isfolder(output_dir), mkdir(output_dir); end
output_stem = fullfile(output_dir,sprintf('figure_04_residual_bounds_sample%d',test_index));
print(fig,[output_stem '.eps'],'-depsc','-r300');
exportgraphics(fig,[output_stem '.png'],'Resolution',300);
fprintf('Adaptive results: %s\nSample %d: no-sweep bounds available at steps %s.\nBound plot: %s\n', ...
    plot_paths.online,test_index,mat2str(sample_bounds.step(has_nosweep_bound)'),output_stem);
