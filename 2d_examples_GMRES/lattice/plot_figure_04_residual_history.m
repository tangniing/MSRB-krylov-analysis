% Plot relative residuals for GMRES-DSA, fixed MSRB and adaptive MSRB.
% Current completed results (2026-12-06, 121 training parameters):
% Adaptive: target [1e-3,1e-2,1e-1], ranks [9,16,19].
% Fixed: POD [1e-2,1e-2,1e-2], ranks [3,7,14].
% Read the newest completed matching results; overwrite the same PNG/EPS files.
% Baseline histories come from the selected adaptive archive.
% Initial SVD tolerance is not needed to select an adaptive run for plotting.

% Archive selection. Empty run names select the newest completed matching run.
residual_factor = 1e-3; % Level-1 residual reduction target.
residual_growth = 10; % Target multiplier between levels.
plot_training_count = 121; % Number of training parameters in both archives.
fixed_pod_tolerance = 1e-2; % Set 1e-5 to plot the saved fixed ranks [9,29,26].
nosweep_plot_run = ''; % Empty: newest completed adaptive run matching the settings above.
fixed_plot_run = ''; % Empty: newest completed fixed run with fixed_pod_tolerance.

% Method indices: SI-DSA (1), GMRES-DSA (2), fixed MSRB (3), adaptive MSRB (4).
plot_methods = [2,3,4];

% plot_methods = [1,plot_methods]; % Uncomment to include SI-DSA.

% Plot range and sample.
test_index = 10; % Sample index in the adaptive experiment; fixed parameters are matched.
max_plot_iteration = 10; % Plot iterations 0 through 18.
residual_axis_limits = [5e-14,1]; % [lower, upper] relative residual.

% Last ROM step annotation: offsets are fractions of axes width/height.
% Positive x moves right; positive y moves up.
arrow_tip_offset = [0,-0.028]; % Arrow tip relative to the last ROM node.
arrow_length = 0.035; % Upward arrow length as a fraction of axes height.
label_offset = [0,0]; % Text relative to the arrow start (centered, top aligned).

% Select by saved configuration; the adaptive archive name may still contain ini.
validateattributes(residual_factor,{'numeric'},{'scalar','real','finite','>',0,'<=',1});
validateattributes(residual_growth,{'numeric'},{'scalar','real','finite','>',0});
validateattributes(plot_training_count,{'numeric'},{'scalar','integer','positive','finite'});
validateattributes(fixed_pod_tolerance,{'numeric'},{'scalar','real','finite','>',0,'<',1});

plot_script_dir = fileparts(mfilename('fullpath'));
plot_previous_path = path;
addpath(fullfile(plot_script_dir,'rom'));
plot_results_dir = plot_script_dir;
try
    if isempty(nosweep_plot_run)
        nosweep_plot_run = select_completed_sweep_free_run(plot_results_dir,'adaptive', ...
            plot_training_count,residual_factor,residual_growth,fixed_pod_tolerance);
    end
    if isempty(fixed_plot_run)
        fixed_plot_run = select_completed_sweep_free_run(plot_results_dir,'fixed', ...
            plot_training_count,residual_factor,residual_growth,fixed_pod_tolerance);
    end
    adaptive_paths = sweep_free_plot_paths(plot_results_dir,nosweep_plot_run);
    fixed_paths = sweep_free_plot_paths(plot_results_dir,fixed_plot_run);
    fixed_config = load(fullfile(fixed_paths.offline,'config.mat'),'model_config');
    assert(isfield(fixed_config,'model_config') && ...
        isfield(fixed_config.model_config,'pod_tolerances') && ...
        ~isempty(fixed_config.model_config.pod_tolerances) && ...
        all(fixed_config.model_config.pod_tolerances==fixed_pod_tolerance), ...
        'The fixed archive must use POD tolerance %g at every level.',fixed_pod_tolerance);
catch plot_path_error
    path(plot_previous_path);
    rethrow(plot_path_error);
end
path(plot_previous_path);
fprintf('Selected adaptive experiment: %s\nSelected fixed experiment: %s\n', ...
    nosweep_plot_run,fixed_plot_run);

% Baselines come from the adaptive run, even when disabled in the fixed run.
adaptive_files = dir(fullfile(adaptive_paths.online,'online_comparison-*.mat'));
fixed_files = dir(fullfile(fixed_paths.online,'online_comparison-*.mat'));
assert(isscalar(adaptive_files), ...
    'Expected one completed online comparison archive in %s.',adaptive_paths.online);
assert(isscalar(fixed_files), ...
    'Expected one completed online comparison archive in %s.',fixed_paths.online);
adaptive_file = fullfile(adaptive_paths.online,adaptive_files.name);
fixed_file = fullfile(fixed_paths.online,fixed_files.name);
adaptive_data = load(adaptive_file,'gmres_dsa_results','gmres_results', ...
    'relative_residual_gmres_dsa','residual_history_gmres_tar', ...
    'sigma_s_test','sigma_a_test','rho_gmres_tol','tar_variant','total_aware_level_rom');
fixed_data = load(fixed_file,'gmres_results','residual_history_gmres_tar', ...
    'sigma_s_test','sigma_a_test','rho_gmres_tol','tar_variant','total_aware_level_rom');
assert(string(adaptive_data.tar_variant)=="adaptive", ...
    'The selected archive must contain an adaptive experiment: %s.',adaptive_file);
assert(ismember(string(fixed_data.tar_variant),["fixed-pod","fixed-rank"]), ...
    'Select a fixed experiment through fixed_plot_run.');
assert(~isempty(adaptive_data.gmres_dsa_results), ...
    'No GMRES-DSA baseline in %s. Select an experiment run with enable_gmres_dsa = true.', ...
    adaptive_file);
assert(adaptive_data.rho_gmres_tol==fixed_data.rho_gmres_tol, ...
    'The two experiments use different online stopping tolerances.');

% Match the parameter pair, rather than assuming row numbers are interchangeable.
validateattributes(test_index,{'numeric'}, ...
    {'scalar','integer','positive','<=',numel(adaptive_data.sigma_s_test)});
plot_parameters = [adaptive_data.sigma_s_test(test_index), ...
    adaptive_data.sigma_a_test(test_index)];
fixed_test_index = find(abs(fixed_data.sigma_s_test(:)-plot_parameters(1))<=1e-12 ...
    & abs(fixed_data.sigma_a_test(:)-plot_parameters(2))<=1e-12);
assert(isscalar(fixed_test_index), ...
    'The fixed experiment must contain exactly one matching parameter pair.');

method_labels = {'SI-DSA','GMRES-DSA','MSRB-FGMRES','AD-MSRB-FGMRES'};
histories = {[], ...
    adaptive_data.relative_residual_gmres_dsa, ...
    fixed_data.residual_history_gmres_tar,adaptive_data.residual_history_gmres_tar};
metrics = {[],adaptive_data.gmres_dsa_results, ...
    fixed_data.gmres_results,adaptive_data.gmres_results};
if ismember(1,plot_methods)
    si = load(adaptive_file,'sidsa_results','relative_residual_sidsa');
    assert(isfield(si,'sidsa_results') && ~isempty(si.sidsa_results), ...
        'No SI-DSA baseline in %s.',adaptive_file);
    histories{1} = si.relative_residual_sidsa;
    metrics{1} = si.sidsa_results;
end
sample_indices = [test_index,test_index,fixed_test_index,test_index];
iteration_counts = zeros(1,4);
residual_curves = cell(1,4);
for method_index = plot_methods
    sample_index = sample_indices(method_index);
    metric_row = find(metrics{method_index}.sample==sample_index);
    assert(isscalar(metric_row),'Missing or duplicate sample record for %s.', ...
        method_labels{method_index});
    num_iterations = metrics{method_index}.iterations(metric_row);
    validateattributes(num_iterations,{'numeric'}, ...
        {'scalar','integer','nonnegative','finite'});
    assert(size(histories{method_index},1)>=sample_index && ...
        size(histories{method_index},2)>=num_iterations+1, ...
        'Residual history dimensions do not match %s iteration counts.',method_labels{method_index});

    % Column 1 is iteration zero. Trim padding, preserving real zeros and alignment.
    iteration_counts(method_index) = num_iterations;
    residual_curves{method_index} = histories{method_index}(sample_index,1:num_iterations+1);
    validateattributes(residual_curves{method_index},{'numeric'}, ...
        {'vector','real','finite','nonnegative'});
end

fig = figure(1);
clf(fig);
ax = axes('Parent',fig);

% Match the reference palette: green, purple, blue, and vermilion.
colors = [0.13, 0.53, 0.20; 0.55,0.30,0.65; 0,0.40,0.70; 0.85,0.20,0.10];
styles = {'-x','-d','-<','-o'};
for method_index = plot_methods
    plot_iterations = min(iteration_counts(method_index),max_plot_iteration);
    semilogy(ax,0:plot_iterations,residual_curves{method_index}(1:plot_iterations+1), ...
        styles{method_index},'DisplayName',method_labels{method_index}, ...
        'LineWidth',1.8,'MarkerSize',6,'MarkerFaceColor','none','Color',colors(method_index,:));
    hold(ax,'on');
end

% Format the saved stopping tolerance as compilable LaTeX.
tolerance_exponent = floor(log10(adaptive_data.rho_gmres_tol));
tolerance_mantissa = adaptive_data.rho_gmres_tol/10^tolerance_exponent;
if abs(tolerance_mantissa-1)<1e-12
    tolerance_label = sprintf('Tolerance: $10^{%d}$',tolerance_exponent);
else
    tolerance_label = sprintf('Tolerance: $%g \\times 10^{%d}$', ...
        tolerance_mantissa,tolerance_exponent);
end

% Include the tolerance line in the legend.
x_range = [0,max_plot_iteration];
plot(ax,x_range,adaptive_data.rho_gmres_tol*[1,1],'--', ...
    'LineWidth',1,'Color','k','DisplayName',tolerance_label);

hold(ax,'off');

xlim(ax,x_range);
ylim(ax,residual_axis_limits);
xticks(ax,0:2:max_plot_iteration);

% Match the main-plot typography in plot_figure_04_bounds.
set(ax,'FontName','Helvetica','FontSize',16,'FontWeight','normal', ...
    'LineWidth',0.5,'TickLabelInterpreter','tex', ...
    'LabelFontSizeMultiplier',1.1,'TitleFontSizeMultiplier',1.1);
xlabel(ax,'Iteration, $m$','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','normal');
ylabel(ax,'Relative residual','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','normal');
title(ax,'Residual convergence of the compared methods','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','normal');

% Place a single-column legend inside the upper-right corner of the axes.
plot_legend = legend(ax,'Interpreter','latex','Location','northeast', ...
    'NumColumns',1,'Orientation','vertical', ...
    'FontName','Helvetica','FontSize',16,'FontWeight','normal', ...
    'Box','on','Color','w','EdgeColor','k');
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

% Place the label below the last ROM residual with an upward arrow.
% Array entry 1 is m = 0; use the trained level count saved with this run.
last_rom_iteration = adaptive_data.total_aware_level_rom;
last_rom_node = last_rom_iteration+1;
if last_rom_iteration>0 && last_rom_iteration<=max_plot_iteration ...
        && numel(residual_curves{4})>=last_rom_node && residual_curves{4}(last_rom_node)>0
    arrow_x_limits = xlim(ax);
    arrow_y_limits = ylim(ax);
    ylim(ax,arrow_y_limits);
    arrow_log_limits = log10(arrow_y_limits);
    target = [(last_rom_iteration-arrow_x_limits(1))/diff(arrow_x_limits), ...
        (log10(residual_curves{4}(last_rom_node))-arrow_log_limits(1))/diff(arrow_log_limits)];

    % Work in axes fractions so arrow geometry is consistent on the log scale.
    arrow_tip = target+arrow_tip_offset;
    arrow_start = arrow_tip+[0,-arrow_length];
    arrow_shaft = [arrow_start;arrow_tip];
    arrow_head = arrow_tip+[-0.007,-0.014; 0,0; 0.007,-0.014];
    hold(ax,'on');
    plot(ax,arrow_x_limits(1)+arrow_shaft(:,1)*diff(arrow_x_limits), ...
        10.^(arrow_log_limits(1)+arrow_shaft(:,2)*diff(arrow_log_limits)), ...
        'k-','LineWidth',1,'HandleVisibility','off');
    plot(ax,arrow_x_limits(1)+arrow_head(:,1)*diff(arrow_x_limits), ...
        10.^(arrow_log_limits(1)+arrow_head(:,2)*diff(arrow_log_limits)), ...
        'k-','LineWidth',1,'HandleVisibility','off');
    text(ax,arrow_start(1)+label_offset(1),arrow_start(2)+label_offset(2),'Last ROM step', ...
        'Units','normalized','HorizontalAlignment','center', ...
        'VerticalAlignment','top','Interpreter','latex', ...
        'FontName','Helvetica','FontSize',15,'FontWeight','normal','Color','k');
    hold(ax,'off');
end

% Save both diagnostic plots in the shared plot folder.
output_dir = fullfile(plot_results_dir,'plot');
if ~isfolder(output_dir), mkdir(output_dir); end
output_stem = fullfile(output_dir,sprintf('figure_04_residual_history_sample%d',test_index));
print(fig,[output_stem '.eps'],'-depsc','-r300');
exportgraphics(fig,[output_stem '.png'],'Resolution',300);
fprintf('Adaptive results: %s\nFixed results: %s\nResidual comparison: %s\n', ...
    adaptive_paths.online,fixed_paths.online,output_stem);
