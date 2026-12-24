% Plot epsilon/no-sweep adaptive residuals and any saved comparison baselines.
residual_factor = 1e-2; % Adaptive level-1 residual reduction target.
residual_growth = 1; % Adaptive target multiplier between levels.
drop_converged_training = true; % Match the adaptive training retirement policy.
plot_training_count = 49; % Number of training parameters in the archive.
epsilon_evaluation_count = 10; % Match the direct run in Table 2.
adaptive_plot_run = ''; % Optional exact archive name, including legacy runs.
epsilon_plot_run = ''; % Optional exact epsilon archive name; overrides numeric filters.
baseline_plot_run = ''; % Empty: current adaptive run, then compatible saved runs.
plot_baselines = 2; % GMRES-DSA

% plot_baselines = [1, plot_baselines]; % Uncomment to include SI-DSA.
max_plot_iteration = 16; % Include the initial residual and the first 16 iterations.
test_index =2; % Sample index in the adaptive experiment.

% Last ROM step annotation, measured as fractions of the axes height.
rom_arrow_length = 0.05; % Arrow length as a fraction of axes height.
rom_arrow_y_offset = -0.01; % Shift arrow and label together; negative moves down.
rom_label_y_offset = 0.02; % Extra text shift from the arrow tail; negative moves down.

plot_script_dir = fileparts(mfilename('fullpath'));
plot_previous_path = path;
addpath(fullfile(plot_script_dir,'rom'));
plot_results_dir = plot_script_dir;
try
    adaptive_settings = struct('training_count',plot_training_count, ...
        'residual_factor',residual_factor,'residual_growth',residual_growth, ...
        'drop_converged_training',drop_converged_training,'experiment',adaptive_plot_run);
    epsilon_settings = struct('training_count',plot_training_count, ...
        'residual_factor',residual_factor,'residual_growth',residual_growth, ...
        'drop_converged_training',drop_converged_training, ...
        'evaluation_count',epsilon_evaluation_count,'experiment',epsilon_plot_run);
    [adaptive_paths,adaptive_file,adaptive_config] = ...
        select_sweep_free_plot_experiment(plot_results_dir,'adaptive',adaptive_settings);
    [epsilon_paths,epsilon_file,epsilon_config] = ...
        select_sweep_free_plot_experiment(plot_results_dir,'epsilon',epsilon_settings);
    adaptive_data = load(adaptive_file,'gmres_results','residual_history_gmres_tar', ...
        'sigma_s_test','sigma_a_test','rho_gmres_tol','tar_variant');
    validateattributes(test_index,{'numeric'}, ...
        {'scalar','integer','positive','<=',numel(adaptive_data.sigma_s_test)});
    plot_parameters = [adaptive_data.sigma_s_test(test_index), ...
        adaptive_data.sigma_a_test(test_index)];
    [baseline_histories,baseline_metrics,baseline_sample_indices,baseline_files] = ...
        load_sweep_free_plot_baselines(plot_results_dir,adaptive_file,adaptive_config, ...
            plot_parameters,adaptive_data.rho_gmres_tol,baseline_plot_run,plot_baselines);
catch plot_path_error
    path(plot_previous_path);
    rethrow(plot_path_error);
end
path(plot_previous_path);

epsilon_data = load(epsilon_file,'gmres_results','residual_history_gmres_tar', ...
    'sigma_s_test','sigma_a_test','rho_gmres_tol','tar_variant');
assert(string(adaptive_data.tar_variant)=="adaptive", ...
    'The selected archive must contain an adaptive experiment: %s.',adaptive_file);
assert(string(epsilon_data.tar_variant)=="adaptive-epsilon", ...
    'Select an epsilon workflow experiment through epsilon_plot_run.');
assert(adaptive_data.rho_gmres_tol==epsilon_data.rho_gmres_tol, ...
    'The two experiments use different online stopping tolerances.');
if isfield(adaptive_config,'discretization') && isfield(epsilon_config,'discretization')
    assert(isequaln(adaptive_config.discretization,epsilon_config.discretization), ...
        'The two experiments use different discretizations or physics.');
end

% Match the parameter pair, rather than assuming row numbers are interchangeable.
epsilon_test_index = find(abs(epsilon_data.sigma_s_test(:)-plot_parameters(1))<=1e-12 ...
    & abs(epsilon_data.sigma_a_test(:)-plot_parameters(2))<=1e-12);
assert(isscalar(epsilon_test_index), ...
    'The epsilon experiment must contain exactly one matching parameter pair.');

method_labels = {'SI-DSA','GMRES-DSA','AD-MSRB-FGMRES (direct)','AD-MSRB-FGMRES (sweep-free)'};
histories = {baseline_histories{1},baseline_histories{2}, ...
    epsilon_data.residual_history_gmres_tar,adaptive_data.residual_history_gmres_tar};
metrics = {baseline_metrics{1},baseline_metrics{2}, ...
    epsilon_data.gmres_results,adaptive_data.gmres_results};
enabled_methods = find(~cellfun(@isempty,metrics));
assert(all(ismember([3 4],enabled_methods)),'Both epsilon and no-sweep result tables are required.');
sample_indices = [baseline_sample_indices,epsilon_test_index,test_index];
iteration_counts = zeros(1,4);
residual_curves = cell(1,4);
for method_index = enabled_methods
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

% SI-DSA, GMRES-DSA, direct, and sweep-free.
colors = [0.13,0.53,0.20; 0.55,0.30,0.65; 0,0.40,0.70; 0.85,0.20,0.10];
styles = {'-x','-d','->','-o'};
method_handles = gobjects(1,4);
for method_index = enabled_methods
    plot_iterations = min(iteration_counts(method_index),max_plot_iteration);
    method_handles(method_index) = semilogy(ax,0:plot_iterations,residual_curves{method_index}(1:plot_iterations+1), ...
        styles{method_index},'DisplayName',method_labels{method_index}, ...
        'LineWidth',1.8,'MarkerSize',6,'MarkerFaceColor','none','Color',colors(method_index,:));
    hold(ax,'on');
end

% Include the tolerance line in the legend.
x_range = [0,max_plot_iteration];
tolerance_handle = plot(ax,x_range,adaptive_data.rho_gmres_tol*[1,1],'--', ...
    'LineWidth',1,'Color','k','DisplayName','Tolerance: $10^{-11}$');

hold(ax,'off');

xlim(ax,x_range);
xticks(ax,0:2:max_plot_iteration);

% Set tick sizing before the explicit title and axis-label font sizes.
set(ax,'FontSize',16);
xlabel(ax,'Iteration, $m$','Interpreter','latex','FontSize',18);
ylabel(ax,'Relative residual','Interpreter','latex','FontSize',18);
title(ax,'Residual convergence of the compared methods','Interpreter','latex','FontSize',18);

% Place the enabled methods and tolerance in the upper-right corner.
legend_order = [1,2,3,4]; % Baselines, direct, then sweep-free.
legend_order = legend_order(ismember(legend_order,enabled_methods));
plot_legend = legend(ax,[method_handles(legend_order),tolerance_handle], ...
    'Interpreter','latex','Location','northeast', ...
    'NumColumns',1,'Orientation','vertical','FontSize',16, ...
    'Box','on','Color','w','EdgeColor','k');
plot_legend.ItemTokenSize = [18,18];
grid(ax,'on');
set(ax,'GridAlpha',0.15,'XMinorGrid','off','YMinorGrid','off', ...
    'MinorGridLineStyle','none');
box(ax,'on');
figure_size = [7.6,5.5]; % Inches, including labels and legend.
set(fig,'Units','inches','Position',[1,1,figure_size]);
set(fig,'PaperUnits','inches','PaperPosition',[0,0,figure_size], ...
    'PaperSize',figure_size);
set(ax,'Units','normalized','Position',[0.15,0.14,0.815,0.775]);
% Keep two-decade spacing with the larger tick labels.
yticks(ax,10.^(2*ceil(log10(ax.YLim(1))/2):2:2*floor(log10(ax.YLim(2))/2)));

% Mark the last ROM residual with an adjustable vertical arrow and unboxed text.
% Early training termination can leave fewer than the requested ROM levels.
level_tag = regexp(adaptive_file,'-level-(\d+)\.mat$','tokens','once');
assert(~isempty(level_tag),'The archive filename must specify its ROM level count.');
last_rom_iteration = min(str2double(level_tag{1}),iteration_counts(4));
last_rom_node = last_rom_iteration+1;
if last_rom_iteration>0 && last_rom_iteration<=max_plot_iteration && ...
        numel(residual_curves{4})>=last_rom_node && residual_curves{4}(last_rom_node)>0
    arrow_x_limits = xlim(ax);
    arrow_y_limits = ylim(ax);
    arrow_log_limits = log10(arrow_y_limits);
    target_log_y = log10(residual_curves{4}(last_rom_node));

    % Keep the text below the node; extend the lower axis limit if needed.
    lower_clearance = 0.018+rom_arrow_length+0.02 ...
        -rom_arrow_y_offset-rom_label_y_offset+0.065;
    if (target_log_y-arrow_log_limits(1))/diff(arrow_log_limits)<lower_clearance
        arrow_log_limits(1) = (target_log_y-lower_clearance*arrow_log_limits(2)) ...
            /(1-lower_clearance);
    end
    ylim(ax,10.^arrow_log_limits);
    target = [(last_rom_iteration-arrow_x_limits(1))/diff(arrow_x_limits), ...
        (target_log_y-arrow_log_limits(1))/diff(arrow_log_limits)];

    % Work in axes fractions so arrow geometry is consistent on the log scale.
    label_side = -1;
    label_alignment = 'top';
    arrow_tip = target+[0,label_side*0.018+rom_arrow_y_offset];
    arrow_start = arrow_tip+[0,label_side*rom_arrow_length];
    arrow_shaft = [arrow_tip;arrow_start];
    arrow_head = arrow_tip+[-0.007,label_side*0.014; 0,0; 0.007,label_side*0.014];
    hold(ax,'on');
    plot(ax,arrow_x_limits(1)+arrow_shaft(:,1)*diff(arrow_x_limits), ...
        10.^(arrow_log_limits(1)+arrow_shaft(:,2)*diff(arrow_log_limits)), ...
        'k-','LineWidth',1,'HandleVisibility','off');
    plot(ax,arrow_x_limits(1)+arrow_head(:,1)*diff(arrow_x_limits), ...
        10.^(arrow_log_limits(1)+arrow_head(:,2)*diff(arrow_log_limits)), ...
        'k-','LineWidth',1,'HandleVisibility','off');
    text(ax,target(1)+0.02,arrow_start(2)+label_side*0.02+rom_label_y_offset,'Last ROM step', ...
        'Units','normalized','HorizontalAlignment','center', ...
        'VerticalAlignment',label_alignment,'Interpreter','latex', ...
        'FontName','Helvetica','FontSize',15,'FontWeight','normal','Color','k');
    hold(ax,'off');
end

% Save in an existing directory; plotting never creates folders.
output_dir = fullfile(plot_results_dir,'plot');
if ~isfolder(output_dir), mkdir(output_dir); end
output_stem = fullfile(output_dir,sprintf('figure_02_residual_history_sample%d',test_index));
print(fig,[output_stem '.eps'],'-depsc','-r300');
exportgraphics(fig,[output_stem '.png'],'Resolution',300);
fprintf('Sweep-free results: %s\nDirect results: %s\n',adaptive_paths.online,epsilon_paths.online);
fprintf('Matched Sweep-free sample %d to Direct sample %d; Direct evaluation count: %d.\n', ...
    test_index,epsilon_test_index,epsilon_config.evaluation_sample_count);
fprintf('Residual comparison: %s\n',output_stem);
