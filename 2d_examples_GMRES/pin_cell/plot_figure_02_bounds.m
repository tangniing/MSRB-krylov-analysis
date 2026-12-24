% Plot one parameter's adaptive MSRB true residual and its two residual bounds.
residual_factor = 1e-2; % Adaptive level-1 residual reduction target.
residual_growth = 1; % Adaptive target multiplier between levels.
drop_converged_training = true; % Match the adaptive training retirement policy.
plot_training_count = 49; % Number of training parameters in the archive.
adaptive_plot_run = ''; % Optional exact archive name, including legacy runs.
test_index = 2; % Sample index in the adaptive experiment.
true_residual_file = ''; % Empty: newest matching diagnostic; otherwise a sampleN.mat path.
residual_y_limits = [6.219088149130586e-13,1]; % Match the original sample-2 residual history; adjust this plot only.

% Match plot_figure_02_residual_history: annotation offsets are fractions of the axes height.
rom_arrow_length = 0.05; % Arrow length as a fraction of axes height.
rom_arrow_y_offset = -0.01; % Shift arrow and label together; negative moves down.
rom_label_y_offset = 0.02; % Extra text shift from the arrow tail; negative moves down.
rom_label_x_offset = 0.02; % Match the text shift in plot_figure_02_residual_history (axes width).

% Inset position in normalized figure coordinates: [left, bottom, width, height].
inset_position = [0.675,0.50,0.27,0.205];
inset_font_size = 14;

plot_script_dir = fileparts(mfilename('fullpath'));
plot_previous_path = path;
addpath(fullfile(plot_script_dir,'rom'));
plot_results_dir = plot_script_dir;
try
    adaptive_settings = struct('training_count',plot_training_count, ...
        'residual_factor',residual_factor,'residual_growth',residual_growth, ...
        'drop_converged_training',drop_converged_training,'experiment',adaptive_plot_run);
    [plot_paths,comparison_file] = ...
        select_sweep_free_plot_experiment(plot_results_dir,'adaptive',adaptive_settings);
    nosweep_plot_run = plot_paths.experiment_name;
    plot_data = load(comparison_file,'bound_table','gmres_results','tar_variant', ...
        'rho_gmres_tol','sigma_s_test','sigma_a_test','residual_history_gmres_tar');
    plot_data.bound_table = load_matching_plot_bounds(comparison_file,plot_data);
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

% Select the sample in the archived online trajectory.
assert(string(plot_data.tar_variant)=="adaptive", ...
    'The selected archive must contain an adaptive experiment: %s.',comparison_file);
validateattributes(test_index,{'numeric'},{'scalar','integer','positive','finite'});
metric_row = find(plot_data.gmres_results.sample==test_index);
assert(isscalar(metric_row),'Missing or duplicate sample record for sample %d.',test_index);
num_iterations = plot_data.gmres_results.iterations(metric_row);
validateattributes(num_iterations,{'numeric'},{'scalar','integer','positive','finite'});

online_bounds = plot_data.bound_table;
if ~isempty(online_bounds)
    online_bounds = sortrows(online_bounds(online_bounds.sample==test_index,:),'step');
end
has_archived_pair = ~isempty(online_bounds) && ismember('nosweep_one_step_bound',online_bounds.Properties.VariableNames) ...
    && any(isfinite(online_bounds.nosweep_one_step_bound));
online_history = plot_data.residual_history_gmres_tar(test_index,1:num_iterations+1).';

% Load the newest compatible diagnostic for this experiment and test sample.
% Search all sample groups so a run with test_indices = [2 5] is also usable.
if isempty(true_residual_file)
    true_residual_files = dir(fullfile(plot_paths.online,'true-residual', ...
        'samples-*',sprintf('sample%d.mat',test_index)));
    [~,diagnostic_order] = sort([true_residual_files.datenum],'descend');
    true_residual_files = true_residual_files(diagnostic_order);
else
    true_residual_files = dir(true_residual_file);
    assert(isscalar(true_residual_files) && ~true_residual_files.isdir, ...
        'Expected a sampleN.mat diagnostic file: %s.',true_residual_file);
end

selected_true_residual_file = '';
level_tag = regexp(comparison_file,'-level-(\d+)\.mat$','tokens','once');
assert(~isempty(level_tag),'The online archive filename must specify its ROM level count.');
num_rom_levels = str2double(level_tag{1});
for diagnostic_index = 1:numel(true_residual_files)
    diagnostic_file = fullfile(true_residual_files(diagnostic_index).folder, ...
        true_residual_files(diagnostic_index).name);
    try
        candidate = load(diagnostic_file,'run_config','sample_info', ...
            'residual_table','archived_bound_table','archived_history');
        candidate_residuals = sortrows(candidate.residual_table,'step');
        if has_archived_pair
            candidate_bounds = sortrows(candidate.archived_bound_table,'step');
            if ~isequaln(candidate_bounds,online_bounds), continue; end
        else
            if ~ismember('replayed_bound_table',who('-file',diagnostic_file)), continue; end
            if ~isequaln(candidate.archived_history,online_history), continue; end
            replay = load(diagnostic_file,'replayed_bound_table');
            if isempty(replay.replayed_bound_table), continue; end
            candidate_bounds = sortrows(replay.replayed_bound_table,'step');
        end

        % Require the same parameters, ROM levels, stopping tolerance and trajectory.
        metadata_match = any(strcmp(candidate.run_config.experiment_name,run_identifiers)) ...
            && strcmp(candidate.run_config.method,'adaptive') ...
            && candidate.sample_info.sample==test_index ...
            && candidate.sample_info.sigma_s==plot_data.sigma_s_test(test_index) ...
            && candidate.sample_info.sigma_a==plot_data.sigma_a_test(test_index) ...
            && candidate.sample_info.iterations==num_iterations ...
            && candidate.run_config.total_aware_level==num_rom_levels ...
            && candidate.run_config.solve_tolerance==plot_data.rho_gmres_tol;
        steps_match = isequal(candidate_bounds.step,(0:num_iterations)') ...
            && isequal(candidate_residuals.step,candidate_bounds.step) ...
            && all(candidate_residuals.sample==test_index) && all(candidate_bounds.sample==test_index);
        if ~metadata_match || ~steps_match
            continue;
        end
        history_scale = max(abs(online_history),realmin);
        history_match = all(abs(candidate_residuals.computed_relative_residual-online_history)<=1e-8*history_scale) ...
            && all(abs(candidate_bounds.relative_residual-online_history)<=1e-8*history_scale);
        true_values = candidate_residuals.true_relative_residual;
        if ~history_match || ~isreal(true_values) ...
                || any(~isfinite(true_values) | true_values<0)
            continue;
        end

        sample_bounds = candidate_bounds;
        true_residual_table = candidate_residuals;
        selected_true_residual_file = diagnostic_file;
        break;
    catch diagnostic_read_error
        warning('plotBound:DiagnosticRead','Skipping diagnostic %s: %s', ...
            diagnostic_file,diagnostic_read_error.message);
    end
end
assert(~isempty(selected_true_residual_file),'plotBound:MissingTrueResidual', ...
    ['No matching true residual and bound pair for %s, sample %d. Run calculate_true_residual ' ...
     'with experiment_override set to this archive name and test_indices = %d, leaving ' ...
     'solve_tolerance and iteration_limit empty.'], ...
    nosweep_plot_run,test_index,test_index);
relative_residual = true_residual_table.true_relative_residual;
fprintf('True residual source: %s\n',selected_true_residual_file);

% The residual curve and effectivity denominator use the explicit b-A*x_m.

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

% Include the tolerance line in the legend.
x_range = [0,num_iterations];
tolerance_line = plot(ax,x_range,[1e-11,1e-11],'--', ...
    'LineWidth',1,'Color','k','DisplayName','Tolerance: $10^{-11}$');

hold(ax,'off');

xlim(ax,x_range);
ylim(ax,residual_y_limits);
xticks(ax,0:num_iterations);

% Match the rendered typography and legend dimensions of plot_figure_02_residual_history.
set(ax,'FontName','Helvetica','FontSize',16,'FontWeight','normal', ...
    'LineWidth',0.5,'TickLabelInterpreter','tex', ...
    'LabelFontSizeMultiplier',1.1,'TitleFontSizeMultiplier',1.1);
xlabel(ax,'Iteration, $m$','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','normal');
ylabel(ax,'Relative residual','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','normal');
title(ax,'Sharpness of the FGMRES true residual bounds','Interpreter','latex', ...
    'FontName','Helvetica','FontSize',18,'FontWeight','bold');

% Place a compact two-row legend inside the upper-right corner of the axes.
plot_legend = legend(ax,[nosweep_line,ffom_line,residual_line,tolerance_line], ...
    'Interpreter','latex','Location','northeast', ...
    'NumColumns',2,'Orientation','horizontal', ...
    'FontName','Helvetica','FontSize',16,'FontWeight','normal', ...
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

% Match the adjustable arrow and text placement in plot_figure_02_residual_history.
% Array entry 1 is m = 0; use the verified ROM level count.
last_rom_iteration = min(num_rom_levels,num_iterations);
last_rom_node = last_rom_iteration+1;
if last_rom_iteration>0 && numel(relative_residual)>=last_rom_node ...
        && relative_residual(last_rom_node)>0
    arrow_x_limits = xlim(ax);
    arrow_y_limits = ylim(ax);
    arrow_log_limits = log10(arrow_y_limits);
    target_log_y = log10(relative_residual(last_rom_node));

    % Annotation offsets never change the limits matched to the reference plot.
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
    text(ax,target(1), ...
        arrow_start(2)+label_side*0.02+rom_label_y_offset,'Last ROM step', ...
        'Units','normalized','HorizontalAlignment','center', ...
        'VerticalAlignment',label_alignment,'Interpreter','latex', ...
        'FontName','Helvetica','FontSize',15,'FontWeight','normal','Color','k');
    hold(ax,'off');
end

% Compare the FFOM-based bound with the same-step true FGMRES residual.
% Leave zero-residual ratios undefined instead of dividing by zero.
inset_mask = residual_iterations>=1 & residual_iterations<=num_iterations;
inset_iterations = residual_iterations(inset_mask);
inset_residual = relative_residual(inset_mask);
inset_bound = ffom_bound(inset_mask);
ffom_effectivity = NaN(size(inset_residual));
valid_effectivity = inset_residual>0 & isfinite(inset_bound);
ffom_effectivity(valid_effectivity) = ...
    inset_bound(valid_effectivity)./inset_residual(valid_effectivity);
ffom_effectivity(~isfinite(ffom_effectivity)) = NaN;

if any(isfinite(ffom_effectivity))
    inset_ax = axes('Parent',fig,'Units','normalized','Position',inset_position, ...
        'Color','w','Box','on','FontName','Helvetica','FontSize',inset_font_size, ...
        'LineWidth',0.5,'TickLabelInterpreter','tex','YScale','linear');
    hold(inset_ax,'on'); % Preserve inset typography when drawing the first curve.
    plot(inset_ax,inset_iterations,ffom_effectivity, ...
        'LineStyle','-','Marker',ffom_line.Marker, ...
        'Color',[0,0.40,0.70],'LineWidth',1.3,'MarkerSize',4,'MarkerFaceColor','none');
    inset_x_limits = [inset_iterations(1)-0.15,inset_iterations(end)+0.15];
    plot(inset_ax,inset_x_limits,[1,1],'k--','LineWidth',0.8);
    hold(inset_ax,'off');

    % Include the ideal value 1 without clipping any observed effectivity.
    inset_y_values = [1;ffom_effectivity(isfinite(ffom_effectivity))];
    inset_y_limits = [min(inset_y_values),max(inset_y_values)];
    inset_y_padding = max(1e-4,0.08*diff(inset_y_limits));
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

% Save in an existing directory; plotting never creates folders.
output_dir = fullfile(plot_results_dir,'plot');
if ~isfolder(output_dir), mkdir(output_dir); end
output_stem = fullfile(output_dir,sprintf('figure_02_residual_bounds_sample%d',test_index));
print(fig,[output_stem '.eps'],'-depsc','-r300');
exportgraphics(fig,[output_stem '.png'],'Resolution',300);
fprintf('Adaptive results: %s\nSample %d: no-sweep bounds available at steps %s.\nBound plot: %s\n', ...
    plot_paths.online,test_index,mat2str(sample_bounds.step(has_nosweep_bound)'),output_stem);
