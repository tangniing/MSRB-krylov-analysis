% Figure 1. Plot both pin-cell reference solutions from the saved fields.
plot_test_samples = [2 8];

plot_experiment = ''; % Empty selects the latest completed sweep-free run.

% Compact figure layout
figure_width = 4.2;       % inches
figure_height = 3.8;      % inches
title_font_size = 16;
axes_font_size = 10;
label_font_size = 11;

script_dir = fileparts(mfilename('fullpath'));
plot_previous_path = path;
addpath(fullfile(script_dir,'rom'));
plot_results_dir = gmres_results_dir(script_dir);
path(plot_previous_path);

% Use the run published by the workflow, including decimal points in its name.
if isempty(plot_experiment)
    pointer = fullfile(plot_results_dir,'latest_run.mat');
    if ~isfile(pointer)
        pointer = fullfile(plot_results_dir,'latest_epsilon_run.mat');
    end
    assert(isfile(pointer),'Run the online workflow first. No completed run in %s.',plot_results_dir);
    latest = load(pointer,'experiment_name');
    plot_experiment = latest.experiment_name;
end
plot_data_file = fullfile(plot_results_dir,'online_results',plot_experiment,'rho_gmres_plot_data.mat');
assert(isfile(plot_data_file),'Missing solution fields in %s. Rerun the online workflow.',plot_data_file);
fprintf('Reading solution fields from %s\n',plot_data_file);
plot_data = load(plot_data_file);

plot_dir = fullfile(plot_results_dir,'figures');
if ~isfolder(plot_dir), mkdir(plot_dir); end

for plot_test_sample = plot_test_samples
    validateattributes(plot_test_sample,{'numeric'},{'scalar','integer','>=',1,'<=',plot_data.N_test});

    rho_gmres_to_plot = plot_data.rho_gmres_snapshot(:,plot_test_sample);
    plot_sigma_s = plot_data.sigma_s_test(plot_test_sample);
    plot_sigma_a = plot_data.sigma_a_test(plot_test_sample);
    parameter_tag = sprintf('sample_%02d_sigma_s_%.6g_sigma_a_%.6g',...
                            plot_test_sample,plot_sigma_s,plot_sigma_a);

    [X,Y] = meshgrid(plot_data.x_center,plot_data.y_center);
    rho_plot = zeros(plot_data.Nx,plot_data.Ny);

    for j = 1:plot_data.Ny
        for i = 1:plot_data.Nx
            solution_ind = plot_data.ind_space(i,j)+1;
            rho_plot(i,j) = rho_gmres_to_plot(solution_ind);
        end
    end

    fig = figure;
    set(gcf,'Units','inches',...
            'Position',[1,1,figure_width,figure_height],...
            'PaperPositionMode','auto','Color','w');
    surf(X,Y,rho_plot');
    colorbar
    colormap('jet')
    view(2)
    shading interp
    axis tight
    axis equal
    xlabel('x','Interpreter','latex','FontSize',label_font_size);
    ylabel('y','Interpreter','latex','FontSize',label_font_size);
    xticks([-1,-0.75,-0.5,-0.25,0,0.25,0.5,0.75,1])
    yticks([-1,-0.75,-0.5,-0.25,0,0.25,0.5,0.75,1])
    xtickangle(30)
    set(gca,'FontSize',axes_font_size);
    title_handle = title(sprintf(...
        '$\\rho$: sample %d, $\\sigma_s=%.6g$, $\\sigma_a=%.6g$',...
        plot_test_sample,plot_sigma_s,plot_sigma_a),...
        'Interpreter','latex');
    set(title_handle,'FontSize',title_font_size);

    saveas(fig,fullfile(plot_dir,['figure_01_reference_' parameter_tag '.eps']),'epsc');
end
