function test_saved_residual_bound_plot
% Integration check using archived production histories; never reruns a solver.
root=fileparts(fileparts(mfilename('fullpath')));
addpath(root);
output=tempname; mkdir(output);
cleanup=onCleanup(@() cleanup_output(output)); %#ok<NASGU>

% Test only local run data. Give temporary copies stable names for explicit selection.
fixtures=fullfile(output,'online-results');
sources={local_anisotropic_run('adaptive'),local_anisotropic_run('fixed',1e-5), ...
    local_anisotropic_run('fixed',1e-3)};
labels={'adaptive','tight','loose'};
for k=1:numel(sources)
    dest=fullfile(fixtures,labels{k});
    mkdir(dest);
    copyfile(sources{k},fullfile(dest,'workflow_summary.mat'));
end
% Change only metadata in a temporary copy to exercise smoother mismatch rejection.
loaded=load(sources{1},'result');
result=loaded.result;
result.variants{1}.config.gmg_smoother='symmetric-gauss-seidel';
mkdir(fullfile(fixtures,'different_smoother'));
save(fullfile(fixtures,'different_smoother','workflow_summary.mat'),'result','-v7.3');
other_sample=min(18,size(result.online.runs,1));

% Select tight POD by scalar tolerance and check the saved sample history.
settings=struct('visible','off','output_dir',output,'results_dir',fixtures, ...
    'adaptive_experiment','adaptive', ...
    'fixed_pod_tolerances',1e-5,'sample_index',6);
q=draw_plot(root,settings);
assert(contains(q.adaptive_file,'adaptive'));
assert(contains(q.fixed_file,'tight'));
assert(isequal(q.fixed_pod_tolerances,[1e-5 1e-5 1e-5]));
tight_stem=q.figure_stem;
assert(isequal(q.methods,{'CG','GMG-FCG','MSRB-FCG','AD-MSRB-FCG'}));
fixed=load(q.fixed_file,'result');
fixed_col=find(strcmp(fixed.result.online.names,'ROM-fixed'),1);
fixed_residual=q.residual_data.relative_residual(q.residual_data.method=="MSRB-FCG");
assert(isequal(fixed_residual,fixed.result.online.runs{settings.sample_index,fixed_col}.residual_history(:)));

% Check both energy bounds through the GMG fallback.
saved=load(q.adaptive_file,'result'); online=saved.result.online;
col=find(strcmp(online.names,'ROM-adaptive'),1);
r=online.runs{q.config.sample_index,col};
n=numel(r.residual_history)-1;
energy=r.Ainv_residual_history(:); epsilon=r.inexactness(1:n); epsilon=epsilon(:);
assert(height(q.bound_data)==n);
assert(isequal(q.bound_data.relative_energy_error,energy(2:end)));
assert(isequal(q.bound_data.one_step_energy_bound,epsilon.*energy(1:end-1)));
assert(isequal(q.bound_data.cumulative_energy_bound,energy(1)*cumprod(epsilon)));
assert(isequal(q.bound_data.is_rom_step,logical(r.rom_step_history(:))));
assert(any(~q.bound_data.is_rom_step),'Fixture must exercise GMG fallback bounds.');

% Check line order, style and exported files.
curves=findobj(q.bound_axes,'Type','line');
assert(strcmp(curves(1).LineStyle,'-.'),'Purple one-step bound must be drawn last.');
assert(norm(curves(1).Color-[.55 .30 .65])<1e-12);
assert(numel(q.figure)==2 && q.history_axes.Parent~=q.bound_axes.Parent);
assert(q.history_axes.Legend.NumColumns==1 && q.bound_axes.Legend.NumColumns==1);
assert(isequal(q.plot_stems,{[q.figure_stem '-residual'],[q.figure_stem '-energy-error']}));
for panel=1:2
    for suffix={'.png','.eps','.fig'}
        assert(isfile([q.plot_stems{panel} suffix{1}]));
    end
end
for suffix={'-bounds.csv','-residuals.csv','-data.mat'}
    assert(isfile([q.figure_stem suffix{1}]));
end
csv=readtable([q.figure_stem '-bounds.csv']);
assert(max(abs(csv.one_step_energy_bound-q.bound_data.one_step_energy_bound))<1e-12);
close(q.figure);

% A per-level tolerance vector selects the loose archive without a folder name.
settings.fixed_pod_tolerances=[1e-3 1e-3 1e-3];
q=draw_plot(root,settings);
assert(contains(q.fixed_file,'loose'));
assert(isequal(q.fixed_pod_tolerances,[1e-3 1e-3 1e-3]));
assert(~strcmp(q.figure_stem,tight_stem) && isfile([tight_stem '-residual.png']));
fixed=load(q.fixed_file,'result');
fixed_col=find(strcmp(fixed.result.online.names,'ROM-fixed'),1);
fixed_residual=q.residual_data.relative_residual(q.residual_data.method=="MSRB-FCG");
assert(isequal(fixed_residual,fixed.result.online.runs{settings.sample_index,fixed_col}.residual_history(:)));
close(q.figure);

% Missing/mixed tolerances must not silently choose a different fixed model.
settings.fixed_pod_tolerances=[1e-3 1e-4 1e-5];
try
    draw_plot(root,settings);
    error('santo:TestExpectedFailure','Expected missing fixed-tolerance results.');
catch ex
    assert(strcmp(ex.identifier,'santo:NoMatchingFixedTolerance'),'%s',ex.message);
end
settings.fixed_pod_tolerances=1e-5;

% Explicit sample/run selection and clipped residual panel still retain all bounds.
settings.adaptive_experiment='different_smoother';
settings.fixed_experiment='none';
settings.sample_index=other_sample; settings.max_iteration=2;
q=draw_plot(root,settings);
assert(q.config.sample_index==other_sample && q.history_axes.XLim(2)==2);
assert(height(q.bound_data)>2 && q.bound_axes.XLim(2)>2);
assert(contains(q.adaptive_file,settings.adaptive_experiment));
close(q.figure);

% An explicit fixed Jacobi/adaptive GS comparison must not be silently accepted.
settings.fixed_experiment='tight';
try
    draw_plot(root,settings);
    error('santo:TestExpectedFailure','Expected an incompatible-smoother error.');
catch ex
    assert(strcmp(ex.identifier,'santo:IncompatiblePlotResults'),'%s',ex.message);
    assert(contains(ex.message,'gmg_smoother'));
end
fprintf('Saved-history plotting checks passed: scalar/vector POD selection, missing tolerance rejection, distinct exports, all-step bounds and smoother mismatch.\n');
end

function output=draw_plot(root,settings)
santo_plot_overrides=settings; %#ok<NASGU>
run(fullfile(root,'plot_figure_06_residual_bounds.m'));
output=santo_plot_result;
end

function cleanup_output(output)
close all;
if isfolder(output), rmdir(output,'s'); end
end
