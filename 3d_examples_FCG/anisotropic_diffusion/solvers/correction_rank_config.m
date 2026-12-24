function selection = correction_rank_config(config,fine)
% Keep the internal Galerkin criterion separate from post-fine energy tests.
mode = option(config,'rank_selection','auto');
if strcmp(mode,'auto')
    if strcmp(fine.kind,'zero'), mode='internal-galerkin'; else, mode='all-training'; end
end
selection.mode = char(mode);
selection.update_mode = char(option(config,'update_mode','adaptive'));
selection.tau_rel_growth = option(config,'tau_rel_growth',1);

if strcmp(selection.update_mode,'fixed'), selection.tau_rel_growth=1; end
validateattributes(selection.tau_rel_growth,{'numeric'},{'scalar','real','finite','>=',1});

selection.first_level_selection = char(option(config,'first_level_selection','tau-rel'));
assert(ismember(selection.first_level_selection,{'tau-rel','fixed-pod'}));

selection.rank_evaluator = char(option(config,'rank_evaluator','incremental'));
assert(ismember(selection.update_mode,{'adaptive','fixed'}));
assert(ismember(selection.rank_evaluator,{'incremental','direct','naive'}));

switch selection.mode
    case 'all-training'
        selection.version = 'cholesky-tail';
        selection.tag = '_eval_all';
    case 'internal-galerkin'
        assert(strcmp(fine.kind,'zero'), ...
            'correction:PureGalerkinRequired', ...
            'internal-galerkin rank selection requires fine_preconditioner=''zero''.');
        selection.criterion = char(option(config,'rank_criterion','rom'));
        assert(ismember(selection.criterion,{'fcg','rom'}), ...
            'rank_criterion must be fcg or rom.');
        selection.sample_count = option(config,'validation_sample_count',10);
        selection.strategy = char(option(config,'validation_strategy','representative'));

        selection.active_tolerance = option(config,'active_tolerance',1e-11);
        selection.eps_svd_initial = option(config,'eps_svd_initial',1e-2);
        selection.alpha_svd = option(config,'alpha_svd',0.1);
        selection.first_level_pod_tolerance = option(config,'first_level_pod_tolerance',1e-3);
        validateattributes(selection.sample_count,{'numeric'},{'scalar','integer','positive','finite'});
        validateattributes(selection.eps_svd_initial,{'numeric'},{'scalar','real','positive','<',1,'finite'});
        validateattributes(selection.alpha_svd,{'numeric'},{'scalar','real','positive','<',1,'finite'});
        validateattributes(selection.first_level_pod_tolerance,{'numeric'},{'scalar','real','positive','<',1,'finite'});
        validateattributes(selection.active_tolerance,{'numeric'},{'scalar','real','positive','<',1,'finite'});
        assert(ismember(selection.strategy,{'representative','slowest'}), ...
            'validation_strategy must be representative or slowest.');

        selection.tag = sprintf('_eval_internal_n%d_%s_active_%.15g_svdini_%.15g_alpha_%.15g_firstpod_%.15g', ...
            selection.sample_count,selection.strategy,selection.active_tolerance, ...
            selection.eps_svd_initial,selection.alpha_svd,selection.first_level_pod_tolerance);

        selection.tag = [selection.tag '_criterion_' selection.criterion '_search_tolerance'];
        selection.version = [selection.criterion '-level-targets-v8'];

        selection.tag = sprintf('%s_%s_%s_%s_growth%g',selection.tag, ...
            selection.update_mode,selection.rank_evaluator,selection.first_level_selection,selection.tau_rel_growth);

        if strcmp(selection.update_mode,'fixed') && isfield(config,'pod_tolerances')
            validateattributes(config.pod_tolerances,{'numeric'}, ...
                {'vector','nonempty','real','finite','>',0,'<',1});
            selection.pod_tolerances=config.pod_tolerances(:)';
            assert(numel(selection.pod_tolerances)==config.total_aware_level, ...
                'Provide exactly one POD tolerance per ROM level.');
            assert(selection.first_level_pod_tolerance==selection.pod_tolerances(1), ...
                'First-level POD tolerance must match pod_tolerances(1).');

            % A short, schedule-specific tag; full settings are verified on load.
            selection.tag=['_fixedpods' sprintf('_%.15g',selection.pod_tolerances)];
        end
    otherwise
        error('correction:RankSelection','Unknown rank_selection: %s',selection.mode);
end
if strcmp(selection.mode,'all-training')
    selection.tag=sprintf('%s_growth%g',selection.tag,selection.tau_rel_growth);
end
end

function value = option(config,name,default)
if isfield(config,name), value=config.(name); else, value=default; end
end
