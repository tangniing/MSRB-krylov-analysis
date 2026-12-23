function selection = correction_rank_config(config,fine)
% Keep the internal Galerkin criterion separate from post-fine energy tests.
mode = option(config,'rank_selection','auto');
if strcmp(mode,'auto')
    if strcmp(fine.kind,'zero'), mode='internal-galerkin'; else, mode='all-training'; end
end
selection.mode = char(mode);
selection.update_mode = char(option(config,'update_mode','adaptive'));

selection.rank_evaluator = char(option(config,'rank_evaluator','incremental'));
selection.pod_metric = char(option(config,'pod_metric','euclidean'));

assert(strcmp(selection.pod_metric,'euclidean'),'isotropic diffusion workflows require Euclidean POD.');
assert(ismember(selection.update_mode,{'adaptive','fixed'}));
assert(ismember(selection.rank_evaluator,{'incremental','naive'}));
selection.tau_rel_growth = option(config,'tau_rel_growth',1);

if strcmp(selection.update_mode,'fixed'), selection.tau_rel_growth=1; end
validateattributes(selection.tau_rel_growth,{'numeric'},{'scalar','real','finite','>',0});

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
        first_level_selection = char(option(config,'first_level_selection','tau-rel'));
        assert(ismember(first_level_selection,{'tau-rel','fixed-pod'}), ...
            'first_level_selection must be tau-rel or fixed-pod.');
        validateattributes(selection.sample_count,{'numeric'},{'scalar','integer','positive','finite'});
        validateattributes(selection.eps_svd_initial,{'numeric'},{'scalar','real','positive','<',1,'finite'});
        validateattributes(selection.alpha_svd,{'numeric'},{'scalar','real','positive','<',1,'finite'});
        validateattributes(selection.active_tolerance,{'numeric'},{'scalar','real','positive','<',1,'finite'});
        assert(ismember(selection.strategy,{'representative','slowest'}), ...
            'validation_strategy must be representative or slowest.');

        selection.tag = sprintf('_eval_internal_n%d_%s_active_%.15g_svdini_%.15g_alpha_%.15g', ...
            selection.sample_count,selection.strategy,selection.active_tolerance, ...
            selection.eps_svd_initial,selection.alpha_svd);

        if strcmp(selection.update_mode,'adaptive') && strcmp(first_level_selection,'tau-rel')
            selection.tag = [selection.tag '_alllevels'];
            selection.version = ['all-levels-' selection.criterion '-tolerance-v7'];
        else
            first_pod_default = 1e-3;

            if strcmp(selection.update_mode,'adaptive'), first_pod_default=selection.eps_svd_initial; end
            selection.first_level_pod_tolerance = option(config,'first_level_pod_tolerance',first_pod_default);
            validateattributes(selection.first_level_pod_tolerance,{'numeric'}, ...
                {'scalar','real','positive','<',1,'finite'});

            selection.tag = sprintf('%s_firstpod_%.15g', ...
                selection.tag,selection.first_level_pod_tolerance);
            if strcmp(selection.criterion,'fcg')
                selection.version = 'fixed-first-fcg-tolerance-v5';
            else
                selection.version = 'fixed-first-rom-tolerance-v6';
            end
        end

        selection.tag = [selection.tag '_criterion_' selection.criterion '_search_tolerance'];

        selection.tag = [selection.tag '_' selection.update_mode '_' selection.rank_evaluator '_' selection.pod_metric];

        if strcmp(selection.update_mode,'fixed') && isfield(config,'pod_tolerances')
            selection.pod_tolerances = config.pod_tolerances(:)';
            validateattributes(selection.pod_tolerances,{'numeric'}, ...
                {'vector','nonempty','real','finite','>',0,'<',1});
            levels = option(config,'total_aware_level',numel(selection.pod_tolerances));
            assert(numel(selection.pod_tolerances)==levels && ...
                selection.pod_tolerances(1)==selection.first_level_pod_tolerance, ...
                'Prescribe one POD tolerance per level, starting with first_level_pod_tolerance.');

            % Keep filenames short; the loader also checks the complete metadata.
            selection.tag = sprintf('_eval_internal_fixed_pods%s_%s', ...
                sprintf('_%.15g',selection.pod_tolerances),selection.pod_metric);
        end
    otherwise
        error('correction:RankSelection','Unknown rank_selection: %s',selection.mode);
end
if selection.tau_rel_growth~=1
    selection.tag = sprintf('%s_growth%g',selection.tag,selection.tau_rel_growth);
end
svd_config=isotropic_svd_config(config);
if strcmp(svd_config.method,'randomized')
    assert(strcmp(selection.mode,'internal-galerkin') && ...
        strcmp(selection.update_mode,'adaptive') && strcmp(selection.criterion,'rom') && ...
        strcmp(selection.pod_metric,'euclidean') && ~isfield(selection,'first_level_pod_tolerance'), ...
        'poi:RandomizedSVDCompatibility', ...
        'Randomized SVD requires Euclidean pure-ROM adaptive selection with tau_rel at every level.');

    % Standard metadata stays unchanged so existing bases remain loadable.
    selection.svd_config=svd_config;
    selection.tag=[selection.tag '_rs'];
end
end

function value = option(config,name,default)
if isfield(config,name), value=config.(name); else, value=default; end
end
