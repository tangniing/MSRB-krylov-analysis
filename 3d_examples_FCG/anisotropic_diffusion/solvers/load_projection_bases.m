function [bases,components,files] = load_projection_bases( ...
        basis_dir,nelems,memory,nlevels,tau_rel,fine,rank_config)

% Require the exact model, fine action, grid and rank-selection policy.
if nargin < 7
    rank_config = correction_rank_config(struct('rank_selection','all-training'),fine);
end
nfree = numel(anisotropic_free_node_indices(nelems));
tag = sprintf('Nw_%d_taurel_%.15g_tmemory_%g%s%s', ...
    nlevels,tau_rel,memory,rank_config.tag,fine.tag);
% Keep the requested N_w in the tag, even after early termination.
summary_file = fullfile(basis_dir,['offline_summary_' tag '.mat']);
if isfile(summary_file) && ~isempty(whos('-file',summary_file,'completed_aware_levels'))
    saved = load(summary_file,'completed_aware_levels');
    validateattributes(saved.completed_aware_levels,{'numeric'},{'scalar','integer','nonnegative','<=',nlevels});
    nlevels = saved.completed_aware_levels;
end
bases = cell(nlevels,1); components = cell(nlevels,1); files = cell(nlevels,1);

for level = 1:nlevels
    files{level} = fullfile(basis_dir,sprintf('basis_U_%03d_%s.mat',level,tag));
    if ~isfile(files{level})
        error('santo:MissingBasis','Run offline_msrb_fcg with matching settings: %s',files{level});
    end
    data = load(files{level});
    if ~isfield(data,'model_kind') || ~strcmp(data.model_kind,'santo-correction-v1') || ...
            ~isfield(data,'snapshot_kind') || ~strcmp(data.snapshot_kind,'post-fine-error') || ...
            ~isfield(data,'fine_config') || ~isequal(data.fine_config,fine) || ...
            ~isfield(data,'nelems') || ~isequal(data.nelems(:),nelems(:)) || ...
            ~isfield(data,'tau_rel') || data.tau_rel~=tau_rel || data.aware_level~=level
        error('santo:WrongBasis','Basis metadata does not match this run: %s',files{level});
    end
    if strcmp(rank_config.mode,'internal-galerkin')
        validate_internal_rank_metadata(data,rank_config,files{level});
    else
        if ~isfield(data,'rank_selection') || ...
                ~strcmp(data.rank_selection.evaluation_scope,'all-training') || ...
                ~isequal(data.rank_selection.evaluation_indices,1:data.rank_selection.training_sample_count)
            error('santo:PartialEvaluationBasis','Expected all-training rank selection: %s',files{level});
        end
    end

    U = data.U_current;
    assert(size(U,1)==nfree && all(isfinite(U),'all'),'Invalid anisotropic diffusion basis.');
    assert(iscell(data.reduced_A_components) && numel(data.reduced_A_components)==4, ...
        'Expected four reduced affine stiffness components.');
    for q=1:4
        G = data.reduced_A_components{q};
        assert(isequal(size(G),[size(U,2) size(U,2)]) && all(isfinite(G),'all'), ...
            'Invalid reduced operator.');
    end
    bases{level} = U; components{level} = data.reduced_A_components;
end
end
