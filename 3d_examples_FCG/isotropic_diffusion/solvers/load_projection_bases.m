function [U_basis,reduced_A0_basis,reduced_A1_basis,basis_files,basis_levels] = ...
        load_projection_bases( ...
        basis_dir,nfree,memory,total_aware_level,tau_rel,fine_config,rank_config,model_definition)

% Load only bases, active affine operators and validation metadata.
% Legacy archives may contain obsolete operators; they are never loaded.
if nargin < 6, fine_config = isotropic_fine_config(); end
if nargin < 8, model_definition = isotropic_model_definition(); end
if nargin < 7
    rank_config = correction_rank_config(struct('rank_selection','all-training'),fine_config);
end

if exist(basis_dir,'dir') ~= 7
    error('Basis directory does not exist: %s',basis_dir);
end

configuration_tag = sprintf( ...
    'Nw_%d_taurel_%.15g_tmemory_%g%s%s', ...
    total_aware_level,tau_rel,memory,rank_config.tag,fine_config.tag);
basis_pattern = sprintf( ...
    'basis_U_*_%s.mat',configuration_tag);

listing = dir(fullfile(basis_dir,basis_pattern));
% A shorter retraining run can leave old files with the same N_w tag.
summary_file = fullfile(basis_dir,['offline_summary_' configuration_tag '.mat']);
if isfile(summary_file) && ~isempty(whos('-file',summary_file,'completed_aware_levels'))
    saved = load(summary_file,'completed_aware_levels');
    validateattributes(saved.completed_aware_levels,{'numeric'},{'scalar','integer','nonnegative','<=',total_aware_level});
    expected = compose("basis_U_%03d_%s.mat",(1:saved.completed_aware_levels)',configuration_tag);
    [present,idx] = ismember(expected,string({listing.name}));
    assert(all(present),'poi:MissingBasis','A trained basis is missing from %s.',basis_dir);
    listing = listing(idx);
elseif isempty(listing)
    error('No basis files matching "%s" found in: %s', ...
        basis_pattern,basis_dir);
end

names = {listing.name};
[~,name_order] = sort(names);
listing = listing(name_order);

U_basis = cell(numel(listing),1);
reduced_A0_basis = cell(numel(listing),1);
reduced_A1_basis = cell(numel(listing),1);
basis_levels = zeros(numel(listing),1);
basis_files = cell(numel(listing),1);

for q = 1:numel(listing)
    filename = fullfile(listing(q).folder,listing(q).name);
    available = whos('-file',filename);
    needed = {'U_current','U','U_basis','reduced_A0','reduced_A1','model_definition', ...
        'snapshot_kind','fine_preconditioner','fine_config','rank_selection', ...
        'rank_config','rank_selection_method','aware_level'};
    fields = intersect(needed,{available.name},'stable');
    data = load(filename,fields{:});
    if ~isfield(data,'model_definition') || ~isequaln(data.model_definition,model_definition)
        error('poi:WrongBasisModel', ...
            'Basis uses a different isotropic diffusion coefficient/domain. Regenerate snapshots and retrain: %s',filename);
    end
    expected_targets = isotropic_tau_schedule(tau_rel,rank_config.tau_rel_growth,total_aware_level);
    if ~isfield(data,'aware_level') || data.aware_level<1 || data.aware_level>total_aware_level || ...
            ~isfield(data,'rank_selection') || ~isfield(data.rank_selection,'tau_rel') || ...
            abs(data.rank_selection.tau_rel-expected_targets(data.aware_level))>1e-14
        error('poi:WrongTauSchedule','Per-level tau_rel differs from the requested schedule: %s',filename);
    end
    if ~isfield(data,'snapshot_kind') || ~strcmp(data.snapshot_kind,'post-fine-error') || ...
            ~isfield(data,'fine_preconditioner') || ~strcmp(data.fine_preconditioner,fine_config.version)
        error('poi:WrongBasis','Expected a matching post-fine-error basis: %s',filename);
    end

    if ~strcmp(fine_config.kind,'identity') && ...
            (~isfield(data,'fine_config') || ~isequal(data.fine_config,fine_config))
        error('poi:WrongBasis','Fine preconditioner configuration differs in: %s',filename);
    end

    if strcmp(rank_config.mode,'internal-galerkin')
        validate_internal_rank_metadata(data,rank_config,filename);
    else
        if ~isfield(data,'rank_selection') || ...
                ~isfield(data.rank_selection,'evaluation_scope') || ...
                ~strcmp(data.rank_selection.evaluation_scope,'all-training') || ...
                ~isfield(data.rank_selection,'training_sample_count') || ...
                ~isequal(data.rank_selection.evaluation_indices, ...
                    1:data.rank_selection.training_sample_count)
            error('poi:PartialEvaluationBasis', ...
                'Expected a basis selected using all training samples: %s',filename);
        end
    end

    if isfield(data,'U_current')
        Uq = data.U_current;
    elseif isfield(data,'U')
        Uq = data.U;
    elseif isfield(data,'U_basis') && isnumeric(data.U_basis)
        Uq = data.U_basis;
    else
        error('No numeric basis variable found in: %s',filename);
    end

    if ~isnumeric(Uq) || ~ismatrix(Uq) || size(Uq,1) ~= nfree
        error(['Basis dimension mismatch in "%s": expected %d rows, ' ...
            'found %d.'],filename,nfree,size(Uq,1));
    end

    if ~isfield(data,'reduced_A0') || ~isfield(data,'reduced_A1')
        error(['Reduced affine operators are missing from "%s". ' ...
            'Rerun offline_msrb_fcg.m to regenerate the basis files.'], ...
            filename);
    end

    rank_q = size(Uq,2);
    reduced_A0q = data.reduced_A0;
    reduced_A1q = data.reduced_A1;
    expected_size = [rank_q,rank_q];
    if ~isnumeric(reduced_A0q) || ~isequal(size(reduced_A0q),expected_size)
        error(['reduced_A0 dimension mismatch in "%s": expected %s, ' ...
            'found %s.'],filename,mat2str(expected_size), ...
            mat2str(size(reduced_A0q)));
    end
    if ~isnumeric(reduced_A1q) || ~isequal(size(reduced_A1q),expected_size)
        error(['reduced_A1 dimension mismatch in "%s": expected %s, ' ...
            'found %s.'],filename,mat2str(expected_size), ...
            mat2str(size(reduced_A1q)));
    end
    U_basis{q} = Uq;
    reduced_A0_basis{q} = reduced_A0q;
    reduced_A1_basis{q} = reduced_A1q;
    basis_files{q} = filename;
    if isfield(data,'aware_level')
        basis_levels(q) = data.aware_level;
    else
        basis_levels(q) = q;
    end
end

[basis_levels,level_order] = sort(basis_levels);
if numel(unique(basis_levels)) ~= numel(basis_levels)
    error('Basis files contain duplicate aware levels.');
end
if ~isequal(basis_levels(:),(1:numel(basis_levels))')
    error(['Basis aware levels must be consecutive and start at 1; ' ...
        'found levels: %s.'],mat2str(basis_levels'));
end
U_basis = U_basis(level_order);
reduced_A0_basis = reduced_A0_basis(level_order);
reduced_A1_basis = reduced_A1_basis(level_order);
basis_files = basis_files(level_order);

end
