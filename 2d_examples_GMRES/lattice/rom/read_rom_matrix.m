function A = read_rom_matrix(filename,training_count)
% MAT first; allow an explicit -Nx-Ny-trainN dataset selection.
global Nx Ny spatial_dof Nv
explicit_count = nargin>=2;
if ~explicit_count
    training_count = 25;
end
validateattributes(training_count,{'numeric'},{'scalar','integer','positive','finite'});
filename = char(filename);
[folder,stem,~] = fileparts(filename);
tag = sprintf('-%d-%d-train%d',Nx,Ny,training_count);
snapshot_stems = {'rho_snapshot','rhs_vec_snapshot','f_snapshot'};
dataset_index = find(strcmp(stem,snapshot_stems),1);
if explicit_count && ~isempty(dataset_index)
    % Explicit workflow selection must never fall back to another dataset.
    paths = {fullfile(folder,[stem tag '.mat'])};
else
    paths = {fullfile(folder,[stem '.mat']),fullfile(folder,[stem tag '.mat'])};
end

% The existing density and RHS inputs in the supplied data set are TXT.
if startsWith(stem,'rho_') || strcmp(stem,'rhs_vec_snapshot')
    if explicit_count && ~isempty(dataset_index)
        paths = [paths,{fullfile(folder,[stem tag '.txt'])}];
    else
        paths = [paths,{fullfile(folder,[stem '.txt']),fullfile(folder,[stem tag '.txt'])}];
    end
end

% Legacy active-dataset manifests are deliberately ignored.
found = find(cellfun(@isfile,paths),1);
assert(~isempty(found),'Missing input; checked: %s',strjoin(paths,', '));
path = paths{found};
if ~isempty(dataset_index)
    fprintf('Reading snapshot: %s\n',path);
end
if endsWith(path,'.txt')
    A = readmatrix(path);
else
    info = whos('-file',path);
    names = {info.name};
    preferred = {stem,'matrix','f_snapshot','f_correction_snapshot', ...
        'rho_snapshot','rhs_vec_snapshot','f_cor_basis'};
    chosen = '';
    for k = 1:numel(preferred)
        if any(strcmp(names,preferred{k}))
            chosen = preferred{k};
            break;
        end
    end
    if isempty(chosen)
        numeric = ismember({info.class},{'double','single'});
        assert(nnz(numeric)==1,'Ambiguous MAT variables in %s.',path);
        chosen = info(find(numeric,1)).name;
    end
    data = load(path,chosen);
    A = data.(chosen);
end
assert(isnumeric(A) && ismatrix(A) && isreal(A) && all(isfinite(A(:))), ...
    'Expected a finite real numeric matrix in %s.',path);
if explicit_count && ~isempty(dataset_index)
    assert(size(A,2)==training_count,'Snapshot column count mismatch: %s.',path);
end
if startsWith(stem,'f_')
    assert(size(A,1)==spatial_dof*Nv,'Angular row count mismatch: %s.',path);
elseif startsWith(stem,'rho_') || strcmp(stem,'rhs_vec_snapshot')
    assert(size(A,1)==spatial_dof,'Density row count mismatch: %s.',path);
end
end
