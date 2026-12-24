function cache = build_gmg_affine_cache(fine_components,fine_nelems)
%BUILD_GMG_AFFINE_CACHE Build parameter-independent Galerkin components.

coarse_grid_max_unknowns = 500;
cache.fine_nelems = fine_nelems(:)';
cache.level_nelems = fine_nelems(:)';
cache.P = cell(0,1);
cache.A_components = cell(1,1);
cache.A_components{1} = fine_components(:);

% Galerkin components are independent of the per-query smoother choice.
current_nelems = fine_nelems(:)';

while size(cache.A_components{end}{1},1) > coarse_grid_max_unknowns
    coarsening_factor = ones(1,3);
    for direction = 1:3
        if mod(current_nelems(direction),2) == 0
            coarsening_factor(direction) = 2;
        elseif mod(current_nelems(direction),3) == 0
            coarsening_factor(direction) = 3;
        elseif mod(current_nelems(direction),5) == 0
            coarsening_factor(direction) = 5;
        end
    end
    if all(coarsening_factor == 1)
        error(['The anisotropic diffusion grid cannot be coarsened to the GMG ' ...
            'coarse-grid size using factors 2, 3, or 5.']);
    end

    coarse_nelems = current_nelems./coarsening_factor;
    prolongation = build_anisotropic_prolongation( ...
        current_nelems,coarse_nelems);
    fine_level_components = cache.A_components{end};
    if size(prolongation,1) ~= size(fine_level_components{1},1)
        error('anisotropic diffusion GMG prolongation is inconsistent with A.');
    end

    coarse_components = cell(4,1);
    for component = 1:4
        coarse_component = prolongation' ...
            *(fine_level_components{component}*prolongation);
        coarse_components{component} = ...
            0.5*(coarse_component+coarse_component');
    end
    cache.P{end+1,1} = prolongation;
    cache.A_components{end+1,1} = coarse_components;
    cache.level_nelems(end+1,:) = coarse_nelems;
    current_nelems = coarse_nelems;
end
end
