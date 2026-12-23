function [subspace_dim,rank_threshold] = decide_svd_dim(diag_S,svd_tol)
% Select a POD rank from the directly accumulated discarded energy.
% rank_threshold is the relative tail norm at the selected rank. Tightening
% below it increases the rank. A zero tolerance requests all available modes.
    singular_value_energy = diag_S(:).^2;
    total_energy = sum(singular_value_energy);
    rank_threshold = 0;
    if total_energy == 0
        subspace_dim = 0;
        return;
    end

    subspace_dim = numel(diag_S);
    if svd_tol == 0
        return;
    end

    tail_energy = [flipud(cumsum(flipud(singular_value_energy))); 0];
    selected_rank = find(tail_energy(2:end) <= svd_tol^2*total_energy,1);
    if ~isempty(selected_rank)
        subspace_dim = selected_rank;
    end
    rank_threshold = sqrt(tail_energy(subspace_dim+1)/total_energy);
end
