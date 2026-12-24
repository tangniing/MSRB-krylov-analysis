function P = build_full_linear_prolongation_1d( ...
        fine_elements,coarse_elements)

%BUILD_FULL_LINEAR_PROLONGATION_1D Linear interpolation including boundaries.

if mod(fine_elements,coarse_elements) ~= 0
    error('anisotropic diffusion GMG coarse grid must be nested in the fine grid.');
end

fine_nodes = fine_elements+1;
coarse_nodes = coarse_elements+1;
rows = zeros(2*fine_nodes,1);
columns = zeros(2*fine_nodes,1);
values = zeros(2*fine_nodes,1);
entry_count = 0;

for fine_node = 0:fine_elements
    coarse_coordinate = fine_node*coarse_elements/fine_elements;
    left_node = floor(coarse_coordinate);
    right_weight = coarse_coordinate-left_node;
    left_weight = 1-right_weight;
    if left_weight > 0
        entry_count = entry_count+1;
        rows(entry_count) = fine_node+1;
        columns(entry_count) = left_node+1;
        values(entry_count) = left_weight;
    end
    right_node = left_node+1;
    if right_node <= coarse_elements && right_weight > 0
        entry_count = entry_count+1;
        rows(entry_count) = fine_node+1;
        columns(entry_count) = right_node+1;
        values(entry_count) = right_weight;
    end
end

P = sparse(rows(1:entry_count),columns(1:entry_count), ...
    values(1:entry_count),fine_nodes,coarse_nodes);
end
