function geometry = build_isotropic_gmg_geometry(fine_nelems)
% Parameter-independent grid hierarchy and prolongations, reusable per mesh.
validateattributes(fine_nelems,{'numeric'}, ...
    {'vector','numel',3,'integer','finite','>=',2});
coarse_grid_max_unknowns = 500;
geometry.fine_nelems = fine_nelems(:)';
geometry.P = cell(0,1);
geometry.level_nelems = fine_nelems(:)';
current_nelems = fine_nelems(:)';
while prod(current_nelems-1) > coarse_grid_max_unknowns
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
        error(['The structured grid cannot be coarsened using factors ' ...
            '2, 3, or 5.']);
    end

    coarse_nelems = current_nelems./coarsening_factor;
    Px = build_linear_prolongation_1d( ...
        current_nelems(1),coarse_nelems(1));
    Py = build_linear_prolongation_1d( ...
        current_nelems(2),coarse_nelems(2));
    Pz = build_linear_prolongation_1d( ...
        current_nelems(3),coarse_nelems(3));
    prolongation = kron(Pz,kron(Py,Px));

    geometry.P{end+1,1} = prolongation;
    geometry.level_nelems(end+1,:) = coarse_nelems;
    current_nelems = coarse_nelems;
end

end

function P = build_linear_prolongation_1d( ...
        fine_elements,coarse_elements)

if mod(fine_elements,coarse_elements) ~= 0
    error('GMG coarse grid must be nested in the fine grid.');
end

fine_unknowns = fine_elements-1;
coarse_unknowns = coarse_elements-1;
rows = zeros(2*fine_unknowns,1);
columns = zeros(2*fine_unknowns,1);
values = zeros(2*fine_unknowns,1);
entry_count = 0;

for fine_node = 1:fine_unknowns
    coarse_coordinate = fine_node*coarse_elements/fine_elements;
    left_node = floor(coarse_coordinate);
    right_weight = coarse_coordinate-left_node;
    left_weight = 1-right_weight;

    if left_node >= 1 && left_weight > 0
        entry_count = entry_count+1;
        rows(entry_count) = fine_node;
        columns(entry_count) = left_node;
        values(entry_count) = left_weight;
    end
    right_node = left_node+1;
    if right_node <= coarse_unknowns && right_weight > 0
        entry_count = entry_count+1;
        rows(entry_count) = fine_node;
        columns(entry_count) = right_node;
        values(entry_count) = right_weight;
    end
end

P = sparse(rows(1:entry_count),columns(1:entry_count), ...
    values(1:entry_count),fine_unknowns,coarse_unknowns);
end
