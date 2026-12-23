function [DyPlusCurrent,DyPlusTop] = ReferenceDyPlus2D(flux_right_edge_plus,...
                                                       flux_left_edge_plus,...
                                                       gradient_1d,...
                                                       mass_1d)
    % -∫ϕᵢ(x)ϕⱼ(y)∂yϕₖ(x)ϕₗ(y) dx dy + ∫ϕᵢ(y⁺_{j+1/2})ϕₖ(y⁻_{j+1/2})ϕⱼϕₗ(x)dx
    %                               - ∫ϕᵢ(xy_{j-1/2})ϕₖ(y⁻_{j+1/2})ϕⱼϕₗ(x)dx

    uy     = kron(mass_1d,gradient_1d);
    flux_b = kron(mass_1d,flux_left_edge_plus);
    flux_t = kron(mass_1d,flux_right_edge_plus);

    DyPlusCurrent = -uy-flux_b;
    DyPlusTop = flux_t;
end