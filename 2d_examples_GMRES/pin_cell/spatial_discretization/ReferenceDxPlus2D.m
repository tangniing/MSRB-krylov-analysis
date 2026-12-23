function [DxPlusCurrent,DxPlusRight] = ReferenceDxPlus2D(flux_right_edge_plus,...
                                                         flux_left_edge_plus,...
                                                         gradient_1d,...
                                                         mass_1d)
    % -∫ϕᵢ(x)ϕⱼ(y)∂ₓϕₖ(x)ϕₗ(y) dx dy + ∫ϕᵢ(x⁺_{j+1/2})ϕₖ(x⁻_{j+1/2})ϕⱼϕₗ(y)dy
    %                               - ∫ϕᵢ(x⁺_{j-1/2})ϕₖ(x⁻_{j+1/2})ϕⱼϕₗ(y)dy

    ux     = kron(gradient_1d,mass_1d);
    flux_l = kron(flux_left_edge_plus,mass_1d);
    flux_r = kron(flux_right_edge_plus,mass_1d);

    DxPlusCurrent = -ux-flux_l;
    DxPlusRight = flux_r;
end