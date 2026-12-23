function [DxMinusCurrent,DxMinusLeft] = ReferenceDxMinus2D(flux_right_edge_minus,...
                                                           flux_left_edge_minus,...
                                                           gradient_1d,...
                                                           mass_1d)
    % -∫ϕᵢ(x)ϕⱼ(y)∂ₓϕₖ(x)ϕₗ(y) dx dy + ∫ϕᵢ(x⁺_{j+1/2})ϕₖ(x⁻_{j+1/2})ϕⱼϕₗ(y)dy
    %                               - ∫ϕᵢ(x⁺_{j-1/2})ϕₖ(x⁻_{j+1/2})ϕⱼϕₗ(y)dy

    ux     = kron(gradient_1d,mass_1d);
    flux_l = kron(flux_left_edge_minus,mass_1d);
    flux_r = kron(flux_right_edge_minus,mass_1d);

    DxMinusCurrent = -ux+flux_r;
    DxMinusLeft = -flux_l;
end


