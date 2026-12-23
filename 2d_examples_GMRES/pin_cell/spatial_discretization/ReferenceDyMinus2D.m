function [DyMinusC,DyMinusB] = ReferenceDyMinus2D(flux_right_edge_minus,...
                                                           flux_left_edge_minus,...
                                                           gradient_1d,...
                                                           mass_1d)
    % -∫ϕᵢ(x)ϕⱼ(y)∂ₓϕₖ(x)ϕₗ(y) dx dy + ∫ϕᵢ(x⁺_{j+1/2})ϕₖ(x⁻_{j+1/2})ϕⱼϕₗ(y)dy
    %                               - ∫ϕᵢ(x⁺_{j-1/2})ϕₖ(x⁻_{j+1/2})ϕⱼϕₗ(y)dy
    uy     = kron(mass_1d,gradient_1d);
    flux_b = kron(mass_1d,flux_left_edge_minus);
    flux_t = kron(mass_1d,flux_right_edge_minus);

    DyMinusC = -uy+flux_t;
    DyMinusB = -flux_b;
end
