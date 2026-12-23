function evaluate = prepare_online_collision_bound(SigmaTotal,SigmaScattering)
% Factor the collision matrix once for all ROM directions of this parameter.
collision = (SigmaTotal+SigmaTotal')/2;
lower = min(full(diag(collision) ...
    -sum(abs(collision),2)+abs(diag(collision))));
assert(isfinite(lower) && lower>0, ...
    'No positive Euclidean coercivity bound for SigmaTotal.');
inverse_diagonal = [];
collision_factor = [];
if isdiag(collision)
    inverse_diagonal = 1./full(diag(collision));
else
    collision_factor = decomposition(collision,'chol');
end
evaluate = @evaluate_direction;

    function [delta,triangle] = evaluate_direction(difference)
        v = SigmaScattering*difference;
        if isempty(inverse_diagonal)
            w = collision_factor\v;
        else
            w = inverse_diagonal.*v;
        end
        c = difference-w/2;
        radius = sqrt(max(0,real(v'*w)))/2;
        if isempty(inverse_diagonal)
            inverse_norm_sq = real(c'*(collision_factor\c));
        else
            inverse_norm_sq = sum(abs(c).^2.*inverse_diagonal);
        end
        cross = sqrt(2*radius*sqrt(max(0,inverse_norm_sq)));
        delta = hypot(norm(c), ...
            hypot(cross,radius/sqrt(lower)));
        triangle = norm(c)+radius/sqrt(lower);
    end
end
