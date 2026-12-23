function factors = residual_reduction_schedule(initial_factor,growth,total_levels)
% Per-level targets in (0,1]; growth below one tightens successive targets.
validateattributes(initial_factor,{'numeric'},{'real','finite','scalar','>',0,'<=',1});
validateattributes(growth,{'numeric'},{'real','finite','scalar','>',0});
validateattributes(total_levels,{'numeric'},{'real','finite','scalar','integer','positive'});
factors = initial_factor*growth.^(0:total_levels-1);
invalid_level = find(~isfinite(factors) | factors<=0 | factors>1,1);
if ~isempty(invalid_level)
    error('nosweep:InvalidContractionSchedule', ...
        ['Level %d has residual reduction factor %.6g; every target must be in (0,1]. ' ...
         'Adjust residual_reduction_factor, residual_reduction_growth or total_aware_level.'], ...
        invalid_level,factors(invalid_level));
end
end
