function targets = isotropic_tau_schedule(initial_target,growth,total_levels)
% Level m uses tau_1*growth^(m-1), including level 1.
validateattributes(initial_target,{'numeric'},{'scalar','real','finite','>',0,'<',1});
validateattributes(growth,{'numeric'},{'scalar','real','finite','>',0});
validateattributes(total_levels,{'numeric'},{'scalar','integer','finite','positive'});
targets = initial_target*growth.^(0:total_levels-1);
bad = find(~isfinite(targets) | targets<=0 | targets>=1,1);
if ~isempty(bad)
    error('poi:InvalidTauSchedule', ...
        'Level %d has tau_rel=%g; adjust tau_rel, tau_rel_growth or the number of levels so every target is strictly between 0 and 1.', ...
        bad,targets(bad));
end
end
