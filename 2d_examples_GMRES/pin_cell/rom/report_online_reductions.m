function report_online_reductions(online_dir,history,iterations,targets)
% Each row of history starts with the initial residual. Only count steps actually taken.
sample_count = size(history,1);
level = (1:numel(targets))';
target = targets(:);
attempted = zeros(size(level));
passed = zeros(size(level));
ratio = nan(sample_count,numel(level));
reached = false(size(ratio));
met = false(size(ratio));
for m = 1:min(numel(level),size(history,2)-1)
    reached(:,m) = iterations(:)>=m;
    previous = history(:,m);
    current = history(:,m+1);
    valid = reached(:,m) & isfinite(previous) & previous>0 & isfinite(current) & current>=0;
    ratio(valid,m) = current(valid)./previous(valid);
    met(:,m) = valid & ratio(:,m)<=target(m);
    attempted(m) = nnz(reached(:,m));
    passed(m) = nnz(met(:,m));
end
not_reached = sample_count-attempted;
pass_percent = 100*passed./attempted; % NaN when no sample reached this step.
summary = table(level,target,attempted,passed,not_reached,pass_percent);
[sample,step] = ndgrid(1:sample_count,level);
details = table(sample(:),step(:),target(step(:)),reached(:),ratio(:),met(:), ...
    'VariableNames',{'sample','level','target','attempted','residual_ratio','passed'});
writetable(summary,fullfile(online_dir,'online_reduction_summary.txt'),'Delimiter','tab');
writetable(details,fullfile(online_dir,'online_reduction_samples.txt'),'Delimiter','tab');
fprintf('\nOnline FGMRES residual reduction by ROM step (percent of attempted samples):\n');
disp(summary);
end
