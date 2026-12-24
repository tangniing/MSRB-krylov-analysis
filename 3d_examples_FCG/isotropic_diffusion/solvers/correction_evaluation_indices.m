function indices = correction_evaluation_indices(parameters,count,strategy,active,previous_contraction)
% Deterministic internal subset, always drawn from the currently active set.
pool = find(active(:));
count = min(count,numel(pool));
if count==0, indices=zeros(1,0); return; end
if strcmp(strategy,'slowest') && ~isempty(previous_contraction)
    scores = previous_contraction(pool);
    scores(~isfinite(scores)) = Inf;
    [~,order] = sortrows([-scores(:),pool],[1 2]);
    indices = pool(order(1:count))';
    return;
end

% Scale using the entire training parameter box. Start near its centre,
% then use farthest-point coverage to include extremes and interior points.
lower = min(parameters,[],1);
width = max(parameters,[],1)-lower;
width(width==0) = 1;
points = (parameters(pool,:)-lower)./width;
centre = (mean(parameters,1)-lower)./width;
[~,first] = min(sum((points-centre).^2,2));
chosen = zeros(count,1); chosen(1)=first;
distance = sum((points-points(first,:)).^2,2);
distance(first) = -Inf;
for k=2:count
    [~,next] = max(distance);
    chosen(k) = next;
    distance = min(distance,sum((points-points(next,:)).^2,2));
    distance(chosen(1:k)) = -Inf;
end
indices = pool(chosen)';
end
