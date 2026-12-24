function rank = pod_rank_from_tolerance(sigma,R,tolerance)
% A single fixed POD cutoff, with no energy validation or tolerance search.
validateattributes(tolerance,{'numeric'},{'scalar','real','positive','<',1,'finite'});
sigma=sigma(:);
assert(all(isfinite(sigma) & sigma>=0) && all(diff(sigma)<=0), ...
    'Expected finite descending singular values.');
assert(R>=0 && R==fix(R) && R<=numel(sigma),'Invalid numerical rank.');
if R==0, rank=0; return; end
assert(sigma(R)>0,'Retained singular values must be positive.');
scaled=sigma/sigma(1);
tail=zeros(numel(sigma)+1,1);
for j=numel(sigma):-1:1, tail(j)=hypot(scaled(j),tail(j+1)); end
rank=find(tail(2:R+1)/tail(1)<=tolerance,1);
if isempty(rank), rank=R; end
end
