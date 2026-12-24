function [W,reused,timing] = correction_rom_batch( ...
        U,residuals,indices,reduced_components,theta,evaluation_lookup,cache)

% Project/reconstruct one bounded batch; reuse explicit corrections or reduced solves.
% Samples are independent until their per-sample FCG history updates.
indices=indices(:)';
count=numel(indices); rank=size(U,2);
lookup=reshape(evaluation_lookup(indices),1,[]);
cached=lookup>0;
ready=false(1,count);
if isfield(cache,'w')
    ready(cached)=~cellfun(@isempty,cache.w(lookup(cached)));
end
reused=nnz(cached);
Z=zeros(rank,count,'like',U);

projection_timer=tic;
uncached=find(~cached);
if ~isempty(uncached), G=U'*residuals(:,indices(uncached)); end
timing.projection_seconds=toc(projection_timer);

solve_timer=tic;
for column=reshape(find(cached & ~ready),1,[])
    v=lookup(column);
    if isfield(cache,'z')
        Z(:,column)=cache.z(:,v);
    else
        Z(:,column)=cache.L{v}'\cache.y{v};
    end
end
for local=1:numel(uncached)
    column=uncached(local); j=indices(column);
    reduced_A=theta(j,1)*reduced_components{1};
    for q=2:numel(reduced_components)
        reduced_A=reduced_A+theta(j,q)*reduced_components{q};
    end
    Z(:,column)=reduced_A\G(:,local);
end
timing.reduced_solve_seconds=toc(solve_timer);

reconstruction_timer=tic;
if any(ready)
    W=zeros(size(U,1),count,'like',U);
    for column=reshape(find(ready),1,[])
        W(:,column)=cache.w{lookup(column)};
    end
    if ~all(ready), W(:,~ready)=U*Z(:,~ready); end
else
    W=U*Z;
end
timing.reconstruction_seconds=toc(reconstruction_timer);
end
