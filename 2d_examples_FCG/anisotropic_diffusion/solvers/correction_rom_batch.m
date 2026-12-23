function [W,reused,timing] = correction_rom_batch( ...
        U,residuals,indices,reduced_components,theta,evaluation_lookup,cache)

% Project/reconstruct one bounded batch; reuse validation L and y when present.
% Samples are independent until their per-sample FCG history updates.
indices=indices(:)';
count=numel(indices); rank=size(U,2);
cached=evaluation_lookup(indices)>0;
reused=nnz(cached);
Z=zeros(rank,count,'like',U);

projection_timer=tic;
uncached=find(~cached);
G=U'*residuals(:,indices(uncached));
timing.projection_seconds=toc(projection_timer);

solve_timer=tic;
for column=reshape(find(cached),1,[])
    v=evaluation_lookup(indices(column));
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
W=U*Z;
timing.reconstruction_seconds=toc(reconstruction_timer);
end
