function history = fcg_validation_history(d_history,level,memory,indices,n)
% Extract only validation columns from the retained training-history ring.
history = cell(numel(indices),1);
steps = max(1,level-memory):level-1;
for v=1:numel(indices)
    D=zeros(n,numel(steps));
    for h=1:numel(steps)
        D(:,h)=d_history{mod(steps(h)-1,numel(d_history))+1}(:,indices(v));
    end
    history{v}=D;
end
end
