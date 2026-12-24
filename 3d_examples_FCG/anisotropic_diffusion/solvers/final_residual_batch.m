function [R,rebuilt] = final_residual_batch(load_model,mu,indices,Ad,steps,saved,lookup)
% Complete, chronological history only. Reuse the original validation columns.
R = zeros(size(saved,1),numel(indices),'like',saved);
rebuilt = 0;
for col = 1:numel(indices)
    j = indices(col);
    if lookup(j)>0
        R(:,col) = saved(:,lookup(j));
        continue;
    end
    r = assemble_anisotropic_load(load_model,mu(j,:));
    for k = 1:size(steps,1)
        r = r-steps(k,j)*Ad{k}(:,j);
    end
    R(:,col) = r;
    rebuilt = rebuilt+1;
end
end
