function [average,costs] = anisotropic_account_snapshot_cost(average,variants)
% Add snapshot generation once per standalone ROM deployment, then update N_BE.
% variants.offline_seconds remains the original measured ROM-training cost.
% Assigning from this source makes repeated refreshes idempotent.
average.rom_training_seconds=zeros(height(average),1);
average.snapshot_seconds=zeros(height(average),1);
costs=cell(size(variants));
for k=1:numel(variants)
    v=variants{k}; row=find(strcmp(average.method,v.label));
    assert(isscalar(row),'santo:SnapshotCostMethod','Expected exactly one row for %s.',v.label);
    costs{k}=anisotropic_snapshot_cost(v.config);
    average.rom_training_seconds(row)=v.offline_seconds;
    average.snapshot_seconds(row)=costs{k}.seconds;
    average.offline_seconds(row)=v.offline_seconds+costs{k}.seconds;
end
average.N_BE_vs_cg(:)=NaN; average.N_BE_vs_gmg(:)=NaN;
average.N_BE_vs_cg_uses_failed_runs(:)=false;
for k=1:numel(variants)
    row=find(strcmp(average.method,variants{k}.label));
    for name={'CG','GMG-FCG'}
        baseline=find(strcmp(average.method,name{1}));
        assert(isscalar(baseline),'santo:MissingBaseline','Missing %s baseline.',name{1});
        is_cg=strcmp(name{1},'CG');
        saving=average.total_seconds(baseline)-average.total_seconds(row);
        % Paper break-even counts charge only snapshots and ROM training.
        investment=average.offline_seconds(row);
        value=NaN;
        if average.all_converged(row) && (is_cg || average.all_converged(baseline))
            value=Inf;
            if saving>0, value=max(0,ceil(investment/saving)); end
        end
        if is_cg
            average.N_BE_vs_cg(row)=value;
            average.N_BE_vs_cg_uses_failed_runs(row)=~average.all_converged(baseline);
        else
            average.N_BE_vs_gmg(row)=value;
        end
    end
end
end
