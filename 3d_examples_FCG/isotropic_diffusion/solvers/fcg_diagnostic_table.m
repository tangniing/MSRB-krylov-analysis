function data = fcg_diagnostic_table(records)
% Rows are pure-ROM steps only; absent/fallback steps are not fabricated.
rows=cell(nnz(~cellfun(@isempty,records)),1); count=0;

for sample=1:size(records,2)
    for step=1:size(records,1)
        if isempty(records{step,sample}), continue; end
        row=records{step,sample}; row.sample=sample; row.step=step;
        count=count+1; rows{count}=row;
    end
end
if count==0, data=table(); else, data=struct2table(vertcat(rows{:})); end
end
