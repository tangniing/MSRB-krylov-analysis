function write_paper_table(data,stem)
% Preserve full precision in CSV/MAT; provide a simple booktabs LaTeX export.
writetable(data,[stem '.csv']);
save([stem '.mat'],'data');
fid=fopen([stem '.tex'],'w'); assert(fid>=0); cleanup=onCleanup(@() fclose(fid));
fprintf(fid,'%% Requires booktabs; column definitions are documented in README.md.\n');
fprintf(fid,'\\begin{tabular}{%s}\n\\toprule\n',repmat('l',1,width(data)));
headers=strrep(data.Properties.VariableNames,'_','\_');
fprintf(fid,'%s \\\\\n\\midrule\n',strjoin(headers,' & '));
for row=1:height(data)
    values=cell(1,width(data));
    for col=1:width(data)
        v=data{row,col};
        if iscell(v), v=v{1}; end
        if isnumeric(v) || islogical(v), values{col}=sprintf('%.8g',v);
        else, values{col}=strrep(char(string(v)),'_','\_'); end
    end
    fprintf(fid,'%s \\\\\n',strjoin(values,' & '));
end
fprintf(fid,'\\bottomrule\n\\end{tabular}\n');
end
