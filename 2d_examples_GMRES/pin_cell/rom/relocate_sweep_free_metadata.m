function relocate_sweep_free_metadata(folders,old_strings,new_strings)
% Rewrite path/name metadata only; leave numerical arrays and tables intact.
if ischar(folders) || isstring(folders), folders=cellstr(folders); end
for k=1:numel(folders)
    if isfolder(folders{k})
        files=dir(fullfile(folders{k},'**','*.mat'));
    else
        files=dir(folders{k});
    end
    for j=1:numel(files)
        filename=fullfile(files(j).folder,files(j).name);
        entries=whos('-file',filename);
        names={entries.name};
        keep=~cellfun(@isempty,regexp(names, ...
            '(^|_)(config|paths|experiment_name|log_state|source_metadata)$','once'));
        if ~any(keep), continue; end
        data=load(filename,names{keep});
        revised=replace_metadata(data,old_strings,new_strings);
        if ~isequaln(data,revised)
            stamp=java.io.File(filename).lastModified();
            save(filename,'-struct','revised','-append');
            java.io.File(filename).setLastModified(stamp);
        end
    end
end
end

function value=replace_metadata(value,old_strings,new_strings)
if ischar(value) || isstring(value)
    for i=1:numel(old_strings)
        value=strrep(value,old_strings{i},new_strings{i});
    end
elseif isstruct(value)
    fields=fieldnames(value);
    for n=1:numel(value)
        for f=1:numel(fields)
            value(n).(fields{f})=replace_metadata(value(n).(fields{f}),old_strings,new_strings);
        end
    end
elseif iscell(value)
    for n=1:numel(value)
        value{n}=replace_metadata(value{n},old_strings,new_strings);
    end
end
end
