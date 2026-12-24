function state = workflow_worklog(action,varargin)
% Record Command Window text and export a paginated PDF using MATLAB only.
% START takes an output directory and driver name. FINISH takes the returned
% state and, optionally, an MException. Existing diary settings are restored.
% Optional state.pod_tol and state.aware_level tag archived filenames.
% Optional state.latest_dir receives workflow.txt/pdf after successful export.
switch action
    case 'start'
        output_dir = varargin{1};
        driver = varargin{2};

        if ~isfolder(output_dir)
            mkdir(output_dir);
        end

        stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
        stem = fullfile(output_dir,['worklog_' driver '_' stamp]);
        candidate = stem;
        counter = 0;

        while isfile([candidate '.txt']) || isfile([candidate '.pdf'])
            counter = counter+1;
            candidate = sprintf('%s_%d',stem,counter);
        end

        state = struct('txt',[candidate '.txt'],'pdf',[candidate '.pdf'], ...
            'previous_file',get(0,'DiaryFile'),'previous_state',get(0,'Diary'));
        diary(state.txt);
        diary on;
        fprintf('Worklog: %s\nStarted: %s\n',driver,char(datetime('now')));
        fprintf('TXT: %s\nPDF: %s\n\n',state.txt,state.pdf);
    case 'finish'
        state = varargin{1};
        restore = onCleanup(@() restore_diary(state)); %#ok<NASGU>

        if numel(varargin) > 1 && ~isempty(varargin{2})
            fprintf('\nRun failed:\n%s\n',getReport(varargin{2},'extended','hyperlinks','off'));
        else
            fprintf('\nRun completed.\n');
        end

        fprintf('Finished: %s\n',char(datetime('now')));
        diary off; % Flush the log before reading it for PDF export.

        try
            if isfield(state,'pod_tol') && isfield(state,'aware_level')
                [folder,stem] = fileparts(state.txt);
                stem = fullfile(folder,sprintf('%s_pod%g_aware_level%d', ...
                    stem,state.pod_tol,state.aware_level));
                candidate = stem;
                counter = 0;

                while isfile([candidate '.txt']) || isfile([candidate '.pdf'])
                    counter = counter+1;
                    candidate = sprintf('%s_%d',stem,counter);
                end

                movefile(state.txt,[candidate '.txt']);
                state.txt = [candidate '.txt'];
                state.pdf = [candidate '.pdf'];
            end

            % Preserve a text transcript even if the graphics exporter fails.
            folders = {};
            if isfield(state,'archive_dirs'), folders = state.archive_dirs; end
            if isfield(state,'archive_dir'), folders{end+1} = state.archive_dir; end
            if isfield(state,'latest_dir'), folders{end+1} = state.latest_dir; end
            % A failed training stage may not have created every variant directory.
            folders = folders(cellfun(@isfolder,folders));
            for k = 1:numel(folders)
                copyfile(state.txt,fullfile(folders{k},'workflow.txt'),'f');
            end
            export_log_pdf(state.txt,state.pdf);
            for k = 1:numel(folders)
                copyfile(state.pdf,fullfile(folders{k},'workflow.pdf'),'f');
            end
            fprintf('Worklog saved:\n  %s\n  %s\n',state.txt,state.pdf);
        catch export_error

            % A reporting failure must not discard the log or hide a solve error.
            warning('online:WorklogPDF','PDF export failed: %s\nTXT log retained: %s', ...
                export_error.message,state.txt);
        end
    otherwise
        error('online:WorklogAction','Unknown worklog action: %s',action);
end
end

function restore_diary(state)
diary off;
set(0,'DiaryFile',state.previous_file);
set(0,'Diary',state.previous_state);
end

function export_log_pdf(txt_file,pdf_file)
raw = fileread(txt_file);

% MATLAB diary warning decorations contain backspace controls; omit these
% nonprinting characters from the PDF while preserving the original TXT.
raw = strrep(raw,char(8),'');
raw = strrep(raw,sprintf('\r\n'),sprintf('\n'));
raw = strrep(raw,sprintf('\r'),sprintf('\n'));
raw = strrep(raw,sprintf('\t'),'    ');
source_lines = regexp(raw,'\n','split');
lines = cell(0,1);

% Fixed-width wrapping keeps wide tables and long paths on the page.
columns = 108;

for i = 1:numel(source_lines)
    line = source_lines{i};

    if isempty(line)
        lines{end+1,1} = ''; %#ok<AGROW>
    else
        for first = 1:columns:numel(line)
            lines{end+1,1} = line(first:min(first+columns-1,numel(line))); %#ok<AGROW>
        end
    end
end

per_page = 64;
page_count = ceil(numel(lines)/per_page);

fig = figure('Visible','off','Color','white','Units','points', ...
    'Position',[0,0,595,842],'HandleVisibility','off');
close_figure = onCleanup(@() delete(fig)); %#ok<NASGU>

ax = axes('Parent',fig,'Units','normalized','Position',[0,0,1,1], ...
    'XLim',[0,595],'YLim',[0,842],'Visible','off');
title_text = 'isotropic diffusion - MATLAB command-window log';

for page = 1:page_count
    cla(ax);
    text(ax,30,815,title_text,'Interpreter','none','FontSize',8, ...
        'VerticalAlignment','top');
    first = (page-1)*per_page+1;
    last = min(page*per_page,numel(lines));

    for i = first:last
        text(ax,30,790-(i-first)*11.5,lines{i},'Interpreter','none', ...
            'FontName','FixedWidth','FontSize',8,'VerticalAlignment','top');
    end

    text(ax,297.5,25,sprintf('%d / %d',page,page_count), ...
        'HorizontalAlignment','center','FontSize',8,'Interpreter','none');

    exportgraphics(fig,pdf_file,'ContentType','vector', ...
        'BackgroundColor','white','Append',page>1, ...
        'Units','points','Width',595,'Height',842,'Padding','figure');
end
end
