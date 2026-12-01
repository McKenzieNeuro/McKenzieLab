%EXPORTSESSIONEVENTS  Excel table of the infusion and context-transfer events of every ANALYSED session.
%
%   Sessions = the Folder column of SESSIONS_FILE, written by listAnalysedSessions.m (every session
%   that entered any analysis cache); run that first. For each, reads the session's markers the same way compareReactivation does (the .evt.sti via
%   LoadEvents; if it has no context markers, the *transitions*.mat annotations file in the
%   session folder or up to two folders above), normalises the labels (ConA1_start, ConB2_end,
%   HC_start, Infusion_start, ...) and writes OUT_FILE with two sheets:
%
%     events    one row per event: Path, Animal, Condition (what was infused, = the folder below
%               the animal folder: SAL, ASV, ...), Session, EventType, Time_s, Time_hms, Inferred,
%               Source. Sessions with no readable events get one row, EventType 'none'.
%     sessions  one row per session, one column per event type (time in s), plus nAnalyses and the
%               analyses that used the session (from SESSIONS_FILE).
%   Never-infused (R:\HuszarR) sessions have no event file and appear with EventType 'none'.
%
%   Inferred = 1 marks a context end that was missing and filled in (the next marker of any kind,
%   else start + 30 min), as in compareReactivation. Times are in the units LoadEvents returns
%   (seconds on the .dat clock); the annotations file's Intan_ts are used as stored.
%   Labels that could not be parsed are listed in the command window per session.

SESSIONS_FILE = 'C:\Users\samckenzie\syncCache\analysedSessions.xlsx';   % from listAnalysedSessions.m
OUT_FILE      = 'C:\Users\samckenzie\syncCache\sessionEvents.xlsx';
TYPES    = {'Con', 'Infusion', 'HC'};       % event types kept (prefix of the normalised label)

% ---- analysed sessions ----
if ~exist(SESSIONS_FILE, 'file'), error('events:list', 'run listAnalysedSessions.m first (%s missing)', SESSIONS_FILE); end
A = readtable(SESSIONS_FILE, 'TextType', 'char');
noFld = cellfun(@isempty, A.Folder);
if any(noFld), fprintf('skipped, no folder on disk: %s\n', strjoin(A.Session(noFld)', ', ')); end
A = A(~noFld, :);
flds = unique(A.Folder);
fprintf('%d analysed sessions from %s\n', numel(flds), SESSIONS_FILE);

rows = {};
for s = 1:numel(flds)
    fld = flds{s};
    [an, cond] = local_animalCondition(fld);
    [~, ses] = fileparts(fld);
    try
        ev = local_events(fld);
    catch ME
        warning('events:read', '%s: %s', fld, ME.message); ev = [];
    end
    if isempty(ev) || isempty(ev.time)
        rows(end+1, :) = {fld, an, cond, ses, 'none', NaN, '', false, ''}; %#ok<AGROW>
        fprintf('  %-40s %-5s no events\n', ses, cond); continue
    end
    infNm = regexprep(ev.unparsed(startsWith(ev.unparsed, '(')), '^\((.*) inferred\)$', '$1');
    inferred = ismember(ev.description, infNm);
    k = startsWith(ev.description, TYPES);
    for q = find(k)'
        rows(end+1, :) = {fld, an, cond, ses, ev.description{q}, ev.time(q), local_hms(ev.time(q)), ...
            inferred(q), ev.source}; %#ok<AGROW>
    end
    un = ev.unparsed(~startsWith(ev.unparsed, '('));
    fprintf('  %-40s %-5s %2d events', ses, cond, sum(k));
    if ~isempty(un), fprintf('  | unparsed: %s', strjoin(un', ', ')); end
    fprintf('\n');
end
E = cell2table(rows, 'VariableNames', {'Path', 'Animal', 'Condition', 'Session', 'EventType', 'Time_s', ...
    'Time_hms', 'Inferred', 'Source'});
E = sortrows(E, {'Animal', 'Session', 'Time_s'});

% ---- wide sheet: one row per session, one column per event type (first occurrence, s) ----
[g, ~, gi] = unique(E(:, {'Path', 'Animal', 'Condition', 'Session'}), 'rows', 'stable');
ty = unique(E.EventType(~strcmp(E.EventType, 'none')));
ty = [ty(startsWith(ty, 'Infusion')); ty(startsWith(ty, 'ConA')); ty(startsWith(ty, 'ConB')); ty(startsWith(ty, 'HC'))];
M = nan(height(g), numel(ty));
for q = find(~strcmp(E.EventType, 'none'))'
    c = strcmp(ty, E.EventType{q});
    if isnan(M(gi(q), c)), M(gi(q), c) = E.Time_s(q); end
end
S = [g, array2table(M, 'VariableNames', matlab.lang.makeValidName(ty))];
anCols = A.Properties.VariableNames(find(strcmp(A.Properties.VariableNames, 'nAnalyses')) + 1:end);
[~, ia] = ismember(S.Path, A.Folder);
S.nAnalyses = A.nAnalyses(ia);
S.Analyses = arrayfun(@(i) strjoin(anCols(table2array(A(i, anCols)) > 0), ', '), ia, 'UniformOutput', false);
noEv = unique(E.Path(strcmp(E.EventType, 'none')));

if exist(OUT_FILE, 'file'), delete(OUT_FILE); end
writetable(E, OUT_FILE, 'Sheet', 'events');
writetable(S, OUT_FILE, 'Sheet', 'sessions');
fprintf('wrote %s: %d events, %d sessions (%d without events)\n', OUT_FILE, sum(~strcmp(E.EventType, 'none')), ...
    numel(flds), numel(noEv));


% ===================================================================================================
function [an, cond] = local_animalCondition(fld)
% animal = text before the first '_' of the session folder; condition = the folder below the
% animal folder (R:\...\Ephys\CP17\SAL\CP17_251015\CP17_251015_085634 -> CP17, SAL)
parts = regexp(fld, '[\\/]', 'split'); parts = parts(~cellfun(@isempty, parts));
an = regexp(parts{end}, '^[^_]+', 'match', 'once'); cond = '';
k = find(strcmpi(parts, an), 1, 'first');
if ~isempty(k) && k < numel(parts), cond = parts{k + 1}; end
end


function s = local_hms(t)
if ~isfinite(t), s = ''; return; end
s = sprintf('%02d:%02d:%06.3f', floor(t / 3600), floor(mod(t, 3600) / 60), mod(t, 60));
end


function ev = local_events(fld)
% (copied from compareReactivation.m)
% Session markers, normalised to HC_start/_end, Infusion_start/_end, ConA1_start, ConB2_end, ...
% Sources: the .evt.sti (LoadEvents); if it has no context markers, an annotations file
% (*transitions*.mat with table all_events: event, Intan_ts, ..., video) in the session folder
% or up to two folders above, rows matched to this session by folder name in the video path.
ev = []; T = {}; X = []; src = {};
c = dir(fullfile(fld, '*.evt.sti'));
if ~isempty(c)
    try
        ws_ = warning('off', 'all');
        E = LoadEvents(fullfile(c(1).folder, c(1).name));
        warning(ws_);
        if isfield(E, 'time') && isfield(E, 'description')
            T = cellstr(E.description(:)); X = E.time(:); src{end+1} = c(1).name;
        end
    catch
        if exist('ws_', 'var'), warning(ws_); end
    end
end
[b, ~, ~] = cellfun(@local_parseLabel, T, 'UniformOutput', false);
if ~any(startsWith(b, 'Con'))
    [~, sn] = fileparts(fld);
    dirs = {fld, fileparts(fld), fileparts(fileparts(fld))}; found = false;
    for k = 1:numel(dirs)
        a = dir(fullfile(dirs{k}, '*transitions*.mat'));
        for q = 1:numel(a)
            try
                L = load(fullfile(a(q).folder, a(q).name), 'all_events'); A = L.all_events;
            catch
                continue
            end
            m = true(height(A), 1);
            if ismember('video', A.Properties.VariableNames)
                hit = contains(string(A.video), sn);
                if any(hit), m = hit; elseif k > 1, continue; end
            end
            T = [T(~startsWith(b, {'HC','Con'})); cellstr(string(A.event(m)))]; %#ok<AGROW>
            X = [X(~startsWith(b, {'HC','Con'})); double(A.Intan_ts(m))]; %#ok<AGROW>
            src{end+1} = fullfile(a(q).folder, a(q).name); %#ok<AGROW>
            found = true; break
        end
        if found, break; end
    end
end
if isempty(T), return; end
[X, o] = sort(X); T = T(o);
[b, num, edge] = cellfun(@local_parseLabel, T, 'UniformOutput', false);
keep = ~cellfun(@isempty, b);
unparsed = unique(T(~keep));
T = T(keep); X = X(keep); b = b(keep); num = num(keep); edge = edge(keep);
cnt = struct('ConA', 0, 'ConB', 0); lab = cell(size(T));
for k = 1:numel(T)
    if startsWith(b{k}, 'Con')
        if isempty(num{k})
            if strcmp(edge{k}, 'start'), cnt.(b{k}) = cnt.(b{k}) + 1; end
            num{k} = sprintf('%d', max(1, cnt.(b{k})));
        elseif strcmp(edge{k}, 'start')
            cnt.(b{k}) = str2double(num{k});
        end
        lab{k} = sprintf('%s%s_%s', b{k}, num{k}, edge{k});
    else
        lab{k} = sprintf('%s_%s', b{k}, edge{k});
    end
end
starts = find(endsWith(lab, '_start') & startsWith(lab, 'Con'));
for k = starts(:)'
    nm = erase(lab{k}, '_start');
    if ~any(strcmp(lab, [nm '_end']) & X > X(k))
        nx = find(X > X(k), 1);
        tEnd = X(k) + 1800; if ~isempty(nx), tEnd = X(nx); end
        lab{end+1, 1} = [nm '_end']; X(end+1, 1) = tEnd; %#ok<AGROW>
        unparsed{end+1, 1} = sprintf('(%s_end inferred)', nm); %#ok<AGROW>
    end
end
[X, o] = sort(X); lab = lab(o);
ev = struct('time', X, 'description', {lab}, 'source', strjoin(src, ' + '), 'unparsed', {unparsed});
end


function [b, num, edge] = local_parseLabel(s)
% (copied from compareReactivation.m) -> base (ConA | ConB | HC | Infusion), number, edge
b = ''; num = ''; edge = '';
x = lower(strtrim(char(s)));
x = regexprep(x, '[\s_\-\.:]+', ' ');
t = regexp(x, ['^(con(?:text)? ?[ab]|familiar|novel|hc|home ?cage|infusion|inf) ?(\d*) ?' ...
               '(start|begin|onset|on|end|stop|offset|off)$'], 'tokens', 'once');
if isempty(t), return; end
w = t{1};
if startsWith(w, 'con'), b = ['Con' upper(w(end))];
elseif strcmp(w, 'familiar'), b = 'ConA';
elseif strcmp(w, 'novel'), b = 'ConB';
elseif startsWith(w, 'h'), b = 'HC';
else, b = 'Infusion';
end
num = t{2};
if any(strcmp(t{3}, {'start','begin','onset','on'})), edge = 'start'; else, edge = 'end'; end
end