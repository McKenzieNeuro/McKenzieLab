%LISTANALYSEDSESSIONS  Every session that entered any analysis, with its folder and which analyses used it.
%
%   Reads each analysis cache in CACHE_ROOT (CACHES below), collects every session identifier it
%   holds (table columns or struct fields named like Session / session / folder / path / file, at
%   any depth), reduces each to its session folder, and writes OUT_FILE:
%
%     Session, Folder, Animal, Condition, nAnalyses, then one 0/1 column per cache
%
%   Sessions are keyed by folder name, so the same session stored as a path in one cache and as a
%   bare name (or a path to a local copy) in another counts once. Folder is the matching folder
%   under ROOTS when there is one, else the stored path; bare names are looked up among the
%   session folders under ROOTS (any folder holding a
%   *.evt.sti or *spikes.cellinfo.mat). Names that match no folder are kept with Folder = '' and
%   listed in the command window. A value counts as a session only if its last path component
%   carries a 6-digit date (CP17_251015..., e13_26m1_211019), which drops animal names, condition
%   folders and other strings that happen to sit in a matching field.

CACHE_ROOT = 'C:\Users\samckenzie\syncCache';
CACHES = {'compareRateWindowsByCellType', 'compareRippleWindowsByCellType', 'rateDivergenceTiming', ...
          'compareInfusionOrder', 'compareReactivation', 'pairCoincidenceGLM', 'crossExposureCovariance'};
ROOTS    = {'R:\TransPlasticity\Ephys', 'R:\HuszarR'};
OUT_FILE = fullfile(CACHE_ROOT, 'analysedSessions.xlsx');
FIELD_RE = '(?i)^(session|sessions|ses|sesname|folder|fld|path|file|filename|spikefile|ripplefile|basepath)$';

% ---- session folders on disk, for names stored without a path ----
idx = {};
for r = 1:numel(ROOTS)
    if ~exist(ROOTS{r}, 'dir'), warning('sessions:root', 'missing %s', ROOTS{r}); continue; end
    a = dir(fullfile(ROOTS{r}, '**', '*.evt.sti')); b = dir(fullfile(ROOTS{r}, '**', '*spikes.cellinfo.mat'));
    idx = [idx; {a.folder}'; {b.folder}']; %#ok<AGROW>
end
idx = unique(idx);
[~, idxName] = cellfun(@fileparts, idx, 'UniformOutput', false);
fprintf('%d session folders on disk\n', numel(idx));

% ---- harvest each cache ----
HIT = containers.Map('KeyType', 'char', 'ValueType', 'any');     % session name -> logical per cache
FLD = containers.Map('KeyType', 'char', 'ValueType', 'any');     % session name -> folder

for c = 1:numel(CACHES)
    f = fullfile(CACHE_ROOT, [CACHES{c} '.mat']);
    if ~exist(f, 'file'), fprintf('  %-32s missing\n', CACHES{c}); continue; end
    L = load(f); v = {};
    fn = fieldnames(L);
    for q = 1:numel(fn), v = [v; local_harvest(L.(fn{q}), fn{q}, FIELD_RE, 0)]; end %#ok<AGROW>
    v = unique(v);
    n = 0;
    for q = 1:numel(v)
        [fld, nm] = local_toFolder(v{q}, idx, idxName);
        if isempty(nm), continue; end                     % not a session identifier
        if ~isKey(HIT, nm), HIT(nm) = false(1, numel(CACHES)); FLD(nm) = ''; end
        h = HIT(nm); if h(c), continue; end
        h(c) = true; HIT(nm) = h; n = n + 1;
        if isempty(FLD(nm)), FLD(nm) = fld; end
    end
    fprintf('  %-32s %d sessions\n', CACHES{c}, n);
end

% ---- table ----
K = keys(HIT)'; n = numel(K);
Session = K; Folder = cell(n, 1); Animal = cell(n, 1); Condition = cell(n, 1); M = false(n, numel(CACHES));
for q = 1:n
    M(q, :) = HIT(K{q}); Folder{q} = FLD(K{q});
    [Animal{q}, Condition{q}] = local_animalCondition(Folder{q}, K{q});
end
unmatched = Session(cellfun(@isempty, Folder));
T = [table(Session, Folder, Animal, Condition, sum(M, 2), 'VariableNames', {'Session', 'Folder', 'Animal', 'Condition', 'nAnalyses'}), ...
     array2table(double(M), 'VariableNames', CACHES)];
T = sortrows(T, {'Animal', 'Session'});
writetable(T, OUT_FILE);
fprintf('wrote %s: %d sessions, %d animals\n', OUT_FILE, height(T), numel(unique(T.Animal)));
if ~isempty(unmatched)
    fprintf('names with no folder under ROOTS:\n'); fprintf('   %s\n', unmatched{:});
end
disp(groupsummary(T, {'Animal', 'Condition'}))


% ===================================================================================================
function v = local_harvest(x, name, re, depth)
% strings held in fields / table columns whose name matches re, at any depth (<= 5)
v = {};
if depth > 5, return; end
if istable(x)
    vn = x.Properties.VariableNames;
    for k = 1:numel(vn)
        v = [v; local_harvest(x.(vn{k}), vn{k}, re, depth + 1)]; %#ok<AGROW>
    end
elseif isstruct(x)
    fn = fieldnames(x);
    for e = 1:min(numel(x), 5000)
        for k = 1:numel(fn), v = [v; local_harvest(x(e).(fn{k}), fn{k}, re, depth + 1)]; end %#ok<AGROW>
    end
elseif iscell(x)
    if ~isempty(regexp(name, re, 'once')) && all(cellfun(@(y) ischar(y) || isstring(y), x(:)))
        v = cellstr(string(x(:)));
    else
        for e = 1:min(numel(x), 5000)
            if isstruct(x{e}) || istable(x{e}) || iscell(x{e})
                v = [v; local_harvest(x{e}, name, re, depth + 1)]; %#ok<AGROW>
            end
        end
    end
elseif (ischar(x) || isstring(x) || iscategorical(x)) && ~isempty(regexp(name, re, 'once'))
    v = cellstr(string(x(:)));
end
end


function [fld, nm] = local_toFolder(s, idx, idxName)
% session folder and name from a path (folder or file) or a bare name; nm = '' if not a session
fld = ''; nm = '';
s = strtrim(char(s)); if isempty(s), return; end
if contains(s, {'\', '/'})
    [d, b, e] = fileparts(s);
    if ~isempty(e), s = d; else, s = fullfile(d, b); end    % a file: its folder
    [~, nm] = fileparts(s);
    if isempty(regexp(nm, '_\d{6}', 'once')), nm = ''; return; end
    fld = s;
k = find(strcmp(idxName, nm), 1); if ~isempty(k), fld = idx{k}; end   % prefer the folder on disk
return
end
if isempty(regexp(s, '_\d{6}', 'once')), return; end
nm = s;
k = find(strcmp(idxName, s), 1);
if isempty(k), k = find(startsWith(idxName, s), 1); end       % stored name without the time suffix
if ~isempty(k), fld = idx{k}; end
end


function [an, cond] = local_animalCondition(fld, ses)
an = regexp(ses, '^[^_]+', 'match', 'once'); cond = '';
parts = regexp(fld, '[\\/]', 'split'); parts = parts(~cellfun(@isempty, parts));
k = find(strcmpi(parts, an), 1, 'first');
if ~isempty(k) && k < numel(parts) - 1, cond = parts{k + 1}; end
if contains(fld, 'HuszarR'), cond = 'never-infused'; end
end
