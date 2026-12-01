%% conGaps.m
% Mean +- SD of the time between pairs of events in each session's .evt.sti,
% over the SAL and ASV sessions in the compareReactivation cache.
%   sessions : unique T.Session (Group SAL/ASV) in compareReactivation.mat
%   times    : first occurrence of each label in <session folder>\*.evt.sti (ms)
% Each row of GAPS is {from, to}; lapse = to - from, in min. Add or edit rows freely.

CACHE_ROOT = 'D:\ky-tempwd\syncCache';
REACT_MAT  = 'compareReactivation.mat';     % e.g. compareReactivation_spk50.mat
EVT_UNIT   = 1e-3;                          % .evt.sti times are in ms -> s

GAPS = { 'ConA1_end',   'ConA2_start'       % ConA1 end -> ConA2 start
         'ConB1_end',   'ConB2_start'       % ConB1 end -> ConB2 start
         'ConB1_end',   'ConA2_start' };    % ConB1 end -> ConA2 start (the long HC)
% e.g. { 'ConA1_end', 'ConB1_start' } for ConA1 end -> ConB1 start

S = load(fullfile(CACHE_ROOT, REACT_MAT), 'T');
T = S.T(ismember(S.T.Group, {'SAL','ASV'}), :);
[sess, iu] = unique(T.Session, 'stable');
grp = T.Group(iu);  ani = T.Animal(iu);
[~, sn] = cellfun(@(f) fileparts(fileparts(f)), sess, 'UniformOutput', false);

ev = cellfun(@(f) readEvt(f, EVT_UNIT), sess, 'UniformOutput', false);
noEvt = cellfun(@isempty, ev);
if any(noEvt)
    fprintf('No .evt.sti found (excluded): %s\n', strjoin(sn(noEvt)', ', '));
end

L = table(sn, grp, ani, 'VariableNames', {'Session','Group','Animal'});
for p = 1:size(GAPS, 1)
    a = GAPS{p,1};  b = GAPS{p,2};
    lapse = (cellfun(@(e) evtT(e, b), ev) - cellfun(@(e) evtT(e, a), ev)) / 60;   % min

    fprintf('\n%s -> %s (min), sessions in %s\n', a, b, REACT_MAT);
    for g = {'all','SAL','ASV'}
        k = isfinite(lapse);
        if ~strcmp(g{1}, 'all'), k = k & strcmp(grp, g{1}); end
        if ~any(k), continue; end
        fprintf('   %-4s %6.1f +- %5.1f (mean +- SD)   median %6.1f [%6.1f %6.1f]   n = %d sessions / %d animals\n', ...
            g{1}, mean(lapse(k)), std(lapse(k)), median(lapse(k)), min(lapse(k)), max(lapse(k)), ...
            sum(k), numel(unique(ani(k))));
    end
    miss = ~isfinite(lapse) & ~noEvt;
    if any(miss)
        fprintf('   excluded (missing %s or %s): %s\n', a, b, strjoin(sn(miss)', ', '));
    end
    if any(lapse < 0)
        fprintf('   check (%s before %s): %s\n', b, a, strjoin(sn(lapse < 0)', ', '));
    end

    L.(matlab.lang.makeValidName(sprintf('%s_to_%s_min', a, b))) = lapse;
end

% per-session values are in L

%% ------------------------------------------------------------------------
function ev = readEvt(f, unit)
% Events from the .evt.sti in the session folder; [] if there isn't one.
    d = dir(fullfile(fileparts(f), '*.evt.sti'));
    if isempty(d), ev = []; return; end
    if numel(d) > 1
        error('conGaps:evt', 'More than one .evt.sti in %s', d(1).folder);
    end
    fid = fopen(fullfile(d.folder, d.name), 'r');
    C = textscan(fid, '%f %s');
    fclose(fid);
    ev = struct('t', C{1} * unit, 'lbl', {C{2}});
end

function t = evtT(ev, label)
% Time (s) of the first event with this label; NaN if absent.
    t = NaN;
    if isempty(ev), return; end
    i = find(strcmp(ev.lbl, label), 1);
    if ~isempty(i), t = ev.t(i); end
end