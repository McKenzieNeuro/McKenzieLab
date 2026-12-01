%% infusionToConB1.m
% Mean +- SD of the time from infusion start to ConB1 onset, over the SAL and ASV
% sessions with a usable ConB1 in the compareReactivation cache.
%   ConB1 onset : T.E.on in compareReactivation.mat (s)
%   infusion    : first Infusion_start in the session's .evt.sti (infusionTime.m)
% Needs infusionTime.m on the path. No session data is reloaded beyond the event files.

CACHE_ROOT = 'D:\ky-tempwd\syncCache';
REACT_MAT  = 'compareReactivation.mat';     % e.g. compareReactivation_spk50.mat

S = load(fullfile(CACHE_ROOT, REACT_MAT), 'T');
t = S.T(strcmp(S.T.Context, 'ConB1') & ismember(S.T.Group, {'SAL','ASV'}), :);
E = t.E; if iscell(E), E = [E{:}]; end

tInf  = cellfun(@infusionTime, t.Session);  % s
lapse = ([E.on]' - tInf) / 60;              % min
[~, sn] = cellfun(@(f) fileparts(fileparts(f)), t.Session, 'UniformOutput', false);

fprintf('Infusion_start -> ConB1_start (min), sessions in %s\n', REACT_MAT);
for g = {'all','SAL','ASV'}
    k = isfinite(lapse);
    if ~strcmp(g{1}, 'all'), k = k & strcmp(t.Group, g{1}); end
    if ~any(k), continue; end
    fprintf('   %-4s %6.1f +- %5.1f (mean +- SD)   median %6.1f [%6.1f %6.1f]   n = %d sessions / %d animals\n', ...
        g{1}, mean(lapse(k)), std(lapse(k)), median(lapse(k)), min(lapse(k)), max(lapse(k)), ...
        sum(k), numel(unique(t.Animal(k))));
end
if any(~isfinite(lapse))
    fprintf('   excluded (no Infusion_start): %s\n', strjoin(sn(~isfinite(lapse))', ', '));
end
if any(lapse < 0)
    fprintf('   check (ConB1 before infusion): %s\n', strjoin(sn(lapse < 0)', ', '));
end

% per-session values, if you want them
L = table(sn, t.Group, t.Animal, lapse, 'VariableNames', {'Session','Group','Animal','lapse_min'});