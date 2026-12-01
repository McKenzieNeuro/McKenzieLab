% plotAllStateRates.m
% Baseline firing, all states pooled: iPKR (BaseAll) vs never-infused (Control), pyramidal cells and
% interneurons. This is the comparison in the text sentence "Outside of infusion periods, the iPKR
% cohort exhibited elevated CA1 pyramidal firing ... whereas interneuron firing was reduced"
% (1.60 vs 0.77 Hz; 4.14 vs 7.62 Hz). makePaperFigures fig1 (Supplementary Fig. 3) draws only the
% WAKE / NREM / RIPPLE groups, so this state-unrestricted ('ALL') comparison is not drawn anywhere else.
%
% Reads   compareRateWindowsByCellType.mat (run that stage first; nothing is recomputed here)
%           TS    one row per session-window x state; rate_PYR / rate_INT = median cell rate (Hz)
%           US    per-cell rates for each TS row (fields rate, PYR, INT)
%           OUTS  test results; OUTS.ALL.rate_PYR.pLME / .pPerm, column 11 = 'C-Base'
% Writes  <cacheRoot>/paperFigures/AllStateRates.pdf
%
% Windows: iPKR = BaseAll, every session from recording start to its own infusion (whole recording if
% none); never-infused = Control, every recording whole. Each window >= 30 min (set in the stage).
%   a  every cell's rate (log10 Hz, silent cells dropped), smoothed histogram drawn as a violin;
%      white dot = median, black bar = interquartile range
%   b  one dot per session = that session's median cell rate, coloured by mouse; bar = mean +- SEM of
%      the log10 session medians, so the bar top is the geometric mean quoted in the text
%   p  mixed-effects (log10 rate ~ Group + (1|Animal), session values) and permutation (permtest,
%      10,000 shuffles of session values), both as computed and stored by the stage

CACHE_ROOT = 'D:\ky-tempwd\syncCache';
if exist('SHARED', 'var'), CACHE_ROOT = SHARED.cacheRoot; end
OUT_DIR = fullfile(CACHE_ROOT, 'paperFigures');
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

R = load(fullfile(CACHE_ROOT, 'compareRateWindowsByCellType.mat'));
if ~isfield(R, 'US') || ~isfield(R, 'OUTS')
    error('asr:cache', ['compareRateWindowsByCellType.mat has no US / OUTS. ' ...
        'Rerun runAllAnalyses with ONLY = {''compareRateWindowsByCellType''}.']);
end
COH   = {'BaseAll', 'Control'};  CNAME = {'iPKR', 'never-infused'};
CC    = [0.15 0.15 0.15; 0.62 0.62 0.62];
iCB   = 11;                                   % column of 'C-Base' in the stage's p-value vectors
STR   = {'PYR', 'INT'};  SNAME = {'pyramidal', 'interneuron'};
TS    = R.TS;

nG = numel(STR);
cellV = cell(nG, 2); sesV = cell(nG, 2); sesA = cell(nG, 2); pL = nan(nG, 1); pP = nan(nG, 1);
for g = 1:nG
    for c = 1:2
        k = find(strcmp(TS.Group, COH{c}) & strcmp(TS.State, 'ALL'));
        x = [];
        for r = k(:)'
            u = R.US{r}; if isempty(u), continue; end
            x = [x; u.rate(u.(STR{g}) & u.rate > 0)]; %#ok<AGROW>
        end
        v = log10(TS.(['rate_' STR{g}])(k)); a = TS.Animal(k);
        ok = isfinite(v);
        cellV{g,c} = log10(x); sesV{g,c} = v(ok); sesA{g,c} = a(ok);
    end
    o = R.OUTS.ALL.(['rate_' STR{g}]);
    pL(g) = o.pLME(iCB); pP(g) = o.pPerm(iCB);
end

% ---- print (should match the text) ----
fprintf('All states pooled. iPKR = BaseAll, never-infused = Control. Rates: geometric mean of session medians\n');
fprintf('%-12s %18s %18s %20s %8s %8s\n', 'cells', 'iPKR', 'never-infused', 'cells / sessions / mice', 'LME p', 'perm p');
for g = 1:nG
    nM = cellfun(@(a) numel(unique(a)), sesA(g,:));
    fprintf('%-12s %15.2f Hz %15.2f Hz   %5d/%d/%d vs %d/%d/%d %8.3f %8.3f\n', SNAME{g}, ...
        10^mean(sesV{g,1}), 10^mean(sesV{g,2}), numel(cellV{g,1}), numel(sesV{g,1}), nM(1), ...
        numel(cellV{g,2}), numel(sesV{g,2}), nM(2), pL(g), pP(g));
end

% ---- draw ----
fig = figure('Color', 'w', 'Position', [60 60 900 420], 'Name', 'Baseline firing, all states');
set(fig, 'DefaultTextInterpreter', 'tex', 'DefaultAxesTickLabelInterpreter', 'tex', 'DefaultLegendInterpreter', 'tex');
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact'); tl.OuterPosition = [0 0.08 1 0.9];
off = [-0.2 0.2];

% a: cells
ax = nexttile(tl, 1); hold(ax, 'on');
for g = 1:nG
    for c = 1:2, local_violin(ax, g + off(c), cellV{g,c}, 0.18, CC(c,:)); end
end
local_logTicks(ax); local_groupAxis(ax, SNAME);
ylabel(ax, 'firing rate, all states (Hz)'); title(ax, 'cells', 'FontWeight', 'normal'); local_label(ax, 'a');
lg = gobjects(1, 2);
for c = 1:2, lg(c) = patch(ax, NaN, NaN, CC(c,:), 'EdgeColor', 'none', 'FaceAlpha', 0.45); end
legend(ax, lg, CNAME, 'Box', 'off', 'Location', 'northwest');

% b: sessions
ax = nexttile(tl, 2); hold(ax, 'on');
yl = local_range([sesV(:); {log10(0.1)}]);
for g = 1:nG
    for c = 1:2, local_barDots(ax, g + off(c), sesV{g,c}, sesA{g,c}, CC(c,:), yl(1), 0.32); end
    local_p2(ax, g, max([sesV{g,1}; sesV{g,2}]), pL(g), pP(g));
end
ylim(ax, yl + [0 0.18*diff(yl)]); local_logTicks(ax); local_groupAxis(ax, SNAME);
ylabel(ax, 'session median (Hz)'); title(ax, 'sessions', 'FontWeight', 'normal'); local_label(ax, 'b');

local_mouseLegend(fig, sesA(:));
exportgraphics(fig, fullfile(OUT_DIR, 'AllStateRates.pdf'), 'ContentType', 'vector');
fprintf('wrote %s\n', fullfile(OUT_DIR, 'AllStateRates.pdf'));


%% =============================================================================================
%  helpers (copied from makePaperFigures so this file runs on its own; mouse colours match)
%% =============================================================================================
function local_p2(ax, x, yTop, pL, pP)
% mixed-effects p on the first line, permutation p underneath
f = @(p) local_pstr(p);
text(ax, x, yTop, {['LME ' f(pL)], ['perm ' f(pP)]}, 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', 'FontSize', 8);
end


function s = local_pstr(p)
if ~isfinite(p), s = 'p = n/a'; elseif p < 0.001, s = 'p < 0.001'; else, s = sprintf('p = %.3f', p); end
end


function local_violin(ax, x0, v, hw, col)
v = v(isfinite(v));
if numel(v) < 3, return; end
yi = linspace(min(v), max(v), 200);
d = ksdensity(v, yi); d = hw * d / max(d);
patch(ax, [x0 - d, fliplr(x0 + d)], [yi, fliplr(yi)], col, 'EdgeColor', col, 'FaceAlpha', 0.45, 'LineWidth', 0.6);
q = quantile(v, [0.25 0.5 0.75]);
plot(ax, [x0 x0], q([1 3]), '-', 'Color', [0 0 0], 'LineWidth', 2.5);
plot(ax, x0, q(2), 'o', 'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', [0 0 0], 'MarkerSize', 4);
end


function local_barDots(ax, x0, v, animals, col, base, w)
v = v(:); animals = animals(:);
if isempty(v), return; end
m = mean(v); e = local_sem(v);
patch(ax, x0 + w/2*[-1 1 1 -1], [base base m m], col, 'FaceAlpha', 0.25, 'EdgeColor', col, 'LineWidth', 1);
plot(ax, [x0 x0], m + e*[-1 1], '-', 'Color', col, 'LineWidth', 1.5);
rng(1); jx = x0 + 0.6*w/2*(rand(numel(v), 1) - 0.5)*2;
for i = 1:numel(v)
    plot(ax, jx(i), v(i), 'o', 'MarkerSize', 4, 'MarkerFaceColor', local_mouseColor(animals{i}), 'MarkerEdgeColor', 'none');
end
end


function local_logTicks(ax)
yl = ylim(ax); c = [0.01 0.02 0.05 0.1 0.2 0.5 1 2 5 10 20 50 100 200 500];
c = c(log10(c) >= yl(1) & log10(c) <= yl(2));
yticks(ax, log10(c)); yticklabels(ax, arrayfun(@(v) num2str(v), c, 'UniformOutput', false));
end


function local_groupAxis(ax, labels)
xlim(ax, [0.4 numel(labels) + 0.6]); xticks(ax, 1:numel(labels)); xticklabels(ax, labels);
ax.TickDir = 'out'; ax.Box = 'off';
end


function local_label(ax, s)
text(ax, -0.08, 1.06, s, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 12, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
end


function yl = local_range(C)
v = cell2mat(cellfun(@(x) x(:), C(:), 'UniformOutput', false)); v = v(isfinite(v));
if isempty(v), yl = [0 1]; return; end
yl = [min(v) max(v)]; d = max(diff(yl), eps); yl = yl + [-0.05 0.05] * d;
end


function local_mouseLegend(fig, C)
a = unique(cellfun(@char, vertcat(C{:}), 'UniformOutput', false));
[~, o] = sort(cellfun(@local_mouseKey, a)); a = a(o);
ax = axes(fig, 'Position', [0.01 0.01 0.02 0.02], 'Visible', 'off'); hold(ax, 'on');
h = gobjects(numel(a), 1);
for i = 1:numel(a)
    h(i) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', local_mouseColor(a{i}), 'MarkerEdgeColor', 'none', 'MarkerSize', 5);
end
lgd = legend(ax, h, a, 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7, 'NumColumns', min(numel(a), 16), 'Interpreter', 'none');
lgd.Units = 'normalized'; lgd.Position = [0.05 0.005 0.9 0.06];
end


function c = local_mouseColor(a)
IPKR = {'CP4','CP5','CP7','CP8','CP9','CP12','CP13','CP15','CP16','CP17','CP18','CP19'};
PAL = [0.20 0.13 0.53; 0.53 0.80 0.93; 0.27 0.67 0.60; 0.07 0.47 0.20; 0.60 0.60 0.20; 0.87 0.80 0.47; ...
       0.80 0.40 0.47; 0.53 0.13 0.33; 0.67 0.27 0.60; 0.55 0.35 0.17; 0.95 0.55 0.75; 0.10 0.10 0.10];
GRY = [0.30 0.30 0.30; 0.50 0.50 0.50; 0.68 0.68 0.68; 0.82 0.82 0.82];
persistent ctrl
a = char(a);
k = find(strcmp(IPKR, a), 1);
if ~isempty(k), c = PAL(k, :); return; end
if isempty(ctrl), ctrl = {}; end
k = find(strcmp(ctrl, a), 1);
if isempty(k), ctrl{end+1} = a; k = numel(ctrl); end
c = GRY(1 + mod(k - 1, size(GRY, 1)), :);
end


function k = local_mouseKey(a)
t = regexp(a, '^CP(\d+)$', 'tokens', 'once');
if ~isempty(t), k = str2double(t{1}); else, k = 1000 + sum(double(a)); end
end


function e = local_sem(v)
v = v(isfinite(v)); e = NaN;
if numel(v) >= 2, e = std(v) / sqrt(numel(v)); end
end