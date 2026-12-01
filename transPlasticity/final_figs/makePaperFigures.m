%% makePaperFigures.m
% Data figures for TransPlasticity_JNeurosci_ephys (schematics are drawn separately).
% Reads stage caches only; nothing is recomputed from raw data. One local function per figure.
%   Figure 1  baseline, iPKR vs never-infused
%             a  per-cell firing rate (violins): WAKE PYR/INT, NREM PYR/INT, RIPPLE PYR/INT
%             b  the same six groups, one dot per session (session median), bar = mean +- SEM over sessions
%             c  ripple gain (PYR, INT), ripple duration, ripple peak frequency (sessions)
%             <- compareRateWindowsByCellType.mat (TS, US, OUTS)  [US needs the 2026-11-06 version: rerun 'rate']
%             <- compareRippleWindowsByCellType.mat (T, UP, OUT)    [T/UP: rerun 'engagement' if missing]
%             iPKR = BaseAll (every session before its own infusion); never-infused = Control.
%   Figure 2  NREM pyramidal firing after saline and ASV
%             a  Delta log10 NREM out-of-ripple rate vs each neuron's pre-infusion rate, infusion clock
%             b  the same, ConB1-end clock
%             c  log10(post/pre) of the NREM session median, 2-8 h after the session's own infusion
%                (every SAL vs every ASV session; p = order-adjusted LME, ASV - SAL)
%             a/b: mean +- SEM over animals as error bars, to FIG2_XMAX h after the anchor; stars = bins where
%                paired ASV - SAL differs, per-bin sign flip, UNCORRECTED (* .05, ** .01, *** .001);
%                the family-wise max-t p over the bins drawn is printed for the legend/text
%             <- rateDivergenceTiming.mat (S, EDG, O)   compareInfusionOrder.mat (LR, ani, cnd, grp, ord)
%   Figure 3  shared vs cell-specific change in ripple firing (y = a + bB*zB + bA*zA per session)
%             a  partial-residual plot, Delta log10 in-ripple rate (30 min before ConB1 -> first 30 min after)
%                minus bA*zA, against zB: slope = bB and intercept = a exactly (the session's own fit);
%                cells coloured by mouse, faint line = each session's fit, bold = mean a + mean bB * zB.
%                SAL | ASV
%             b  first 30 min: shared a (in-ripple, out-of-ripple), cell-specific bB (in-ripple, participation)
%             c  the same, 2-4 h after ConB1
%             bars = mean +- SEM over sessions, dots = sessions; p over each bar = mean > 0, sign flip over
%             animals; p over the bracket = SAL vs ASV, permutation over sessions
%             EXCLUSION (FIG3_OUT_SD, fixed rule, every panel): a session more than FIG3_OUT_SD robust SD
%             (1.4826 x MAD) from its arm's median for that term and window is left out of the bars, means,
%             p values and the 3a mean line; it is drawn hollow (3b/c) and listed in the printout
%             <- compareReactivation.mat (GN = per-session fits, gainS = per-cell values)
%   Figure 4  re-expression of the ConB1 (novel) template in later ripples: EV and REV
%             a  EV - REV in hourly bins after ConB1 (TC: every bin subsampled to the same ripple count);
%                mean +- SEM over animals; stars = > 0, sign flip over animals, uncorrected
%             b  first 30 min: EV and REV per session (joined), bars = mean +- SEM over sessions
%             c  the same, 2-4 h after ConB1 (all ripples in the block)
%             p over each arm = EV - REV > 0, sign flip over animals (never-infused: over sessions, since 3 mice
%             floor the animal-level p at 0.25); brackets = EV - REV between arms,
%             LME y ~ Group + (1|Animal) (SAL vs ASV, ASV vs never-infused)
%             <- compareReactivation.mat (T, LB, TC)
%   Figure 5  pair-coincidence excess after the novel exposure (ConB1 template), hour by hour (no decay fit)
%             a  excess A_b of exploration-correlated pairs in hourly bins after ConB1 (pair GLM, each bin
%                against the pre-exposure ripples); mean +- SEM over animals; stars = > 0, sign flip over
%                animals (never-infused: over sessions), uncorrected; layout as Figure 4a
%                thin bars along the top = windows of the calibrated greedy scan with p_cal < 0.05 (FIG5_WINDOWS)
%             b  the same with the home-cage template (state control; FIG5_HC)
%             <- pairCoincidenceGLM.mat (R.ts, R.last; R.ts from the 2026-11-07 version: rerun 'pairCoincidenceGLM')
%   Figure 6  re-expression of novel-environment coordination on return (B2, ~5.5 h after B1)
%             a  similarity between exposures: Fisher z of the across-pair correlation of 100-ms partial
%                correlations (raw), mean over animals; SAL | ASV; B1-B2 and A1-B2 outlined
%             b  z(B1,B2) and z(A1,B2) per session (joined), bars = mean +- SEM over animals;
%                p over each arm = z(B1,B2) - z(A1,B2) > 0, sign flip over animals; bracket = ASV - SAL, paired
%                sign flip over the animals with both arms
%             c  b_B (six-pair fit: B1-B2 beyond elapsed time), dots = sessions, bars = mean +- SEM over
%                animals; p over each bar = > 0; bracket as in b
%             d  per-pair change relative to sampling noise (observed / expected median |change|), novel
%                B1 -> B2 and familiar A1 -> A2 per session (joined); dashed line = 1 (change within noise);
%                stars = ratio > 1, sign flip over animals; bracket = ASV - SAL on B1 -> B2, paired
%             <- crossExposureCovariance.mat (T, Res)
%   Figure R  reactivation, assembled from panels of Figures 2-5 (each panel is drawn by its own figure
%             function, then its axes are copied here; numbers print as for the source figures)
%             top     a  NREM pyramidal rate after ConB1 (2b)
%                     b, c  partial-residual plots, SAL | ASV (3a)
%                     d, e  cell-specific b_B, in-ripple, first 30 min | 2-4 h (3b | 3c)
%             bottom  f  EV - REV by hour after ConB1 (4a)
%                     g, h  EV and REV, first 30 min | 2-4 h (4b | 4c)
%                     i  pair-coincidence excess by hour (5a)
% Colours: one fixed colour per mouse for every figure (local_mouseColor); never-infused mice in greys.
% Arms: SAL blue, ASV orange; cohorts: iPKR dark, never-infused grey.
% Statistics shown are the ones the text reports; each panel's numbers are also printed.

CACHE_ROOT = 'D:\ky-tempwd\syncCache';
CACHE_ROOT = 'C:\Users\samckenzie\syncCache';
if exist('SHARED', 'var'), CACHE_ROOT = SHARED.cacheRoot; end
FIGS    = {'fig1', 'fig2', 'fig3', 'fig4', 'fig5', 'fig6', 'figR'};  % subset to rebuild
FIGS = {'fig1'};
OUT_DIR = fullfile(CACHE_ROOT, 'paperFigures');
FIG2_SAL = 'SAL';                   % panel 2c saline bar: 'SAL' (every saline session) | 'SAL1' (first saline infusions)
FIG2_XMAX = 4;                      % h shown after each anchor in panels 2a/b
FIG3_OUT_SD = 5;                    % Figure 3 (and R): sessions > this many robust SD from their arm's median are
                                    % excluded from bars, means and p (drawn hollow, listed); Inf = keep all
FIG5_HC = true;                     % panel 5b: home-cage template (state control)
FIG5_WINDOWS = true;                % greedy-scan windows along the top of 5a
if ~exist(OUT_DIR, 'dir'), mkdir(OUT_DIR); end

for f = FIGS
    fprintf('\n==================== %s ====================\n', f{1});
    switch f{1}
        case 'fig1', local_fig1(CACHE_ROOT, OUT_DIR);
        case 'fig2', local_fig2(CACHE_ROOT, OUT_DIR, FIG2_SAL, FIG2_XMAX);
        case 'fig3', local_fig3(CACHE_ROOT, OUT_DIR, FIG3_OUT_SD);
        case 'fig4', local_fig4(CACHE_ROOT, OUT_DIR);
        case 'fig5', local_fig5(CACHE_ROOT, OUT_DIR, FIG5_HC, FIG5_WINDOWS);
        case 'fig6', local_fig6(CACHE_ROOT, OUT_DIR);
        case 'figR', local_figR(CACHE_ROOT, OUT_DIR, FIG2_SAL, FIG2_XMAX, FIG5_WINDOWS, FIG3_OUT_SD);
        otherwise, warning('mpf:fig', 'unknown figure %s', f{1});
    end
end


%% =============================================================================================
%  Figure 1
%% =============================================================================================
function local_fig1(cacheRoot, outDir)
R = load(fullfile(cacheRoot, 'compareRateWindowsByCellType.mat'));
if ~isfield(R, 'US'), error('mpf:US', ['compareRateWindowsByCellType.mat has no US (per-cell state rates). ' ...
        'Rerun runAllAnalyses with ONLY = {''compareRateWindowsByCellType''}.']); end
P = load(fullfile(cacheRoot, 'compareRippleWindowsByCellType.mat'));
if ~isfield(P, 'T') || ~isfield(P, 'UP'), error('mpf:T', ['compareRippleWindowsByCellType.mat has no T/UP. ' ...
        'Rerun runAllAnalyses with ONLY = {''compareRippleWindowsByCellType''}.']); end
COH = {'BaseAll', 'Control'}; CNAME = {'iPKR', 'never-infused'};
CC  = [0.15 0.15 0.15; 0.62 0.62 0.62];
iCB = 11;                                   % column of 'C-Base' in the stage's p-value vectors
TS = R.TS; T = P.T;

% six groups: {label, source, state, stratum}
GR = {'WAKE PYR','rate','WAKE','PYR'; 'WAKE INT','rate','WAKE','INT'; 'NREM PYR','rate','NREM','PYR'; ...
      'NREM INT','rate','NREM','INT'; 'RIPPLE PYR','rip','','PYR'; 'RIPPLE INT','rip','','INT'};
nG = size(GR, 1);
cellV = cell(nG, 2); sesV = cell(nG, 2); sesA = cell(nG, 2); pG = nan(nG, 1);
for g = 1:nG
    for c = 1:2
        if strcmp(GR{g,2}, 'rate')
            k = find(strcmp(TS.Group, COH{c}) & strcmp(TS.State, GR{g,3}));
            x = []; for r = k(:)', u = R.US{r}; if isempty(u), continue; end
                x = [x; u.rate(u.(GR{g,4}) & u.rate > 0)]; end %#ok<AGROW>
            v = log10(TS.(['rate_' GR{g,4}])(k));
            a = TS.Animal(k);
        else
            k = find(strcmp(T.Group, COH{c}));
            x = []; for r = k(:)', u = P.UP{r}; if isempty(u), continue; end
                x = [x; u.rRip(u.(GR{g,4}) & u.rRip > 0)]; end %#ok<AGROW>
            v = log10(T.(['rRip_' GR{g,4}])(k));
            a = T.Animal(k);
        end
        ok = isfinite(v);
        cellV{g,c} = log10(x); sesV{g,c} = v(ok); sesA{g,c} = a(ok);
    end
    if strcmp(GR{g,2}, 'rate'), pG(g) = R.OUTS.(GR{g,3}).(['rate_' GR{g,4}]).pLME(iCB);
    else,                       pG(g) = P.OUT.(['rRip_' GR{g,4}]).pLME(iCB); end
end

% ripple panel c: gain (log10), duration (ms), peak frequency (Hz)
RC = {'gain PYR', 'gain_PYR', 'log'; 'gain INT', 'gain_INT', 'log'; 'duration', 'logDur', 'dur'; 'peak frequency', 'freq', 'lin'};
rcV = cell(size(RC, 1), 2); rcA = rcV; pR = nan(size(RC, 1), 1);
for j = 1:size(RC, 1)
    for c = 1:2
        k = strcmp(T.Group, COH{c});
        y = T.(RC{j,2})(k);
        switch RC{j,3}
            case 'log', y = log10(y);
            case 'dur', y = 1000 * exp(y);              % logDur = session mean of log(duration in s)
        end
        ok = isfinite(y); rcV{j,c} = y(ok); a = T.Animal(k); rcA{j,c} = a(ok);
    end
    pR(j) = P.OUT.(RC{j,2}).pLME(iCB);
end

% ---- print ----
fprintf('Figure 1. iPKR = BaseAll, never-infused = Control. cells = unit-sessions; rate axis log10 Hz\n');
fprintf('%-12s %22s %22s %8s %10s\n', 'group', 'iPKR cells / sessions', 'never cells / sessions', 'LME p', 'geo-means');
for g = 1:nG
    fprintf('%-12s %10d / %-10d %10d / %-10d %8.3f %5.2f vs %.2f Hz\n', GR{g,1}, numel(cellV{g,1}), numel(sesV{g,1}), ...
        numel(cellV{g,2}), numel(sesV{g,2}), pG(g), 10^mean(sesV{g,1}), 10^mean(sesV{g,2}));
end
for j = 1:size(RC, 1)
    m = cellfun(@mean, rcV(j,:)); if strcmp(RC{j,3}, 'log'), m = 10.^m; end
    fprintf('%-14s %6.2f vs %6.2f  (sessions %d / %d)  LME p %.3f\n', RC{j,1}, m(1), m(2), numel(rcV{j,1}), numel(rcV{j,2}), pR(j));
end

% ---- draw ----
fig = figure('Color', 'w', 'Position', [40 40 1150 900], 'Name', 'Figure 1');
set(fig, 'DefaultTextInterpreter', 'tex', 'DefaultAxesTickLabelInterpreter', 'tex', 'DefaultLegendInterpreter', 'tex');
tl = tiledlayout(fig, 3, 4, 'TileSpacing', 'compact', 'Padding', 'compact'); tl.OuterPosition = [0 0.05 1 0.92];
off = [-0.2 0.2];
% a: violins
ax = nexttile(tl, 1, [1 4]); hold(ax, 'on');
for g = 1:nG
    for c = 1:2, local_violin(ax, g + off(c), cellV{g,c}, 0.18, CC(c,:)); end
end
local_logTicks(ax, 'Hz'); local_groupAxis(ax, GR(:,1));
ylabel(ax, 'firing rate (Hz)'); local_label(ax, 'a');
lg = gobjects(1, 2);
for c = 1:2, lg(c) = patch(ax, NaN, NaN, CC(c,:), 'EdgeColor', 'none', 'FaceAlpha', 0.45); end
legend(ax, lg, CNAME, 'Box', 'off', 'Location', 'northwest');
% b: session bars
ax = nexttile(tl, 5, [1 4]); hold(ax, 'on');
yl = local_range([sesV(:); {log10(0.1)}]);
for g = 1:nG
    for c = 1:2, local_barDots(ax, g + off(c), sesV{g,c}, sesA{g,c}, CC(c,:), yl(1), 0.32); end
    local_p(ax, g, max([sesV{g,1}; sesV{g,2}]), pG(g));
end
ylim(ax, yl + [0 0.12*diff(yl)]); local_logTicks(ax, 'Hz'); local_groupAxis(ax, GR(:,1));
ylabel(ax, 'session median (Hz)'); local_label(ax, 'b');
% c: ripple gain and ripple properties
tiles = {9, [1 2]; 11, [1 1]; 12, [1 1]};
grpC  = {[1 2], 'in-ripple / whole-recording rate', 'log'; 3, 'ripple duration (ms)', 'lin'; 4, 'peak frequency (Hz)', 'lin'};
for t = 1:3
    ax = nexttile(tl, tiles{t,1}, tiles{t,2}); hold(ax, 'on');
    js = grpC{t,1};
    yl = local_range(reshape(rcV(js,:), [], 1));
    for q = 1:numel(js)
        for c = 1:2, local_barDots(ax, q + off(c), rcV{js(q),c}, rcA{js(q),c}, CC(c,:), yl(1), 0.32); end
        local_p(ax, q, max([rcV{js(q),1}; rcV{js(q),2}]), pR(js(q)));
    end
    ylim(ax, yl + [0 0.12*diff(yl)]); local_groupAxis(ax, RC(js,1));
    if strcmp(grpC{t,3}, 'log'), local_logTicks(ax, ''); end
    ylabel(ax, grpC{t,2});
    if t == 1, local_label(ax, 'c'); end
end
local_mouseLegend(fig, [sesA(:); rcA(:)]);
exportgraphics(fig, fullfile(outDir, 'Figure1.pdf'), 'ContentType', 'vector');
fprintf('wrote %s\n', fullfile(outDir, 'Figure1.pdf'));
end


%% =============================================================================================
%  Figure 2
%% =============================================================================================
function H = local_fig2(cacheRoot, outDir, salGroup, xMax)
D = load(fullfile(cacheRoot, 'rateDivergenceTiming.mat'));
Q = load(fullfile(cacheRoot, 'compareInfusionOrder.mat'));
AC = struct('SAL', [0.16 0.44 0.78], 'ASV', [0.84 0.30 0.12]);
MIN_AN = 3;                                  % animals a bin needs to be drawn
S = D.S; iP = find(strcmp(D.STRAT, 'PYR'));
grp = {S.Group}'; ani = {S.Animal}'; gap = [S.gapH]';

fig = figure('Color', 'w', 'Position', [40 40 1250 430], 'Name', 'Figure 2');
set(fig, 'DefaultTextInterpreter', 'tex', 'DefaultAxesTickLabelInterpreter', 'tex', 'DefaultLegendInterpreter', 'tex');
tl = tiledlayout(fig, 4, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); tl.OuterPosition = [0 0.08 1 0.88];
CLK = {'inf', 'h since infusion'; 'B1', 'h since end of ConB1'};
fprintf('Figure 2a/b. NREM out-of-ripple PYR, Delta log10 vs pre-infusion; mean +- SEM over animals (animal = mean of its sessions)\n');
for c = 1:2
    e = D.EDG.(CLK{c,1}); ctr = e(1:end-1) + diff(e)/2;
    Y = cell2mat(arrayfun(@(x) x.D.full.(CLK{c,1})(iP, :), S(:), 'UniformOutput', false));
    ax = nexttile(tl, c, [3 1]); hold(ax, 'on');
    axN = nexttile(tl, 9 + c); hold(axN, 'on');
    inX = ctr <= xMax;
    if c == 1                                % ConB1 timing across sessions: median (dashed); IQR printed
        qg = quantile(gap, [0.25 0.5 0.75]);
        xline(ax, qg(2), '--', 'Color', [0.3 0.3 0.3], 'HandleVisibility', 'off');
        fprintf('  ConB1 ends %.2f h after infusion (IQR %.2f-%.2f, %d sessions)\n', qg(2), qg(1), qg(3), numel(gap));
    end
    yAll = []; top = -Inf(1, numel(ctr)); okArm = true(1, numel(ctr));
    for g = {'SAL', 'ASV'}
        k = strcmp(grp, g{1}); ua = unique(ani(k));
        X = nan(numel(ua), size(Y, 2));
        for q = 1:numel(ua), X(q, :) = mean(Y(k & strcmp(ani, ua{q}), :), 1, 'omitnan'); end
        n = sum(isfinite(X), 1); mu = mean(X, 1, 'omitnan');
        se = std(X, 0, 1, 'omitnan') ./ sqrt(max(n, 1));
        ok = n >= MIN_AN & inX;
        local_errLine(ax, ctr, mu, se, ok, AC.(g{1}));
        plot(axN, ctr(inX), n(inX), '-', 'Color', AC.(g{1}), 'LineWidth', 1.2);
        yAll = [yAll, mu(ok) + se(ok), mu(ok) - se(ok)]; %#ok<AGROW>
        top = max(top, mu + se); okArm = okArm & ok;
        fprintf('  %-4s %-3s %d animals, %d sessions; bins drawn %d of %d (to %g h)\n', CLK{c,1}, g{1}, numel(ua), sum(k), sum(ok), sum(inX), xMax);
    end
    % ASV vs SAL per bin: paired ASV - SAL over animals with both arms, exact sign flip per bin.
    % Stars use the per-bin p (uncorrected); the family-wise max-t p over the bins drawn is printed alongside.
    [dP, uaP] = local_armDiff(Y, grp, ani);
    fam = okArm & sum(isfinite(dP), 1) >= MIN_AN;
    pc = nan(1, numel(ctr)); pr = pc; tt = pc;
    if any(fam), [pc(fam), tt(fam), pr(fam)] = local_maxT(dP(:, fam)); end
    if ~isempty(yAll)
        yl = [min(yAll) max(yAll)]; pad = 0.08 * max(diff(yl), 0.05);
        for b = find(pr < 0.05)                 % stars on the per-bin (uncorrected) p
            text(ax, ctr(b), top(b) + pad, local_stars(pr(b)), 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'baseline', 'FontSize', 11);
        end
        yl = yl + [-1.25 2.5] * pad; ylim(ax, yl);
    end
    fprintf('  %-4s ASV - SAL per bin (%d animals with both arms; stars = uncorrected p; p_fw = max-t over %d bins shown)\n', ...
        CLK{c,1}, numel(uaP), sum(fam));
    for b = find(fam)
        fprintf('     %+5.2f h  d = %+.3f  t = %+5.2f  p = %.3f  p_fw = %.3f  n = %d %s\n', ctr(b), mean(dP(:, b), 'omitnan'), ...
            tt(b), pr(b), pc(b), sum(isfinite(dP(:, b))), local_stars(pr(b)));
    end
    xlim(ax, [e(1) xMax]); xlim(axN, [e(1) xMax]);
    yline(ax, 0, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    xline(ax, 0, '-', 'Color', [0 0 0], 'LineWidth', 1, 'HandleVisibility', 'off');
    yline(axN, MIN_AN, ':', 'Color', [0.4 0.4 0.4]);
    ax.XTickLabel = {}; xlabel(axN, CLK{c,2}); ylabel(axN, 'animals');
    ylabel(ax, '\Deltalog_{10} NREM rate');
    if c == 1, legend(ax, {'SAL', 'ASV'}, 'Box', 'off', 'Location', 'northwest'); end
    local_label(ax, char('a' + c - 1));
    H.(char('a' + c - 1)) = ax;
end

% c: 2-8 h log10(post/pre) of the NREM session median, per session
iS = find(strcmp(Q.STATES, 'NREM')); iM = find(strcmp(Q.MET, 'PYR'));
x = Q.LR(:, iS, iM); ani2 = Q.ani(:); cnd2 = Q.cnd(:); grp2 = Q.grp(:);
kS = isfinite(x) & strcmp(cnd2, 'SAL'); if strcmp(salGroup, 'SAL1'), kS = kS & strcmp(grp2, 'SAL1'); end
kA = isfinite(x) & strcmp(cnd2, 'ASV');
ax = nexttile(tl, 3, [4 1]); hold(ax, 'on');
K = {kS, kA}; nm = {'SAL', 'ASV'}; mA = cell(1, 2);
yl = local_range({x(kS | kA); 0});
for j = 1:2
    mA{j} = local_animalMeans(x(K{j}), ani2(K{j}));
    local_barDots(ax, j, x(K{j}), ani2(K{j}), AC.(nm{j}), 0, 0.5, mA{j});
end
yline(ax, 0, '-', 'Color', [0 0 0]);
% order-adjusted ASV - SAL over every SAL and ASV session (the text's difference), and the plotted pair
kk = isfinite(x) & ismember(cnd2, {'SAL', 'ASV'});
Tm = table(x(kk), categorical(cnd2(kk), {'SAL', 'ASV'}), Q.ord(kk), categorical(ani2(kk)), 'VariableNames', {'LR', 'Drug', 'Ord', 'Animal'});
[bO, sO, pO] = local_lmeCoef(Tm, 'LR ~ Drug + Ord + (1|Animal)', 'Drug_ASV');
kk = kS | kA;
Tp = table(x(kk), categorical(cnd2(kk), {'SAL', 'ASV'}), categorical(ani2(kk)), 'VariableNames', {'LR', 'Drug', 'Animal'});
[bP, sP, pP] = local_lmeCoef(Tp, 'LR ~ Drug + (1|Animal)', 'Drug_ASV');
ylim(ax, yl + [0 0.15*diff(yl)]); xlim(ax, [0.4 2.6]);
xticks(ax, 1:2); xticklabels(ax, {sprintf('%s (%d)', strrep(salGroup, 'SAL1', 'first SAL'), sum(kS)), sprintf('ASV (%d)', sum(kA))});
local_p(ax, 1.5, max(x(kk)), pO);
ylabel(ax, 'log_{10}(2-8 h / pre-infusion), NREM PYR');
local_label(ax, 'c');
fprintf('Figure 2c. NREM PYR log10(post/pre); bar = mean +- SEM over animals, dots = sessions\n');
fprintf('  %-9s %+.3f +- %.3f (%d sessions, %d animals)\n', salGroup, mean(mA{1}), local_sem(mA{1}), sum(kS), numel(mA{1}));
fprintf('  %-9s %+.3f +- %.3f (%d sessions, %d animals)\n', 'ASV', mean(mA{2}), local_sem(mA{2}), sum(kA), numel(mA{2}));
fprintf('  order-adjusted ASV - SAL (all SAL + ASV sessions, n = %d): %+.3f +- %.3f, p = %.3f  <- shown\n', height(Tm), bO, sO, pO);
fprintf('  plotted pair, LME ~ Drug + (1|Animal):                 %+.3f +- %.3f, p = %.3f\n', bP, sP, pP);
local_mouseLegend(fig, {ani2(kS | kA)});
H.fig = fig;
if isempty(outDir), return; end
exportgraphics(fig, fullfile(outDir, 'Figure2.pdf'), 'ContentType', 'vector');
fprintf('wrote %s\n', fullfile(outDir, 'Figure2.pdf'));
end


%% =============================================================================================
%  Figure 3
%% =============================================================================================
function H = local_fig3(cacheRoot, outDir, outSD)
if nargin < 3, outSD = Inf; end
R = load(fullfile(cacheRoot, 'compareReactivation.mat'), 'GN', 'gainS');
GN = R.GN; gainS = R.gainS;
ARM = {'SAL', 'ASV'};
AC = [0.16 0.44 0.78; 0.84 0.30 0.12];
MIN_SPK = 10; MIN_CELLS = 8;                 % as GAIN_MIN_SPK / GAIN_MIN_CELLS in compareReactivation.m
NPERM = 1e4;

fig = figure('Color', 'w', 'Position', [40 40 1150 900], 'Name', 'Figure 3');
set(fig, 'DefaultTextInterpreter', 'tex', 'DefaultAxesTickLabelInterpreter', 'tex', 'DefaultLegendInterpreter', 'tex');
tl = tiledlayout(fig, 3, 6, 'TileSpacing', 'compact', 'Padding', 'compact'); tl.OuterPosition = [0 0.05 1 0.92];

% ---- a: partial-residual plots, preB -> early, in-ripple rate ----
fprintf('Figure 3a. Delta log10 in-ripple rate (preB -> first 30 min) - bA*zA vs zB, per-session fits\n');
axA = gobjects(1, 2); yAll = [];
for j = 1:2
    ax = nexttile(tl, 1 + 3*(j-1), [1 3]); hold(ax, 'on'); axA(j) = ax;
    k = find(strcmp(gainS(:,1), ARM{j}));
    FT = struct('zB', {}, 'yp', {}, 'cf', {}, 'q', {});
    for q = k(:)'
        U = gainS{q,4};
        ok = U.PYR & U.preB_n >= MIN_SPK & U.early_n >= MIN_SPK & isfinite(U.rA) & isfinite(U.rB);
        if sum(ok) < MIN_CELLS, continue; end
        zB = zscore(log10(U.rB(ok) + 0.01)); zA = zscore(log10(U.rA(ok) + 0.01));
        y = U.early_lrip(ok) - U.preB_lrip(ok);
        kk = isfinite(y);
        if sum(kk) < MIN_CELLS, continue; end
        zB = zB(kk); zA = zA(kk); y = y(kk);
        cf = [ones(numel(y), 1), zB, zA] \ y;            % identical to the GN fit
        FT(end+1) = struct('zB', zB, 'yp', y - cf(3) * zA, 'cf', cf, 'q', q); %#ok<AGROW>   % partial residual
    end
    if isempty(FT), continue; end
    cfs = [FT.cf]; drop = local_outlier(cfs(1, :), outSD) | local_outlier(cfs(2, :), outSD);
    for f = find(drop), fprintf('  3a %-4s excluded (> %g robust SD in a or b_B): %s  a %+.3f  b_B %+.3f\n', ARM{j}, outSD, ...
            gainS{FT(f).q, 2}, FT(f).cf(1), FT(f).cf(2)); end
    A_ = []; B_ = []; nC = 0;
    for f = find(~drop)
        zB = FT(f).zB; yp = FT(f).yp; cf = FT(f).cf;
        scatter(ax, zB, yp, 6, repmat(local_mouseColor(gainS{FT(f).q,2}), numel(zB), 1), 'filled', ...
            'MarkerFaceAlpha', 0.45, 'MarkerEdgeColor', 'none');
        xx = [min(zB) max(zB)];
        plot(ax, xx, cf(1) + cf(2) * xx, '-', 'Color', [AC(j,:) 0.45], 'LineWidth', 0.8);
        A_(end+1) = cf(1); B_(end+1) = cf(2); nC = nC + numel(yp); yAll = [yAll; yp]; %#ok<AGROW>
    end
    if ~isempty(A_)
        xx = [-2.5 2.5];
        plot(ax, xx, mean(A_) + mean(B_) * xx, '-', 'Color', AC(j,:), 'LineWidth', 2.5);
        text(ax, 0.03, 0.97, sprintf('a = %+.3f, b_B = %+.3f\n%d sessions, %d cells', mean(A_), mean(B_), numel(A_), nC), ...
            'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', 8);
    end
    fprintf('  %-8s a %+.3f +- %.3f | bB %+.3f +- %.3f | %d sessions, %d cells\n', ARM{j}, mean(A_), local_sem(A_(:)), ...
        mean(B_), local_sem(B_(:)), numel(A_), nC);
    xline(ax, 0, ':', 'Color', [0.4 0.4 0.4]); yline(ax, 0, ':', 'Color', [0.4 0.4 0.4]);
    xlabel(ax, 'ConB1 activity (z)'); title(ax, ARM{j}, 'FontWeight', 'normal');
    if j == 1, ylabel(ax, {'\Deltalog_{10} in-ripple rate', '(ConA1 term removed)'}); local_label(ax, 'a'); end
end
if ~isempty(yAll)
    yl = quantile(yAll, [0.005 0.995]); yl = yl + [-0.05 0.05] * diff(yl);
    for j = 1:2, ylim(axA(j), yl); xlim(axA(j), [-3 3]); end
end

% ---- b, c: session terms ----
% p above each bar = mean > 0, exact sign flip over animal means (as in the text);
% p above the bracket = SAL vs ASV, permutation over sessions
TERMS = {'a', 'lrip', 'shared, in-ripple'; 'a', 'lout', 'shared, out-of-ripple'; ...
         'bB', 'lrip', 'cell-specific, in-ripple'; 'bB', 'xp', 'cell-specific, participation'};
AXG = {[1 2], 'shared change (\Deltalog_{10} rate)'; 3, 'b_B (\Deltalog_{10} rate per SD)'; 4, 'b_B (\Deltafraction of ripples per SD)'};
POST = {'early', 'first 30 min'; 'late', '2-4 h'};
w = 0.32; off = [-0.18 0.18];
for r = 1:2
    fprintf('Figure 3%s. %s after ConB1 (base = 30 min before ConB1); mean +- SEM over sessions\n', char('a' + r), POST{r,2});
    for t = 1:size(AXG, 1)
        ax = nexttile(tl, 6*r + 1 + 2*(t-1), [1 2]); hold(ax, 'on');
        js = AXG{t,1}; V = cell(numel(js), 2); An = V; Vx = V; p0 = nan(numel(js), 2); pp = nan(numel(js), 1);
        for q = 1:numel(js)
            tr = TERMS(js(q), :);
            for j = 1:2
                k = strcmp(GN.Group, ARM{j}) & strcmp(GN.Base, 'preB') & strcmp(GN.Post, POST{r,1}) & strcmp(GN.Y, tr{2});
                v = GN.(tr{1})(k); a = GN.Animal(k); ok = isfinite(v);
                v = v(ok); a = a(ok);
                sn = GN.Session(k); nc = GN.nCells(k); sn = sn(ok); nc = nc(ok);
                [drop, rz] = local_outlier(v, outSD);
                for o = find(abs(rz) > 3 | drop)'             % flagged > 3 robust SD; excluded > outSD
                    fprintf('      %s %-4s %+.3f (%+.1f robust SD)  %s  (%s, %d cells)\n', local_ifc(drop(o), 'EXCLUDED', 'outlier '), ...
                        ARM{j}, v(o), rz(o), sn{o}, a{o}, nc(o));
                end
                V{q,j} = v(~drop); An{q,j} = a(~drop); Vx{q,j} = v(drop);
                am = local_animalMeans(V{q,j}, An{q,j}); p0(q,j) = local_flip(am);
                fprintf('  %-30s %-4s %+.3f +- %.3f (%d sessions, %d animals) | vs 0: sign flip over animals p = %.3f\n', ...
                    tr{3}, ARM{j}, mean(V{q,j}), local_sem(V{q,j}), numel(V{q,j}), numel(am), p0(q,j));
            end
            if numel(V{q,1}) >= 2 && numel(V{q,2}) >= 2, pp(q) = permtest(V{q,1}, V{q,2}, NPERM); end
            fprintf('  %-30s SAL vs ASV: permutation over sessions p = %.3f\n', tr{3}, pp(q));
        end
        yl = local_range([V(:); Vx(:); {0}]); h = diff(yl);
        for q = 1:numel(js)
            for j = 1:2
                local_barDots(ax, q + off(j), V{q,j}, An{q,j}, AC(j,:), 0, w);
                if ~isempty(Vx{q,j})                          % excluded sessions: hollow, not in the bar or p
                    plot(ax, q + off(j) + zeros(size(Vx{q,j})), Vx{q,j}, 'o', 'MarkerSize', 4, ...
                        'MarkerFaceColor', 'none', 'MarkerEdgeColor', AC(j,:), 'LineWidth', 0.8);
                end
                top = max([V{q,j}; 0]);
                local_p(ax, q + off(j), top + 0.03*h, p0(q,j));
            end
            yb = max([V{q,1}; V{q,2}; 0]) + 0.13*h;
            plot(ax, q + off([1 1 2 2]), yb - [0.02 0 0 0.02]*h, '-', 'Color', [0 0 0], 'LineWidth', 0.6);
            local_p(ax, q, yb + 0.01*h, pp(q));
        end
        yline(ax, 0, '-', 'Color', [0 0 0]);
        local_groupAxis(ax, TERMS(js, 3));
        ylim(ax, yl + [0 0.25*h]);
        ylim([-.15 .8])
        ylabel(ax, AXG{t,2});
        if t == 1, local_label(ax, char('a' + r)); end
        title(ax, POST{r,2}, 'FontWeight', 'normal');
        H.(sprintf('%s%d', char('a' + r), t)) = ax;          % b1 (shared), b2 (b_B in-ripple), b3, c1 ...
        if r == 1 && t == 1
            hh = gobjects(1, 2);
            for j = 1:2, hh(j) = patch(ax, NaN, NaN, AC(j,:), 'FaceAlpha', 0.25, 'EdgeColor', AC(j,:)); end
            legend(ax, hh, ARM, 'Box', 'off', 'Location', 'northeast');
        end
    end
end
H.aSAL = axA(1); H.aASV = axA(2);
local_mouseLegend(fig, {unique(GN.Animal(ismember(GN.Group, ARM)))});
H.fig = fig;
if isempty(outDir), return; end
exportgraphics(fig, fullfile(outDir, 'Figure3.pdf'), 'ContentType', 'vector');
fprintf('wrote %s\n', fullfile(outDir, 'Figure3.pdf'));
end


function [drop, rz] = local_outlier(v, k)
% robust z from the median and 1.4826 x MAD of v; drop = |rz| > k (k = Inf keeps all)
md = median(v(:), 'omitnan'); sc = 1.4826 * median(abs(v(:) - md), 'omitnan');
rz = (v - md) / max(sc, eps); drop = isfinite(rz) & abs(rz) > k;       % same shape as v
end


function p = local_flip(d)
% exact two-sided sign flip on the mean (up to 14 values), else 1e4 random flips
d = d(isfinite(d)); n = numel(d); p = NaN;
if n < 2, return; end
obs = abs(mean(d));
if n <= 14
    Sg = 2*(dec2bin(0:2^n - 1, n) == '1') - 1; p = mean(abs(Sg*d(:)/n) >= obs - 1e-12);
else
    nul = arrayfun(@(k) mean((2*(rand(n, 1) > 0.5) - 1) .* d(:)), 1:1e4); p = (1 + sum(abs(nul) >= obs)) / (1 + 1e4);
end
end


%% =============================================================================================
%  Figure 4
%% =============================================================================================
function H = local_fig4(cacheRoot, outDir)
R = load(fullfile(cacheRoot, 'compareReactivation.mat'), 'T', 'LB', 'TC');
ARM = {'SAL', 'ASV', 'Control'}; ANAME = {'SAL', 'ASV', 'never-infused'};
AC = [0.16 0.44 0.78; 0.84 0.30 0.12; 0.45 0.45 0.45];
TPL = 'ConB1';

fig = figure('Color', 'w', 'Position', [40 40 1300 430], 'Name', 'Figure 4');
set(fig, 'DefaultTextInterpreter', 'tex', 'DefaultAxesTickLabelInterpreter', 'tex', 'DefaultLegendInterpreter', 'tex');
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact'); tl.OuterPosition = [0 0.08 1 0.88];

% ---- a: EV - REV time course ----
ax = nexttile(tl, 1); hold(ax, 'on');
TC = R.TC(strcmp(R.TC.Template, TPL), :);
bins = unique(TC.Bin(isfinite(TC.Bin)))'; ctr = nan(size(bins));
for b = 1:numel(bins), ctr(b) = median(TC.tStart(TC.Bin == bins(b))) / 3600 + 0.5; end   % hourly bins, centre
dx = [-0.08 0 0.08];
fprintf('Figure 4a. EV - REV (%s template) by hour after ConB1; mean +- SEM over animals; p = > 0, sign flip over animals\n', TPL);
hL = gobjects(1, 3); yTop = -Inf; yBot = Inf; ST = {};
for j = 1:3
    mu = nan(size(bins)); se = mu; pz = mu; na = mu;
    for b = 1:numel(bins)
        k = strcmp(TC.Group, ARM{j}) & TC.Bin == bins(b) & isfinite(TC.dEV);
        am = local_animalMeans(TC.dEV(k), TC.Animal(k));
        na(b) = numel(am); mu(b) = mean(am); se(b) = local_sem(am);
        if strcmp(ARM{j}, 'Control'), pz(b) = local_flip(TC.dEV(k));     % 3 mice: animal floor is 0.25
        else,                         pz(b) = local_flip(am); end
        fprintf('  %-8s %.1f h  %+.3f +- %.3f  (%d sessions, %d animals)  p = %.3f %s\n', ARM{j}, ctr(b), mu(b), se(b), ...
            sum(k), na(b), pz(b), local_stars(pz(b)));
    end
    ok = na >= 2;
    hL(j) = errorbar(ax, ctr(ok) + dx(j), mu(ok), se(ok), '-o', 'Color', AC(j,:), 'MarkerFaceColor', AC(j,:), ...
        'MarkerSize', 4, 'LineWidth', 1.4, 'CapSize', 0);
    ST(end+1, :) = {ctr + dx(j), mu + se, pz, AC(j,:)}; %#ok<AGROW>
    yTop = max([yTop, mu(ok) + se(ok)]); yBot = min([yBot, mu(ok) - se(ok)]);
end
h = max(yTop - min(yBot, 0), eps);
for j = 1:3                                  % stars above each group's point
    for b = find(ST{j,3} < 0.05)
        text(ax, ST{j,1}(b), ST{j,2}(b) + 0.03*h, local_stars(ST{j,3}(b)), 'Color', ST{j,4}, ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline', 'FontSize', 10);
    end
end
yline(ax, 0, ':', 'Color', [0.4 0.4 0.4]);
ylim(ax, [min(yBot, 0) - 0.05*h, yTop + 0.15*h]); xlim(ax, [0 max(ctr) + 0.5]);
xlabel(ax, 'h since end of ConB1'); ylabel(ax, 'EV - REV');
legend(ax, hL, ANAME, 'Box', 'off', 'Location', 'northeast'); ax.TickDir = 'out'; ax.Box = 'off';
local_label(ax, 'a'); H.a = ax;

% ---- b, c: EV and REV per session ----
EARLY = R.T(strcmp(R.T.Context, TPL) & isfinite(R.T.EV) & isfinite(R.T.REV), :);
LATE  = R.LB(strcmp(R.LB.Template, TPL) & isfinite(R.LB.EV) & isfinite(R.LB.REV), :);
BLK = {EARLY, 'first 30 min'; LATE, '2-4 h'};
xo = [-0.17 0.17]; w = 0.3;
for r = 1:2
    D = BLK{r,1};
    ax = nexttile(tl, 1 + r); hold(ax, 'on');
    fprintf('Figure 4%s. %s after ConB1: EV and REV (mean +- SEM over sessions); EV - REV > 0 sign flip over animals\n', ...
        char('a' + r), BLK{r,2});
    yv = [D.EV; D.REV; 0]; yl = [min(yv) max(yv)]; h = diff(yl);
    for j = 1:3
        k = strcmp(D.Group, ARM{j});
        ev = D.EV(k); rv = D.REV(k); an = D.Animal(k);
        if isempty(ev), continue; end
        local_bar(ax, j + xo(1), ev, AC(j,:), 0.40, w);    % bars first, sessions on top
        local_bar(ax, j + xo(2), rv, AC(j,:), 0.10, w);
        for q = 1:numel(ev)                    % one line per session, EV -> REV
            c = local_mouseColor(an{q});
            plot(ax, j + xo, [ev(q) rv(q)], '-', 'Color', [c 0.6], 'LineWidth', 0.7);
            plot(ax, j + xo, [ev(q) rv(q)], 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'none');
        end
        am = local_animalMeans(ev - rv, an);
        if strcmp(ARM{j}, 'Control'), pz = local_flip(ev - rv);     % 3 mice: the animal-level floor is 2/8 = 0.25
        else,                         pz = local_flip(am); end
        local_p(ax, j, max([ev; rv]) + 0.04*h, pz);
        fprintf('  %-8s EV %.3f +- %.3f | REV %.3f +- %.3f | EV-REV %+.3f +- %.3f (%d sessions, %d > 0); %d of %d animals > 0, p = %.3f%s\n', ...
            ARM{j}, mean(ev), local_sem(ev), mean(rv), local_sem(rv), mean(ev - rv), local_sem(ev - rv), numel(ev), ...
            sum(ev - rv > 0), sum(am > 0), numel(am), pz, repmat(' (over sessions)', 1, strcmp(ARM{j}, 'Control')));
    end
    % between-arm EV - REV: LME y ~ Group + (1|Animal)
    PR = {'SAL', 'ASV', 0.20; 'ASV', 'Control', 0.32};
    for q = 1:size(PR, 1)
        k = ismember(D.Group, PR(q, 1:2));
        Tm = table(D.EV(k) - D.REV(k), categorical(D.Group(k), PR(q, 1:2)), categorical(D.Animal(k)), ...
            'VariableNames', {'y', 'Group', 'Animal'});
        [bb, ss, pp] = local_lmeCoef(Tm, 'y ~ Group + (1|Animal)', ['Group_' PR{q,2}]);
        xa = find(strcmp(ARM, PR{q,1})); xb = find(strcmp(ARM, PR{q,2}));
        yb = yl(2) + PR{q,3}*h;
        plot(ax, [xa xa xb xb], yb - [0.02 0 0 0.02]*h, '-', 'Color', [0 0 0], 'LineWidth', 0.6);
        local_p(ax, mean([xa xb]), yb + 0.01*h, pp);
        fprintf('  EV-REV %s - %s = %+.3f +- %.3f, LME p = %.3f\n', PR{q,2}, PR{q,1}, bb, ss, pp);
    end
    yline(ax, 0, '-', 'Color', [0 0 0]);
    xlim(ax, [0.4 3.6]); ylim(ax, [min(yl(1), 0), yl(2) + 0.45*h]);
    xticks(ax, reshape((1:3) + xo', 1, [])); xticklabels(ax, repmat({'EV', 'REV'}, 1, 3));
    yL = ax.YLim; yLab = yL(1) - 0.09*diff(yL);       % arm names under the EV / REV tick labels
    for j = 1:3, text(ax, j, yLab, ANAME{j}, 'HorizontalAlignment', 'center', 'Color', AC(j,:), ...
            'FontWeight', 'bold', 'VerticalAlignment', 'top', 'Clipping', 'off'); end
    ax.TickDir = 'out'; ax.Box = 'off';
    ylabel(ax, 'explained variance'); title(ax, BLK{r,2}, 'FontWeight', 'normal');
    local_label(ax, char('a' + r)); H.(char('a' + r)) = ax;
end
local_mouseLegend(fig, {EARLY.Animal; LATE.Animal; TC.Animal});
H.fig = fig;
if isempty(outDir), return; end
exportgraphics(fig, fullfile(outDir, 'Figure4.pdf'), 'ContentType', 'vector');
fprintf('wrote %s\n', fullfile(outDir, 'Figure4.pdf'));
end


function local_bar(ax, x0, v, col, alpha, w)
% bar = mean +- SEM of v (no dots; the caller draws them)
v = v(isfinite(v)); if isempty(v), return; end
m = mean(v); e = local_sem(v);
patch(ax, x0 + w/2*[-1 1 1 -1], [0 0 m m], col, 'FaceAlpha', alpha, 'EdgeColor', col, 'LineWidth', 1);
plot(ax, [x0 x0], m + e*[-1 1], '-', 'Color', col, 'LineWidth', 1.5);
end


%% =============================================================================================
%  Figure 5
%% =============================================================================================
function H = local_fig5(cacheRoot, outDir, showHC, showWin)
P = load(fullfile(cacheRoot, 'pairCoincidenceGLM.mat'), 'R');
R = P.R;
if ~isfield(R, 'ts'), error('mpf:ts', ['pairCoincidenceGLM.mat has no R.ts (hourly excess). ' ...
        'Rerun runAllAnalyses with ONLY = {''pairCoincidenceGLM''}.']); end
CTX = 'ConB1';
ARM = {'SAL', 'ASV', 'Control'}; ANAME = {'SAL', 'ASV', 'never-infused'};
AC = [0.16 0.44 0.78; 0.84 0.30 0.12; 0.45 0.45 0.45];
PAN = {'Aa', 'As', 'exploration template'; 'AHa', 'AHs', 'home-cage template (state control)'};
nP = 1 + logical(showHC);
dx = [-0.08 0 0.08];

fig = figure('Color', 'w', 'Position', [40 40 80 + 440*nP 430], 'Name', 'Figure 5');
set(fig, 'DefaultTextInterpreter', 'tex', 'DefaultAxesTickLabelInterpreter', 'tex', 'DefaultLegendInterpreter', 'tex');
tl = tiledlayout(fig, 1, nP, 'TileSpacing', 'compact', 'Padding', 'compact'); tl.OuterPosition = [0 0.08 1 0.88];
axs = gobjects(1, nP); ST = cell(1, nP); HL = cell(1, nP); yTop = -Inf; yBot = Inf; xMax = 0;
for pnl = 1:nP
    ax = nexttile(tl, pnl); hold(ax, 'on'); axs(pnl) = ax;
    fprintf('Figure 5%s. %s, %s: excess by hour after ConB1; mean +- SEM over animals; p = > 0, sign flip over animals\n', ...
        char('a' + pnl - 1), PAN{pnl, 3}, CTX);
    hL = gobjects(1, 3); ST{pnl} = {};
    for j = 1:3
        if ~isfield(R.ts.(CTX), ARM{j}), continue; end
        S = R.ts.(CTX).(ARM{j}); eb = S.edges; ctr = eb(1:end-1) + diff(eb)/2;
        Xa = S.(PAN{pnl, 1}); Xs = S.(PAN{pnl, 2});
        if strcmp(ARM{j}, 'Control'), Xt = Xs; else, Xt = Xa; end      % 3 mice: the animal-level floor is 0.25
        na = sum(isfinite(Xa), 1); ns = sum(isfinite(Xs), 1);
        mu = nan(size(ctr)); se = mu; pz = mu;
        for b = 1:numel(ctr)
            if na(b) == 0, continue; end
            mu(b) = mean(Xa(isfinite(Xa(:, b)), b)); se(b) = local_sem(Xa(:, b));
            pz(b) = local_flip(Xt(:, b));
            fprintf('  %-8s %.1f h  %+.4f +- %.4f  (%d sessions, %d animals)  p = %.3f %s\n', ARM{j}, ctr(b), mu(b), se(b), ...
                ns(b), na(b), pz(b), local_stars(pz(b)));
        end
        ok = na >= 2; pz(~ok) = NaN;
        hL(j) = errorbar(ax, ctr(ok) + dx(j), mu(ok), se(ok), '-o', 'Color', AC(j,:), 'MarkerFaceColor', AC(j,:), ...
            'MarkerSize', 4, 'LineWidth', 1.4, 'CapSize', 0);
        ST{pnl}(end+1, :) = {ctr + dx(j), mu + se, pz, AC(j,:)};
        yTop = max([yTop, mu(ok) + se(ok)]); yBot = min([yBot, mu(ok) - se(ok)]); xMax = max([xMax, ctr(ok) + 0.5]);
    end
    HL{pnl} = hL;
    if pnl == 1 && isfield(R.ts.(CTX), 'cmp')               % between arms, for the text
        cf = fieldnames(R.ts.(CTX).cmp);
        for q = 1:numel(cf)
            C = R.ts.(CTX).cmp.(cf{q});
            fprintf('  %s (LME on sessions): %s\n', strrep(cf{q}, '_', ' - '), strjoin(arrayfun(@(b) ...
                sprintf('%.1f h %+.4f p = %.3f', ctr(b), C.d(b), C.p(b)), find(isfinite(C.d)), 'UniformOutput', false), ' | '));
        end
    end
end
% ---- common y, stars, windows
h = max(yTop - min(yBot, 0), eps);
nW = 0;
if showWin && isfield(R, 'last') && isfield(R.last, CTX), nW = sum(isfield(R.last.(CTX), ARM)); end
yl = [min(yBot, 0) - 0.05*h, yTop + (0.15 + 0.08*nW)*h];
for pnl = 1:nP
    ax = axs(pnl);
    for r = 1:size(ST{pnl}, 1)
        for b = find(ST{pnl}{r, 3} < 0.05)
            text(ax, ST{pnl}{r, 1}(b), ST{pnl}{r, 2}(b) + 0.03*h, local_stars(ST{pnl}{r, 3}(b)), 'Color', ST{pnl}{r, 4}, ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'baseline', 'FontSize', 10);
        end
    end
    yline(ax, 0, ':', 'Color', [0.4 0.4 0.4]);
    ylim(ax, yl); xlim(ax, [0 max(xMax, 1)]);
    xlabel(ax, 'h since end of ConB1'); ylabel(ax, 'excess coincidence (log obs/exp per SD of c)');
    title(ax, PAN{pnl, 3}, 'FontWeight', 'normal');
    v = isgraphics(HL{pnl});
    legend(ax, HL{pnl}(v), ANAME(v), 'Box', 'off', 'Location', 'northeast'); ax.TickDir = 'out'; ax.Box = 'off';
    local_label(ax, char('a' + pnl - 1));
end
if nW > 0                                                    % greedy-scan windows (0.25 h bins) on panel a
    ax = axs(1); r = 0;
    fprintf('Figure 5a windows: calibrated greedy scan, %s, no drift term\n', CTX);
    for j = 1:3
        if ~isfield(R.last.(CTX), ARM{j}), continue; end
        r = r + 1;
        L = R.last.(CTX).(ARM{j}).nodrift; eb = L.edges; sg = L.seg; win = zeros(0, 3);
        for z = 1:size(sg, 1)
            if ~sg(z, 3), continue; end
            pc = local_calibWin(L.Au, L.Iu, sg(z, 1), 5);
            if pc < 0.05, win(end+1, :) = [eb(sg(z, 1)), eb(sg(z, 2) + 1), pc]; end %#ok<AGROW>
        end
        yb = yTop + (0.08 + 0.08 * (r - 1)) * h;
        if isempty(win)
            text(ax, 0.05, yb, sprintf('%s: none', ANAME{j}), 'Color', AC(j,:), 'FontSize', 8, 'VerticalAlignment', 'middle');
            fprintf('  %-8s no window with calibrated p < 0.05\n', ARM{j}); continue
        end
        for z = 1:size(win, 1)
            plot(ax, win(z, 1:2), [yb yb], '-', 'Color', AC(j,:), 'LineWidth', 3, 'HandleVisibility', 'off');
            plot(ax, win(z, [2 2]), yb + [-0.02 0.02]*h, '-', 'Color', [1 1 1], 'LineWidth', 1, 'HandleVisibility', 'off');
            fprintf('  %-8s window %.2f-%.2f h  p_cal = %.3f\n', ARM{j}, win(z, :));
        end
    end
end
H.a = axs(1); if nP > 1, H.b = axs(2); end
H.fig = fig;
if isempty(outDir), return; end
exportgraphics(fig, fullfile(outDir, 'Figure5.pdf'), 'ContentType', 'vector');
fprintf('wrote %s\n', fullfile(outDir, 'Figure5.pdf'));
end


function pc = local_calibWin(Au, Iu, b1, minU)
% calibrated p for a window starting at bin b1 (pairCoincidenceGLM local_calib): max-t over every
% window [b1, e], against the same maximum with each unit's sign flipped for all bins >= b1
n = size(Au, 1);
if n <= 12, S = double(dec2bin(0:2^n - 1) - '0') * 2 - 1;
else, S = sign(randn(4096, n)); S(S == 0) = 1; S(1, :) = 1; end
T0 = local_scanTwin(Au, Iu, b1, minU);
if ~isfinite(T0), pc = NaN; return; end
c = 0;
for q = 1:size(S, 1)
    Af = Au; Af(:, b1:end) = Af(:, b1:end) .* S(q, :)';
    c = c + (local_scanTwin(Af, Iu, b1, minU) >= T0 - 1e-12);
end
pc = c / size(S, 1);
end


function T = local_scanTwin(Au, Iu, b1, minU)
T = -Inf;
for e = b1:size(Au, 2)
    w = Iu(:, b1:e); a = Au(:, b1:e); w(~isfinite(a)) = 0; a(~isfinite(a)) = 0;
    sw = sum(w, 2); x = sum(a .* w, 2) ./ max(sw, eps); x = x(sw > 0);
    if numel(x) < minU, continue; end
    sd = std(x);
    if sd > 0, T = max(T, mean(x) / (sd / sqrt(numel(x)))); end
end
end


%% =============================================================================================
%  shared drawing
%% =============================================================================================
%  Figure 6
%% =============================================================================================
function local_fig6(cacheRoot, outDir)
L = load(fullfile(cacheRoot, 'crossExposureCovariance.mat'), 'T', 'Res');
T = L.T; Res = L.Res;
ARM = {'SAL', 'ASV'}; AC = [0.16 0.44 0.78; 0.84 0.30 0.12];
EXP = {'A1', 'B1', 'A2', 'B2'};
zf = @(R) atanh(max(min(R, 0.999), -0.999));

fig = figure('Color', 'w', 'Position', [40 40 1750 430], 'Name', 'Figure 6');
set(fig, 'DefaultTextInterpreter', 'tex', 'DefaultAxesTickLabelInterpreter', 'tex', 'DefaultLegendInterpreter', 'tex');
tl = tiledlayout(fig, 1, 5, 'TileSpacing', 'compact', 'Padding', 'compact'); tl.OuterPosition = [0 0.08 1 0.88];

% ---- per arm: session z matrices, b_B, B1-B2 ratio ----
D = struct();
for j = 1:2
    k = strcmp(T.Group, ARM{j});
    Zs = zf(cat(3, T.R{k}));
    D(j).Z = Zs; D(j).ani = T.Animal(k);
    D(j).zBB = squeeze(Zs(2, 4, :)); D(j).zAB = squeeze(Zs(1, 4, :));
    D(j).bB = Res.(ARM{j}).raw.bB; D(j).aniB = Res.(ARM{j}).raw.Animal;
    D(j).rat = Res.stab.(ARM{j}).B1B2_ratio; D(j).ratA = Res.stab.(ARM{j}).A1A2_ratio; D(j).aniR = Res.stab.(ARM{j}).Animal;
end

% ---- a: similarity matrices ----
M = cell(1, 2);
for j = 1:2
    [ua, ~, ai] = unique(D(j).ani); m = nan(4, 4, numel(ua));
    for q = 1:numel(ua), m(:, :, q) = mean(D(j).Z(:, :, ai == q), 3, 'omitnan'); end
    M{j} = mean(m, 3, 'omitnan');
end
L3 = @(m) m(2:4, 1:3) .* (tril(ones(3)) ./ tril(ones(3)));         % rows B1 A2 B2, cols A1 B1 A2
cl = [min(cellfun(@(m) min(L3(m), [], 'all'), M)), max(cellfun(@(m) max(L3(m), [], 'all'), M))];
cmap = [linspace(1, 0.10, 64)' linspace(1, 0.25, 64)' linspace(1, 0.45, 64)'];
fprintf('Figure 6a. similarity z (raw), mean over animals\n');
for j = 1:2
    ax = nexttile(tl, j); hold(ax, 'on');
    v = L3(M{j});
    imagesc(ax, 1:3, 1:3, v, 'AlphaData', isfinite(v)); colormap(ax, cmap); caxis(ax, cl);
    for r = 1:3
        for c = 1:r
            text(ax, c, r, sprintf('%.2f', v(r, c)), 'HorizontalAlignment', 'center', 'FontSize', 9, ...
                'Color', local_ifc(v(r, c) > mean(cl), [1 1 1], [0 0 0]));
        end
    end
    rectangle(ax, 'Position', [1.5 2.5 1 1], 'EdgeColor', AC(j,:), 'LineWidth', 2);      % B1-B2
    rectangle(ax, 'Position', [0.5 2.5 1 1], 'EdgeColor', [0 0 0], 'LineWidth', 1, 'LineStyle', '--');   % A1-B2
    set(ax, 'YDir', 'reverse', 'XTick', 1:3, 'XTickLabel', EXP(1:3), 'YTick', 1:3, 'YTickLabel', EXP(2:4), ...
        'TickLength', [0 0], 'Box', 'off'); axis(ax, 'square'); xlim(ax, [0.5 3.5]); ylim(ax, [0.5 3.5]);
    title(ax, sprintf('%s (%d sessions, %d mice)', ARM{j}, numel(D(j).ani), numel(unique(D(j).ani))), ...
        'Color', AC(j,:), 'FontWeight', 'normal');
    fprintf('  %s: A1-B1 %.3f A1-A2 %.3f A1-B2 %.3f B1-A2 %.3f B1-B2 %.3f A2-B2 %.3f\n', ARM{j}, ...
        M{j}(2,1), M{j}(3,1), M{j}(4,1), M{j}(3,2), M{j}(4,2), M{j}(4,3));
    if j == 1, local_label(ax, 'a'); end
    if j == 2, cb = colorbar(ax); cb.Label.String = 'similarity (Fisher z)'; end
end

% ---- b: z(B1,B2) vs z(A1,B2) ----
ax = nexttile(tl, 3); hold(ax, 'on');
xo = [-0.17 0.17]; w = 0.3;
fprintf('Figure 6b. z(B1,B2) and z(A1,B2); bars = mean +- SEM over animals; p = difference > 0, sign flip over animals\n');
yv = [vertcat(D.zBB); vertcat(D.zAB)]; yl = [min([yv; 0]) max(yv)]; h = diff(yl);
for j = 1:2
    mB = local_animalMeans(D(j).zBB, D(j).ani); mA = local_animalMeans(D(j).zAB, D(j).ani);
    local_bar(ax, j + xo(1), mB, AC(j,:), 0.40, w);
    local_bar(ax, j + xo(2), mA, AC(j,:), 0.10, w);
    for q = 1:numel(D(j).zBB)
        c = local_mouseColor(D(j).ani{q});
        plot(ax, j + xo, [D(j).zBB(q) D(j).zAB(q)], '-', 'Color', [c 0.6], 'LineWidth', 0.7);
        plot(ax, j + xo, [D(j).zBB(q) D(j).zAB(q)], 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'none');
    end
    dd = local_animalMeans(D(j).zBB - D(j).zAB, D(j).ani); pz = local_flip(dd);
    local_p(ax, j, max([D(j).zBB; D(j).zAB]) + 0.04*h, pz);
    fprintf('  %s z(B1,B2) %.3f +- %.3f | z(A1,B2) %.3f +- %.3f | difference %+.3f +- %.3f, %d of %d animals > 0, p = %.3f\n', ...
        ARM{j}, mean(mB), local_sem(mB), mean(mA), local_sem(mA), mean(dd), local_sem(dd), sum(dd > 0), numel(dd), pz);
end
local_armBracket(ax, D(1).zBB - D(1).zAB, D(1).ani, D(2).zBB - D(2).zAB, D(2).ani, yl(2) + 0.22*h, h, 'z(B1,B2) - z(A1,B2)', [1 2]);
yline(ax, 0, '-', 'Color', [0 0 0]);
xlim(ax, [0.4 2.6]); ylim(ax, [yl(1), yl(2) + 0.40*h]);
xticks(ax, reshape((1:2) + xo', 1, [])); xticklabels(ax, repmat({'B1', 'A1'}, 1, 2));
yL = ax.YLim; yLab = yL(1) - 0.09*diff(yL);
for j = 1:2, text(ax, j, yLab, ARM{j}, 'HorizontalAlignment', 'center', 'Color', AC(j,:), ...
        'FontWeight', 'bold', 'VerticalAlignment', 'top', 'Clipping', 'off'); end
ylabel(ax, 'similarity to B2 (Fisher z)'); title(ax, 'which map predicts B2', 'FontWeight', 'normal');
ax.TickDir = 'out'; ax.Box = 'off'; local_label(ax, 'b');

% ---- c: b_B ----
ax = nexttile(tl, 4); hold(ax, 'on');
fprintf('Figure 6c. novel-environment term b_B; bars = mean +- SEM over animals; p = > 0, sign flip over animals\n');
yv = vertcat(D.bB); yv = yv(isfinite(yv)); yl = [min([yv; 0]) max(yv)]; h = diff(yl);
for j = 1:2
    v = D(j).bB; an = D(j).aniB; ok = isfinite(v);
    m = local_animalMeans(v(ok), an(ok));
    local_barDots(ax, j, v(ok), an(ok), AC(j,:), 0, 0.5, m);
    pz = local_flip(m);
    local_p(ax, j, max(v(ok)) + 0.04*h, pz);
    fprintf('  %s %.3f +- %.3f (%d sessions, %d animals), p = %.3f\n', ARM{j}, mean(m), local_sem(m), sum(ok), numel(m), pz);
end
local_armBracket(ax, D(1).bB, D(1).aniB, D(2).bB, D(2).aniB, yl(2) + 0.20*h, h, 'b_B', [1 2]);
yline(ax, 0, '-', 'Color', [0 0 0]);
ylim(ax, [yl(1), yl(2) + 0.38*h]); local_groupAxis(ax, ARM); xlim(ax, [0.4 2.6]);
ylabel(ax, 'b_B (z, beyond elapsed time)'); title(ax, 'novel-environment term', 'FontWeight', 'normal'); local_label(ax, 'c');

% ---- d: per-pair change relative to sampling noise, novel (B1 -> B2) and familiar (A1 -> A2) ----
ax = nexttile(tl, 5); hold(ax, 'on');
fprintf(['Figure 6d. observed / expected per-pair change; bars = mean +- SEM over animals; stars = ratio > 1,\n' ...
         '  sign flip over animals; bracket = ASV - SAL on B1 -> B2\n']);
yv = [vertcat(D.rat); vertcat(D.ratA); 1]; yv = yv(isfinite(yv)); yl = [0 max(yv)]; h = diff(yl);
for j = 1:2
    an = D(j).aniR; ok = isfinite(D(j).rat) & isfinite(D(j).ratA);
    mB = local_animalMeans(D(j).rat(ok), an(ok)); mA = local_animalMeans(D(j).ratA(ok), an(ok));
    local_bar(ax, j + xo(1), mB, AC(j,:), 0.40, w);
    local_bar(ax, j + xo(2), mA, AC(j,:), 0.10, w);
    for q = find(ok)'
        c = local_mouseColor(an{q});
        plot(ax, j + xo, [D(j).rat(q) D(j).ratA(q)], '-', 'Color', [c 0.6], 'LineWidth', 0.7);
        plot(ax, j + xo, [D(j).rat(q) D(j).ratA(q)], 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'none');
    end
    pB = local_flip(mB - 1); pA = local_flip(mA - 1);
    dd = local_animalMeans(D(j).rat(ok) - D(j).ratA(ok), an(ok)); pBA = local_flip(dd);
    yTop = max([D(j).rat(ok); D(j).ratA(ok)]) + 0.03*h;
    text(ax, j + xo(1), yTop, local_stars(pB), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', AC(j,:));
    text(ax, j + xo(2), yTop, local_stars(pA), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', AC(j,:));
    fprintf(['  %s B1->B2 %.2f +- %.2f (p = %.3f) | A1->A2 %.2f +- %.2f (p = %.3f) | B - A %+.2f +- %.2f, p = %.3f ' ...
             '(%d sessions, %d animals)\n'], ARM{j}, mean(mB), local_sem(mB), pB, mean(mA), local_sem(mA), pA, ...
             mean(dd), local_sem(dd), pBA, sum(ok), numel(mB));
end
local_armBracket(ax, D(1).rat, D(1).aniR, D(2).rat, D(2).aniR, yl(2) + 0.20*h, h, 'B1 -> B2 ratio', [1 2] + xo(1));
local_armBracket(ax, D(1).ratA, D(1).aniR, D(2).ratA, D(2).aniR, yl(2) + 0.20*h, h, 'A1 -> A2 ratio (printed only)', []);
yline(ax, 1, '--', 'Color', [0.4 0.4 0.4]);
text(ax, 0.42, 1, 'noise', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontSize', 7, 'Color', [0.4 0.4 0.4]);
xlim(ax, [0.4 2.6]); ylim(ax, [0, yl(2) + 0.38*h]);
xticks(ax, reshape((1:2) + xo', 1, [])); xticklabels(ax, repmat({'B', 'A'}, 1, 2));
yL = ax.YLim; yLab = yL(1) - 0.09*diff(yL);
for j = 1:2, text(ax, j, yLab, ARM{j}, 'HorizontalAlignment', 'center', 'Color', AC(j,:), ...
        'FontWeight', 'bold', 'VerticalAlignment', 'top', 'Clipping', 'off'); end
ylabel(ax, 'observed / expected change'); title(ax, 'per-pair change vs sampling noise', 'FontWeight', 'normal');
ax.TickDir = 'out'; ax.Box = 'off'; local_label(ax, 'd');
local_mouseLegend(fig, {D.ani});
exportgraphics(fig, fullfile(outDir, 'Figure6.pdf'), 'ContentType', 'vector');
fprintf('wrote %s\n', fullfile(outDir, 'Figure6.pdf'));
end


function local_armBracket(ax, vS, aS, vA, aA, yb, h, name, xs)
% ASV - SAL on animal means, paired sign flip over the animals with both arms, drawn between xs
% (empty xs: printed only); LME on sessions printed
ok = isfinite(vS); vS = vS(ok); aS = aS(ok); ok = isfinite(vA); vA = vA(ok); aA = aA(ok);
uS = unique(aS); uA = unique(aA); ua = intersect(uS, uA);
mS = local_animalMeans(vS, aS); mA = local_animalMeans(vA, aA);
d = mA(ismember(uA, ua)) - mS(ismember(uS, ua)); p = local_flip(d);
if ~isempty(xs)
    plot(ax, xs([1 1 2 2]), yb - [0.02 0 0 0.02]*h, '-', 'Color', [0 0 0], 'LineWidth', 0.6);
    local_p(ax, mean(xs), yb + 0.01*h, p);
end
Tm = table([vS(:); vA(:)], categorical([repmat({'SAL'}, numel(vS), 1); repmat({'ASV'}, numel(vA), 1)], {'SAL', 'ASV'}), ...
    categorical([aS(:); aA(:)]), 'VariableNames', {'y', 'Group', 'Animal'});
Tm = Tm(isfinite(Tm.y), :);
[b, ~, pl] = local_lmeCoef(Tm, 'y ~ Group + (1|Animal)', 'Group_ASV');
fprintf('  %s, ASV - SAL: paired %+.3f +- %.3f, p = %.3f (%d animals) | LME %+.3f, p = %.3f (%d sessions)\n', ...
    name, mean(d), local_sem(d), p, numel(d), b, pl, height(Tm));
end


function x = local_ifc(t, a, b)
if t, x = a; else, x = b; end
end


%% =============================================================================================
%  Figure R: reactivation (panels of Figures 2-5)
%% =============================================================================================
function local_figR(cacheRoot, outDir, salGroup, xMax, showWin, outSD)
H2 = local_fig2(cacheRoot, '', salGroup, xMax);
H3 = local_fig3(cacheRoot, '', outSD);
H4 = local_fig4(cacheRoot, '');
H5 = local_fig5(cacheRoot, '', false, showWin);
% panel: source axes, title (empty = keep the source title), row, relative width in its row
PAN = {H2.b,    'NREM firing rate (PYR)',          1, 1.00; ...
       H3.aSAL, '',                                1, 0.95; ...
       H3.aASV, '',                                1, 0.95; ...
       H3.b2,   'cell-specific, first 30 min',     1, 0.55; ...
       H3.c2,   'cell-specific, 2-4 h',            1, 0.55; ...
       H4.a,    'template reactivation (EV - REV)', 2, 1.00; ...
       H4.b,    '',                                2, 1.00; ...
       H4.c,    '',                                2, 1.00; ...
       H5.a,    'pair coincidence',                2, 1.00};
fig = figure('Color', 'w', 'Position', [20 20 1800 860], 'Name', 'Figure R');
set(fig, 'DefaultTextInterpreter', 'tex', 'DefaultAxesTickLabelInterpreter', 'tex', 'DefaultLegendInterpreter', 'tex');
% two rows in normalized units, panel widths in proportion to PAN{:,4}; the bottom strip holds the mouse legend
L = 0.045; R = 0.008; B = 0.10; T = 0.035; gx = 0.045; gy = 0.13;
h = (1 - B - T - gy) / 2;
rowOf = cell2mat(PAN(:, 3)); wt = cell2mat(PAN(:, 4)); x0 = zeros(size(wt)); wd = x0;
for r = 1:2
    k = find(rowOf == r); ww = (1 - L - R - (numel(k) - 1)*gx) * wt(k) / sum(wt(k));
    wd(k) = ww; x0(k) = L + [0; cumsum(ww(1:end-1) + gx)];
end
for q = 1:size(PAN, 1)
    src = PAN{q, 1};
    if isempty(src) || ~isgraphics(src), warning('mpf:figR', 'panel %c missing', 'a' + q - 1); continue; end
    pos = [x0(q), B + (2 - rowOf(q))*(h + gy), wd(q), h];
    if ~isempty(src.Legend) && isgraphics(src.Legend)
        nw = copyobj([src.Legend, src], fig); ax = nw(2);
    else
        ax = copyobj(src, fig);
    end
    ax.Units = 'normalized'; ax.Position = pos;
    delete(findobj(ax, 'Type', 'text', 'FontWeight', 'bold', 'FontSize', 12));   % old panel letter
    local_label(ax, char('a' + q - 1));
    if ~isempty(PAN{q, 2}), title(ax, PAN{q, 2}, 'FontWeight', 'normal'); end
    if src == H2.b                                    % its x labels sat on the animal-count strip below
        ax.XTickLabelMode = 'auto'; xlabel(ax, 'h since end of ConB1');
        hS = findobj(ax, 'Type', 'errorbar');
        if numel(hS) == 2, legend(ax, flipud(hS), {'SAL', 'ASV'}, 'Box', 'off', 'Location', 'northwest'); end
    end
end
% mouse colours: every iPKR mouse in the source panels, plus the never-infused greys
G = load(fullfile(cacheRoot, 'compareReactivation.mat'), 'GN', 'TC');
D = load(fullfile(cacheRoot, 'rateDivergenceTiming.mat'), 'S');
an = [cellstr(G.GN.Animal(:)); cellstr(G.TC.Animal(:)); cellstr({D.S.Animal}')];
local_mouseLegend(fig, {unique(an)});
for Hs = {H2, H3, H4, H5}
    if isgraphics(Hs{1}.fig), close(Hs{1}.fig); end
end
exportgraphics(fig, fullfile(outDir, 'FigureReactivation.pdf'), 'ContentType', 'vector');
fprintf('wrote %s\n', fullfile(outDir, 'FigureReactivation.pdf'));
end


%% =============================================================================================
function local_violin(ax, x0, v, hw, col)
% kernel density of v (log10 units) mirrored about x0, half-width hw at the mode; median and IQR on top
v = v(isfinite(v));
if numel(v) < 3, return; end
yi = linspace(min(v), max(v), 200);
d = ksdensity(v, yi); d = hw * d / max(d);
patch(ax, [x0 - d, fliplr(x0 + d)], [yi, fliplr(yi)], col, 'EdgeColor', col, 'FaceAlpha', 0.45, 'LineWidth', 0.6);
q = quantile(v, [0.25 0.5 0.75]);
plot(ax, [x0 x0], q([1 3]), '-', 'Color', [0 0 0], 'LineWidth', 2.5);
plot(ax, x0, q(2), 'o', 'MarkerFaceColor', [1 1 1], 'MarkerEdgeColor', [0 0 0], 'MarkerSize', 4);
end


function local_barDots(ax, x0, v, animals, col, base, w, mBar)
% bar = mean +- SEM (of v, or of mBar when given, e.g. animal means); dots = v, coloured by mouse
v = v(:); animals = animals(:);
if isempty(v), return; end
if nargin < 8, mBar = v; end
m = mean(mBar); e = local_sem(mBar);
patch(ax, x0 + w/2*[-1 1 1 -1], [base base m m], col, 'FaceAlpha', 0.25, 'EdgeColor', col, 'LineWidth', 1);
plot(ax, [x0 x0], m + e*[-1 1], '-', 'Color', col, 'LineWidth', 1.5);
rng(1); jx = x0 + 0.6*w/2*(rand(numel(v), 1) - 0.5)*2;
for i = 1:numel(v)
    plot(ax, jx(i), v(i), 'o', 'MarkerSize', 4, 'MarkerFaceColor', local_mouseColor(animals{i}), 'MarkerEdgeColor', 'none');
end
end


function local_errLine(ax, x, mu, se, ok, col)
% mean +- SEM as markers with error bars, joined by a line; bins where ok is false are left out (line breaks)
mu(~ok) = NaN; se(~ok) = NaN;
errorbar(ax, x, mu, se, '-o', 'Color', col, 'MarkerFaceColor', col, 'MarkerSize', 4, 'LineWidth', 1.4, 'CapSize', 0);
end


function s = local_stars(p)
s = '';
if p < 0.001, s = '***'; elseif p < 0.01, s = '**'; elseif p < 0.05, s = '*'; end
end


function [d, ua] = local_armDiff(Y, grp, ani)
% animals x bins: ASV - SAL for animals with both arms (each arm = mean of that animal's sessions)
ua = intersect(unique(ani(strcmp(grp, 'ASV'))), unique(ani(strcmp(grp, 'SAL'))));
d = nan(numel(ua), size(Y, 2));
for q = 1:numel(ua)
    d(q, :) = mean(Y(strcmp(grp, 'ASV') & strcmp(ani, ua{q}), :), 1, 'omitnan') - ...
              mean(Y(strcmp(grp, 'SAL') & strcmp(ani, ua{q}), :), 1, 'omitnan');
end
end


function [pcal, tObs, praw] = local_maxT(d)
% single-step max-t (one-sample t per bin) under sign flips of whole animal trajectories, which keeps
% the within-animal correlation between bins; exact up to 14 animals, else 1e4 random flips
[na, nb] = size(d);
pcal = nan(1, nb); praw = nan(1, nb); tObs = local_tRow(d);
if na < 2, return; end
if na <= 14, Sg = (2*(dec2bin(0:2^na - 1, na) - '0') - 1)'; else, Sg = sign(randn(na, 1e4)); Sg(:, 1) = 1; end
nS = size(Sg, 2); mx = nan(nS, 1); ge = zeros(1, nb);
for q = 1:nS
    tb = local_tRow(d .* Sg(:, q));
    mx(q) = max(abs(tb), [], 'omitnan');
    ge = ge + (abs(tb) >= abs(tObs) - 1e-12);
end
for b = 1:nb
    if ~isfinite(tObs(b)), continue; end
    pcal(b) = max(mean(mx >= abs(tObs(b)) - 1e-12), 1/nS);
    praw(b) = max(ge(b) / nS, 1/nS);
end
end


function t = local_tRow(x)
t = nan(1, size(x, 2));
for b = 1:size(x, 2)
    v = x(:, b); v = v(isfinite(v));
    if numel(v) >= 2 && std(v) > 0, t(b) = mean(v) / (std(v) / sqrt(numel(v))); end
end
end


function local_p(ax, x, yTop, p)
if ~isfinite(p), return; end
s = sprintf('p = %.3f', p); if p < 0.001, s = 'p < 0.001'; end
text(ax, x, yTop, s, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', 8);
end


function local_logTicks(ax, ~)
% axis in log10 units, labelled in natural units
yl = ylim(ax); c = [0.01 0.02 0.05 0.1 0.2 0.5 1 2 5 10 20 50 100 200 500];
c = c(log10(c) >= yl(1) & log10(c) <= yl(2));
yticks(ax, log10(c)); yticklabels(ax, arrayfun(@(v) num2str(v), c, 'UniformOutput', false));
end


function local_groupAxis(ax, labels)
xlim(ax, [0.4 numel(labels) + 0.6]); xticks(ax, 1:numel(labels)); xticklabels(ax, labels);
ax.TickDir = 'out'; ax.Box = 'off';
end


function local_label(ax, s)
% panel letter at the top left, outside the axes (leaves the title free)
text(ax, -0.08, 1.06, s, 'Units', 'normalized', 'FontWeight', 'bold', 'FontSize', 12, ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
end


function yl = local_range(C)
v = cell2mat(cellfun(@(x) x(:), C(:), 'UniformOutput', false)); v = v(isfinite(v));
if isempty(v), yl = [0 1]; return; end
yl = [min(v) max(v)]; d = max(diff(yl), eps); yl = yl + [-0.05 0.05] * d;
end


function local_mouseLegend(fig, C)
% one marker per mouse that appears in the figure, in the fixed order
a = unique(cellfun(@char, vertcat(C{:}), 'UniformOutput', false));
[~, o] = sort(cellfun(@local_mouseKey, a)); a = a(o);
ax = axes(fig, 'Position', [0.01 0.01 0.02 0.02], 'Visible', 'off'); hold(ax, 'on');
h = gobjects(numel(a), 1);
for i = 1:numel(a)
    h(i) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', local_mouseColor(a{i}), 'MarkerEdgeColor', 'none', 'MarkerSize', 5);
end
lgd = legend(ax, h, a, 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 7, 'NumColumns', min(numel(a), 16), 'Interpreter', 'none');
lgd.Units = 'normalized'; lgd.Position = [0.05 0.005 0.9 0.035];
end


%% =============================================================================================
%  mouse colours (fixed for the whole paper)
%% =============================================================================================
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
k = find(strcmp(ctrl, a), 1);                % never-infused mice: greys in order of first appearance
if isempty(k), ctrl{end+1} = a; k = numel(ctrl); end
c = GRY(1 + mod(k - 1, size(GRY, 1)), :);
end


function k = local_mouseKey(a)
t = regexp(a, '^CP(\d+)$', 'tokens', 'once');
if ~isempty(t), k = str2double(t{1}); else, k = 1000 + sum(double(a)); end
end


%% =============================================================================================
%  statistics helpers
%% =============================================================================================
function m = local_animalMeans(x, a)
ua = unique(a); m = nan(numel(ua), 1);
for q = 1:numel(ua), m(q) = mean(x(strcmp(a, ua{q})), 'omitnan'); end
end


function e = local_sem(v)
v = v(isfinite(v)); e = NaN;
if numel(v) >= 2, e = std(v) / sqrt(numel(v)); end
end


function [b, se, p] = local_lmeCoef(T, formula, name)
b = NaN; se = NaN; p = NaN;
try
    M = fitlme(T, formula);
    [~, ~, C] = fixedEffects(M, 'DFMethod', 'satterthwaite'); if isa(C, 'dataset'), C = dataset2table(C); end
    k = find(strcmp(cellstr(string(C.Name)), name), 1);
    if ~isempty(k), b = C.Estimate(k); se = C.SE(k); p = C.pValue(k); end
catch ME
    warning('mpf:lme', '%s: %s', formula, ME.message);
end
end