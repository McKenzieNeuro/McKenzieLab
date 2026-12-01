% GTO2_BINWISE_RUN  Is each 1-s bin on or off the manifold defined by the rest of
% the epoch?  Novel vs familiar epochs, early (first 100 s) vs late, 9 sessions.
%
% Replaces the sliding-window gto2_core loop. For every 1-s bin of an epoch, the
% reference manifold is every other bin of that epoch more than EXCL seconds away
% in time. Each bin gets G/T/O, the signed gain coordinate g, and a p-value for its
% off-manifold and gain-axis displacement (gto2_binwise). Epoch-level summaries
% with block-bootstrap error bars come from gto2_binsummary.
%
% Requires buzcode (bz_BasenameFromBasepath, InIntervals), populationMatrix, and
% gto2_kern / gto2_binwise / gto2_binsummary / gto2_binwise_diag / gto2_dim_splitspike
% on the path.

fils = [ ...
    {'R:\HuszarR\e13_26m1_211019'} ; ...
    {'R:\HuszarR\e13_26m1_211116'} ; ...
    {'R:\HuszarR\e13_26m1_211119'} ; ...
    {'R:\HuszarR\e15_13f1_220118'} ; ...
    {'R:\HuszarR\e15_13f1_220119'} ; ...
    {'R:\HuszarR\e15_13f1_220120'} ; ...
    {'R:\HuszarR\e16_3m2_211211'} ; ...
    {'R:\HuszarR\e16_3m2_211212'} ; ...
    {'R:\HuszarR\e16_3m2_211213'} ; ...
    ];
% novel [onset offset]
fils{1,2} = [15149.6 16749.2]; % alternation
fils{2,2} = [13608 13939];     % linear
fils{3,2} = [14911.9 16446];   % linear
fils{4,2} = [13137 15046];     % linear
fils{5,2} = [21219 22700];     % alternation
fils{6,2} = [18017.9 19801];   % linear
fils{7,2} = [9584.6 11203];    % arena
fils{8,2} = [16416.3 17731];   % linear
fils{9,2} = [13291  15323];    % alternation
% familiar [onset offset]
fils{1,3} = [7.6057e+03 9322];
fils{2,3} = [7.4698e+03 8707.2];
fils{3,3} = [6.1813e+03 7572];
fils{4,3} = [5.6367e+03 7700];
fils{5,3} = [6.8366e+03 8860];
fils{6,3} = [9.6105e+03 11950];
fils{7,3} = [5.2941e+03 6511];
fils{8,3} = [6.1093e+03 7845];
fils{9,3} = [7.5679e+03 9359];

%% ---- parameters ------------------------------------------------------------------
BIN      = 1;       % s
KMAX     = 100;     % neighbourhood for anchor and frame; reduced for short epochs so
                    % that k <= (usable reference bins)/6 and stays local
EXCL     = 30;      % s; temporal exclusion around each bin
EARLY    = 100;     % s; early = first EARLY s of the epoch
BLOCK    = 10;      % s; block length for the epoch-level bootstrap. With 1-s bins and
                    % EARLY = 100 s, 30-s blocks would leave ~3 blocks: too few for a CI
DIAG     = true;    % run gto2_binwise_diag on every epoch (adds ~2 reruns per epoch)
NORIP    = false;   % true: drop ripple bins from both test and reference sets
DSENS    = false;   % true: rerun at d-1 and d+1 (3x the time)
OUTFILE  = 'gto2_binwise_results.mat';
stats    = {'Gpool','Opool','zOmean','zGmean','excessOff','fracOff'};

%% ---- run ---------------------------------------------------------------------------
nS = size(fils,1);  conds = {'novel','familiar'};
res = struct();
for j = 1:numel(stats)
    res.(stats{j}) = nan(nS, 2, 2, 3);   % session x epoch(novel,familiar) x (early,late) x [est lo hi]
end
res.d = nan(nS,2);  res.k = nan(nS,2);  res.dIQR = nan(nS,2,2);  res.diag = cell(nS,2);  res.fracRipOff = nan(nS,2);  res.nCells = nan(nS,1);
res.dSensOpool = nan(nS,2,2,3);          % session x epoch x (early,late) x (d-1, d, d+1)
B = cell(nS,2);

for i = 1:nS
    cd(fils{i,1})
    basename = bz_BasenameFromBasepath(pwd);
    load([basename '.ripples.events.mat'])
    load([basename '.cell_metrics.cellinfo.mat'])
    load([basename '.spikes.cellinfo.mat'])
    pyr = contains(cell_metrics.putativeCellType, 'Pyr');
    res.nCells(i) = sum(pyr);
    for e = 1:2
        ep = fils{i,e+1};
        sesDur = floor(diff(ep));
        [binnedPop, bin_times] = populationMatrix(spikes, 0, sesDur, round(sesDur/BIN), ep(1));
        X = binnedPop(pyr,:).';                       % bins x cells, Hz, uncentred
        X = X(:, any(X > 0, 1));                       % drop cells silent in this epoch
        t = bin_times(:) + BIN/2;                      % bin centres, s from epoch onset
        rip = InIntervals(t + ep(1), ripples.timestamps);
        msk = true(size(t));  if NORIP, msk = ~rip; end
        K = min(KMAX, floor((sum(msk) - 2*EXCL/BIN) / 6));

        % d: signal dimension from spike splitting (Poisson noise excluded), local at K
        Sd = gto2_dim_splitspike(round(X(msk,:)*BIN), 'k', K, 't', t(msk), 'exclusion', EXCL, 'seed', 1);
        d = Sd.dLocalMed;
        if d == 0     % conservative test found nothing at K: try 3K, then 1
            S3 = gto2_dim_splitspike(round(X(msk,:)*BIN), 'k', min(3*K, floor(sum(msk)/4)), 't', t(msk), ...
                                     'exclusion', EXCL, 'nPerm', 20, 'seed', 1);
            d = S3.dLocalMed;
        end
        d = max(1, round(d));
        if Sd.dLocalSaturated > 0.5, warning('d estimate at its cap (%d): treat as a lower bound', Sd.dLocalMax); end

        fprintf('session %d %s: %d bins, %d cells, k = %d, d = %d\n', i, conds{e}, numel(t), size(X,2), K, d);
        R = gto2_binwise(X, t, 'd', d, 'k', K, 'exclusion', EXCL, 'refMask', msk, 'testMask', msk);
        res.d(i,e) = R.d;  res.k(i,e) = K;
        res.dIQR(i,e,:) = Sd.dLocalIQR;
        if DIAG
            Dg = gto2_binwise_diag(R, X, 'binSize', BIN, 'plot', i == 1);
            res.diag{i,e} = Dg.checks;
        end
        res.fracRipOff(i,e) = mean(rip(R.off & R.tested));

        early = t < EARLY;
        for w = 1:2
            if w == 1, m = early; else, m = ~early; end
            S = gto2_binsummary(R, m, 'blockLen', BLOCK);
            for j = 1:numel(stats), res.(stats{j})(i,e,w,:) = S.(stats{j}); end
            res.dSensOpool(i,e,w,2) = S.Opool(1);
        end
        if DSENS
            for dd = [-1 1]
                Rs = gto2_binwise(X, t, 'd', max(1, R.d+dd), 'k', K, 'exclusion', EXCL, ...
                                  'refMask', msk, 'testMask', msk, 'verbose', false);
                for w = 1:2
                    if w == 1, m = early; else, m = ~early; end
                    S = gto2_binsummary(Rs, m, 'blockLen', BLOCK, 'B', 200);
                    res.dSensOpool(i,e,w,2+dd) = S.Opool(1);
                end
            end
        end
        % keep the per-bin results (compact)
        B{i,e} = struct('t', t, 'G', single(R.G), 'O', single(R.O), 'g', single(R.g), ...
                        'zO', single(R.zO), 'zG', single(R.zG), 'pO', single(R.pO), ...
                        'off', R.off, 'gainUp', R.gainUp, 'gainDown', R.gainDown, ...
                        'rate', single(R.rate), 'rip', rip, 'curvMode', int8(R.curvMode));
    end
end
cd(fileparts(mfilename('fullpath')));
save(OUTFILE, 'res', 'B', 'fils', 'BIN', 'KMAX', 'EXCL', 'EARLY', 'BLOCK', 'NORIP', '-v7.3');

%% ---- diagnostics overview: verdict per check, session x epoch (N novel, F familiar) --
if DIAG
    names = res.diag{find(~cellfun(@isempty, res.diag), 1)}(:,1);
    fprintf('\n%-12s', 'check');  for i = 1:nS, fprintf(' s%d-N s%d-F', i, i); end;  fprintf('\n');
    for j = 1:numel(names)
        fprintf('%-12s', names{j});
        for i = 1:nS, for e = 1:2
            c = res.diag{i,e};  vv = '-';
            if ~isempty(c), vv = c{j,3}; end
            fprintf(' %-4s', vv(1:min(4,end)));
        end, end
        fprintf('\n');
    end
end

%% ---- figures: early vs late, novel (o) vs familiar (x), 95% block-bootstrap CIs ----
lab = struct('Gpool','Gain fraction (pooled)', 'Opool','Off-manifold fraction (pooled)', ...
             'zOmean','Mean off-manifold score z_O', 'zGmean','Mean gain score z_G', ...
             'excessOff','Excess off-manifold bins', 'fracOff','Bins off-manifold (FDR)');
figure('Color','w');
for j = 1:numel(stats)
    subplot(2,3,j);  hold on
    v = res.(stats{j});
    allv = v(:,:,:,2:3);  lo = min(allv(:));  hi = max(allv(:));
    plot([lo hi], [lo hi], 'k:')
    mk = {'o','x'};
    for e = 1:2
        x  = v(:,e,1,1);  y  = v(:,e,2,1);
        errorbar(x, y, y - v(:,e,2,2), v(:,e,2,3) - y, x - v(:,e,1,2), v(:,e,1,3) - x, mk{e}, 'LineWidth', 1);
    end
    xlabel([lab.(stats{j}) ' - early']);  ylabel('late');  axis square
    if j == 1, legend({'','Novel','Familiar'}, 'Location', 'best'); end
end

%% ---- figure: time course of the off-manifold score, 60-s windows ----------------
figure('Color','w');  hold on
W = 60;  cl = lines(2);
for e = 1:2
    tmax = max(cellfun(@(b) max(b.t), B(:,e)));
    edges = 0:W:tmax;  M = nan(nS, numel(edges)-1);
    for i = 1:nS
        b = B{i,e};  ok = isfinite(b.zO);
        [~, ~, bi] = histcounts(b.t(ok), edges);
        zz = double(b.zO(ok));  bi = bi(:);
        M(i,1:max(bi)) = accumarray(bi(bi>0), zz(bi>0), [max(bi) 1], @mean, NaN).';
    end
    mu = mean(M, 1, 'omitnan');  se = std(M, 0, 1, 'omitnan') ./ sqrt(sum(isfinite(M), 1));
    xc = edges(1:end-1) + W/2;
    fill([xc fliplr(xc)], [mu-se fliplr(mu+se)], cl(e,:), 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    plot(xc, mu, 'Color', cl(e,:), 'LineWidth', 1.5);
end
yline(0, 'k:');  xlabel('time in epoch (s)');  ylabel('mean z_O (60-s windows)');
legend({'','Novel','','Familiar'});
