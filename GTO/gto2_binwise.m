function R = gto2_binwise(X, t, varargin)
% GTO2_BINWISE  Is each time bin on or off the manifold defined by the rest of the data?
%
% R = GTO2_BINWISE(X, t) decomposes every bin of the population matrix X (nBins-by-F
% firing rates, origin = zero activity) against all OTHER bins further than
% 'exclusion' seconds away in time (t, nBins-by-1, s). Each bin gets the G/T/O
% decomposition of gto2_kern, a p-value for its off-manifold displacement and for
% its gain-axis displacement, and a false-discovery-controlled on/off call.
%
% THE NULL. Every bin is decomposed against the rest of the data (leave-out with
% the exclusion window), so every reference bin is already a held-out example of
% how on-manifold states sit relative to the manifold; the null costs nothing extra.
%   1. statistic   s_O = log(||r_O||^2 / rate)  (rate = summed population rate;
%                  Poisson noise energy scales with rate, so without this a gain
%                  increase inflates ||r_O||^2 through noise alone)
%                  s_G = g (signed gain-axis displacement)
%   2. local       z = (s - mean) / sd over the nullK reference bins whose ANCHORS
%                  are nearest this bin's anchor (same place on the manifold),
%                  outside its exclusion window. Selecting by the bin's own state
%                  instead would pick low-noise neighbours and make the test liberal.
%   3. global      an empirical null (Efron 2004): a Gaussian fitted to the bulk
%                  of the reference bins' z (median, 1.4826*MAD), which a minority
%                  of off-manifold bins barely moves. p is its upper tail for O
%                  (one-sided) and two-sided for G.
% q-values are Benjamini-Hochberg over tested bins. Ranking z among the reference
% bins instead ('pMethod','rank') gives p-values that are uniform by construction
% when the tested bins are the reference bins, so BH can never reject with them:
% use 'rank' only descriptively.
%
% DESIGNS
%   all bins vs the rest   default: testMask = refMask = all bins
%   test vs a reference    'refMask' marks the bins that define the manifold (e.g.
%                          the late part of a session) and 'testMask' the bins to
%                          test (e.g. the early part). Reference bins are also
%                          decomposed (leave-out within the reference) to form the
%                          null.
%
% OPTIONS (name-value)
%   'd'          []      tangent dimension (integer). [] estimates it once with
%                        gto2_dim_estimate on the reference bins (round of
%                        PR_local_med). Run again at d-1 and d+1 for sensitivity.
%   'k'          300     neighbourhood for anchor and frame
%   'kCurv'      4k      neighbourhood for the curvature estimate (gto2_estimate)
%   'kgridMult'  [1/8 1/4 1/2 1]
%   'curvature'  'auto'  'none' | 'qf' | 'ms' | 'auto' (ms where QF and MS agree)
%   'agreeTol'   0.98
%   'density'    false
%   'alignTol'   0.1
%   'exclusion'  30      s; reference bins closer than this in time are not used
%   'refMask'    []      logical nBins-by-1; [] = all finite bins
%   'testMask'   []      logical nBins-by-1; [] = all finite bins
%   'nullK'      []      size of the local null; [] = k
%   'alpha'      0.05    FDR level for the on/off call
%   'normalize'  'rate'  'rate' | 'none': divide ||r_O||^2 by the summed rate
%   'pMethod'    'efron' 'efron' (Gaussian fitted to the bulk of the reference z),
%                        'normal' (theoretical N(0,1)), or 'rank' (descriptive)
%   'B'          0       per-bin bootstrap replicates (anchor/frame sampling and
%                        scale; d and H fixed). 0 = point estimates only. Costs
%                        about B kernel calls per bin.
%   'kRange'     [0.7 1.4]  with B > 0
%   'blockLen'   1       s; with B > 0, bootstrap weights are drawn per time block
%   'chunk'      256     bins per distance block (memory: chunk*nRef doubles)
%   'verbose'    true
%
% RETURNS R with nBins-by-1 fields (NaN where not computed)
%   G T O g normT normO align C6 ell2      decomposition (see gto2_estimate)
%   zO zG                                  locally standardised scores
%   pO pG qO qG                            p-values and BH q-values
%   off                                    qO < alpha  (off-manifold)
%   gainUp gainDown                        qG < alpha with g > 0 / g < 0
%   curvMode                               0 none, 1 ms, 2 qf (per bin)
%   agree xi biasBound                     curvature diagnostics; biasBound =
%                                          ell^2/2 ||H_ms|| where uncorrected
%   rate                                   summed population rate of the bin
%   nbLag                                  median |time lag| to the k neighbours (s)
%   tested isRef nNull
%   ci.G ci.O ci.g (nBins-by-2)            with B > 0: basic bootstrap intervals
%   null (fitted centre and scale), d, dEst (gto2_dim_estimate output when d
%   was estimated), opts
%
% Summaries with error bars over bins: gto2_binsummary.

ip = inputParser;
ip.addParameter('d', []);
ip.addParameter('k', 300);
ip.addParameter('kCurv', []);
ip.addParameter('kgridMult', [1/8 1/4 1/2 1]);
ip.addParameter('curvature', 'auto');
ip.addParameter('agreeTol', 0.98);
ip.addParameter('density', false);
ip.addParameter('alignTol', 0.1);
ip.addParameter('exclusion', 30);
ip.addParameter('refMask', []);
ip.addParameter('testMask', []);
ip.addParameter('nullK', []);
ip.addParameter('alpha', 0.05);
ip.addParameter('normalize', 'rate');
ip.addParameter('pMethod', 'efron');
ip.addParameter('B', 0);
ip.addParameter('kRange', [0.7 1.4]);
ip.addParameter('blockLen', 1);
ip.addParameter('chunk', 256);
ip.addParameter('verbose', true);
ip.parse(varargin{:});
o = ip.Results;
if isempty(o.kCurv), o.kCurv = 4*o.k; end
if isempty(o.nullK), o.nullK = o.k; end
o.curvature = lower(o.curvature);

t = t(:);  [N, F] = size(X);
valid = all(isfinite(X), 2) & isfinite(t);
if isempty(o.refMask),  o.refMask  = true(N,1); end
if isempty(o.testMask), o.testMask = true(N,1); end
isRef  = o.refMask(:) & valid;
tested = o.testMask(:) & valid;
doStat = (isRef | tested);
refIdx = find(isRef);  nRef = numel(refIdx);

% ---------- dimension ----------
R.dEst = [];
if isempty(o.d)
    R.dEst = gto2_dim_estimate(X(isRef,:), t(isRef));
    o.d = max(1, round(R.dEst.PR_local_med));
end
d = o.d;

P = ceil(max([o.k, o.kCurv*max(o.kgridMult), o.nullK]) * (1 + (o.B > 0)*(max(o.kRange)-1)));
if P > nRef - 1
    error('gto2_binwise:pool', 'Pool of %d neighbours needs more reference bins than the %d available.', P, nRef);
end

names = {'G','T','O','g','normT','normO','align','C6','ell2','agree','xi','biasBound','curvMode','nbLag'};
for q = 1:numel(names), R.(names{q}) = nan(N,1); end
R.rate = sum(X, 2);
if o.B > 0, R.ci.G = nan(N,2); R.ci.O = nan(N,2); R.ci.g = nan(N,2); end
MU = nan(N, F);  nNull = zeros(N,1);

Xr  = X(refIdx,:);  Xr2 = sum(Xr.^2, 2).';  tr = t(refIdx).';
blk = floor((t - min(t)) / max(o.blockLen, eps)) + 1;
statIdx = find(doStat);
useMink = exist('mink', 'builtin') || exist('mink', 'file');
tic0 = tic;
for c0 = 1:o.chunk:numel(statIdx)
    ii = statIdx(c0:min(end, c0+o.chunk-1));
    D2 = sum(X(ii,:).^2, 2) + Xr2 - 2*X(ii,:)*Xr.';
    D2(abs(t(ii) - tr) < o.exclusion) = Inf;        % exclusion window (and self)
    D2(ii == refIdx.') = Inf;
    if useMink, [~, ord] = mink(D2, P, 2);
    else,       [~, ord] = sort(D2, 2);  ord = ord(:, 1:P);
    end
    for r = 1:numel(ii)
        i = ii(r);  z = X(i,:).';
        pidx = refIdx(ord(r,:));
        ok = isfinite(D2(r, ord(r,:)));  pidx = pidx(ok);
        if numel(pidx) < P, continue, end
        Xp = X(pidx,:);  w1 = ones(numel(pidx),1);
        K = gto2_kern(z, Xp, w1, w1, d, o.k, o, 'none');
        mode = o.curvature;
        if strcmp(mode, 'auto')
            if isfinite(K.agree) && K.agree >= o.agreeTol, mode = 'ms'; else, mode = 'none'; end
        end
        Hfix = struct('Hqf', K.Hqf, 'Hms', K.Hms, 'sT', K.sT, 'agree', K.agree);
        if ~strcmp(mode, 'none'), K = gto2_kern(z, Xp, w1, w1, d, o.k, o, mode, Hfix); end
        R.G(i) = K.G; R.T(i) = K.T; R.O(i) = K.O; R.g(i) = K.g;
        R.normT(i) = K.normT; R.normO(i) = K.normO; R.align(i) = K.align; R.C6(i) = K.C6;
        R.ell2(i) = K.ell2; R.agree(i) = K.agree; R.xi(i) = K.xi;
        R.curvMode(i) = find(strcmp(mode, {'none','ms','qf'})) - 1;
        if strcmp(mode, 'none'), R.biasBound(i) = K.ell2/2 * norm(K.Hms); end
        MU(i,:) = K.mu.';
        R.nbLag(i) = median(abs(t(pidx(1:o.k)) - t(i)));
        if o.B > 0 && tested(i)
            [ub, ~, ib] = unique(blk(pidx));
            Bm = nan(o.B, 3);
            for b = 1:o.B
                gw = -log(rand(numel(ub),1));  w = gw(ib);
                kb = round(o.k * exp(log(o.kRange(1)) + rand*diff(log(o.kRange))));
                kb = max(min(kb, numel(pidx)-1), d + 3);
                Kb = gto2_kern(z, Xp, w, w1, d, kb, o, mode, Hfix);
                Bm(b,:) = [Kb.G Kb.O Kb.g];
            end
            x0 = [K.G K.O K.g];  lim = {[0 1], [0 1], [-Inf Inf]};  fn = {'G','O','g'};
            for q = 1:3
                v = Bm(:,q);  v = v(isfinite(v));
                if numel(v) >= 10 && isfinite(x0(q))
                    qq = prctile_(v, 100*[o.alpha/2, 1-o.alpha/2]);
                    R.ci.(fn{q})(i,:) = min(max([2*x0(q)-qq(2), 2*x0(q)-qq(1)], lim{q}(1)), lim{q}(2));
                end
            end
        end
    end
    if o.verbose && (c0 == 1 || mod(c0-1, 20*o.chunk) == 0)
        fprintf('  gto2_binwise: %d / %d bins, %.0f s\n', min(c0+o.chunk-1, numel(statIdx)), numel(statIdx), toc(tic0));
    end
end

% ---------- null: local standardisation, then rank among all reference bins ----------
% Statistic for off-manifold displacement: log ||r_O||^2, divided by the bin's summed
% rate when 'normalize' is 'rate' (Poisson noise energy scales with rate, so a gain
% increase would otherwise inflate ||r_O||^2 through noise alone). Each bin is
% standardised against the nullK reference bins whose ANCHORS are nearest its anchor
% (same place on the manifold; selecting by the bin's own position would favour
% low-noise neighbours) and outside its exclusion window. The standardised score is
% then ranked among the standardised scores of all reference bins, which were
% computed the same way, so p-values resolve to 1/nRef.
rfloor = min(R.rate(R.rate > 0));  if isempty(rfloor), rfloor = 1; end
eO = R.normO.^2;
if strcmpi(o.normalize, 'rate'), eO = eO ./ max(R.rate, rfloor); end
sO = log(eO + 1e-9*median(eO(isfinite(eO) & eO > 0)));
sG = R.g;
zO = nan(N,1);  zG = nan(N,1);
have = isfinite(sO) & all(isfinite(MU), 2);
refH = find(isRef & have);  Mr = MU(refH,:);  Mr2 = sum(Mr.^2, 2).';  trH = t(refH).';
needZ = find(have & (tested | isRef));
for c0 = 1:o.chunk:numel(needZ)
    ii = needZ(c0:min(end, c0+o.chunk-1));
    D2 = sum(MU(ii,:).^2, 2) + Mr2 - 2*MU(ii,:)*Mr.';
    D2(abs(t(ii) - trH) < o.exclusion) = Inf;
    D2(ii == refH.') = Inf;
    if useMink, [dd, ord] = mink(D2, o.nullK, 2);
    else,       [dd, ord] = sort(D2, 2);  ord = ord(:, 1:o.nullK);  dd = dd(:, 1:o.nullK);
    end
    for r = 1:numel(ii)
        nb = refH(ord(r, isfinite(dd(r,:))));
        if numel(nb) < 10, continue, end
        i = ii(r);  nNull(i) = numel(nb);
        zO(i) = (sO(i) - mean(sO(nb))) / max(std(sO(nb)), eps);
        zG(i) = (sG(i) - mean(sG(nb))) / max(std(sG(nb)), eps);
    end
end
R.zO = zO;  R.zG = zG;
zr = zO(isRef & isfinite(zO));  gr = zG(isRef & isfinite(zG));
switch lower(o.pMethod)
    case 'efron'     % empirical null: Gaussian fitted to the bulk (median, MAD)
        cO = median(zr);  sOn = 1.4826*median(abs(zr - cO));
        cG = median(gr);  sGn = 1.4826*median(abs(gr - cG));
    case 'normal'    % theoretical null N(0,1)
        cO = 0; sOn = 1; cG = 0; sGn = 1;
end
R.null = struct('method', o.pMethod, 'centerO', NaN, 'scaleO', NaN, 'centerG', NaN, 'scaleG', NaN);
R.pO = nan(N,1);  R.pG = nan(N,1);
f = find(tested & isfinite(zO));
if any(strcmpi(o.pMethod, {'efron','normal'}))
    R.null.centerO = cO; R.null.scaleO = sOn; R.null.centerG = cG; R.null.scaleG = sGn;
    R.pO(f) = 0.5*erfc(((zO(f) - cO)/sOn)/sqrt(2));
    R.pG(f) = erfc(abs((zG(f) - cG)/sGn)/sqrt(2));
else                 % 'rank': rank among reference scores (descriptive only)
    zs = sort(zr);  gs = sort(abs(gr));
    for i = f.'
        R.pO(i) = (1 + sum(zs >= zO(i)) - isRef(i)) / (1 + numel(zs) - isRef(i));
        R.pG(i) = (1 + sum(gs >= abs(zG(i))) - isRef(i)) / (1 + numel(gs) - isRef(i));
    end
end
R.qO = bh(R.pO);  R.qG = bh(R.pG);
R.off      = R.qO < o.alpha;
R.gainUp   = R.qG < o.alpha & R.g > 0;
R.gainDown = R.qG < o.alpha & R.g < 0;
R.tested = tested;  R.isRef = isRef;  R.nNull = nNull;  R.t = t;  R.d = d;  R.opts = o;
if o.verbose
    tt = tested & isfinite(R.pO);
    fprintf('  gto2_binwise: d = %d, %d bins tested, %.1f%% off-manifold, %.1f%% gain up, %.1f%% gain down (FDR %.2f); curvature corrected in %.0f%%\n', ...
        d, sum(tt), 100*mean(R.off(tt)), 100*mean(R.gainUp(tt)), 100*mean(R.gainDown(tt)), o.alpha, 100*mean(R.curvMode(tt) > 0));
end
end

function q = bh(p)
% Benjamini-Hochberg q-values over the finite entries of p
q = nan(size(p));  f = find(isfinite(p));  m = numel(f);
if m == 0, return, end
[ps, o] = sort(p(f));
qs = ps .* m ./ (1:m).';
qs = min(1, flipud(cummin(flipud(qs))));
q(f(o)) = qs;
end

function y = prctile_(v, p)
v = sort(v(:));  n = numel(v);  y = zeros(size(p));
for j = 1:numel(p)
    h = n*p(j)/100 + 0.5;
    if h <= 1, y(j) = v(1); elseif h >= n, y(j) = v(n);
    else, lo = floor(h); y(j) = v(lo) + (h - lo)*(v(lo+1) - v(lo)); end
end
end
