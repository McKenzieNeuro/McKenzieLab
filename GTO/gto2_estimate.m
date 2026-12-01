function R = gto2_estimate(A, Z, varargin)
% GTO2_ESTIMATE  G/T/O decomposition of test states with data-derived error bars.
%
% R = GTO2_ESTIMATE(A, Z) decomposes each test state in Z (nTest-by-F) against the
% reference sample A (nRef-by-F). The tangent dimension d, the mean curvature vector
% H and the conditioning index C6 are all estimated from A, and their estimation
% uncertainty is carried into the error bars on every reported quantity.
%
% A and Z must be in coordinates whose origin is zero activity (rates, not
% mean-centred, z-scored or baseline-subtracted data): the gain axis is radial.
%
% WHAT IS ESTIMATED (per test point z; construction as gto2_core)
%   anchor     mu   weighted centroid of the k nearest reference points, optionally
%                   corrected for curvature (and density) bias, Proposition 2
%   frame      Vd   leading d directions of the neighbourhood covariance
%   gain axis  ng   = P_N rho / a,  rho = mu/||mu||,  a = ||P_N rho||
%   r = z - mu splits into orthogonal pieces  r = r_T + g*ng + r_O, with
%     .G .T .O   energy fractions g^2, ||r_T||^2, ||r_O||^2 over ||r||^2 (sum to 1)
%     .g         signed gain-axis coordinate (rate units; > 0 = away from origin)
%     .normT     ||r_T||, on-manifold displacement (rate units)
%     .normO     ||r_O||, off-manifold displacement outside the gain axis
%     .align     a
%     .C6        k ||r||^2 / ell^2 (analytic) -- see 'c6'
%   No gain MAGNITUDE (alpha) is estimated: g is a displacement along the gain axis
%   from the anchor, and the anchor is selected by z, not by the pre-change state.
%
% UNCERTAINTY. Each of B replicates redraws, jointly,
%   dimension   d from the bootstrap distribution of the chosen estimator,
%               stochastically rounded (d = 2.3 gives 3 in 30% of replicates)
%   sampling    Bayesian-bootstrap (Dirichlet) weights on the reference points,
%               which move the anchor, frame, gain axis and curvature estimate
%   scale       k, log-uniform over k*kRange (sensitivity to neighbourhood size)
% and recomputes everything. Intervals are percentile intervals over replicates.
% With 'sources' on, the spread is also computed with one source varied at a time
% (dimension, sampling of anchor/frame, sampling of the curvature estimate, scale).
%
% WHAT THE ERROR BARS DO NOT COVER
%   - the test point's own noise: z is one observation. Use 'nNull' (below) to ask
%     whether the displacement exceeds what reference states themselves produce.
%   - which reference points are the k nearest (the kNN order is fixed per z).
%   - BIAS that the chosen corrections do not remove. In particular, with
%     curvature 'none' the anchor bias (ell^2/2)H is not in the interval; the
%     returned .curv.biasBound = ell^2/2 * ||H_hat|| bounds it (conservatively).
%   - temporal dependence among reference samples, unless 'refTime' and 'blockLen'
%     are given, in which case weights are drawn per time block.
%
% OPTIONS (name-value)
%   'k'           40        neighbourhood size for anchor and frame
%   'd'           {'mle','pr'}  tangent dimension: an integer (fixed, no uncertainty), or
%                           'twonn'  TwoNN, Facco et al. 2017 (local pool)
%                           'mle'    Levina-Bickel MLE, MacKay-Ghahramani pooling
%                           'pr'     participation ratio of the local covariance
%                           'gap'    largest eigenvalue ratio of the local covariance
%                           or a cell array of these, pooled: each replicate uses
%                           one at random, so disagreement between estimators
%                           widens the intervals rather than being averaged away.
%                           The default pools two estimators that fail for different
%                           reasons: the MLE over-counts when noise dominates at
%                           the nearest-neighbour scale; PR under-counts on strongly
%                           anisotropic patches. 'gap' over-counts on curved patches
%                           (the sagitta is the clearest gap) and 'twonn' is
%                           noise-sensitive; both are offered but not recommended
%                           alone. Prefer the estimators of refs 17-20 run on the full
%                           data where you can; pass the result as an integer, or
%                           pass the method here to propagate its uncertainty.
%   'kDim'        max(200, 5k)  pool size for the local dimension estimate
%   'mleK'        20        neighbours for the Levina-Bickel estimator
%   'dMax'        F-2       upper bound on d (d < F-1 leaves room for G and O)
%   'curvature'   'auto'    anchor-bias correction:
%                           'none'  no correction; .curv.biasBound reports the bound
%                           'qf'    subtract (ell^2/2) H from the quadratic fit
%                           'ms'    subtract (ell^2/2) H from multiscale regression
%                           'auto'  'ms' where the two estimators agree
%                                   (cos >= agreeTol) at the point estimate, else
%                                   'none'. Validated at d = 2 only (Table S22).
%   'agreeTol'    0.98      agreement threshold for 'auto'
%   'kCurv'       4k        neighbourhood for the curvature estimate. H is a property
%                           of the manifold at z, so it is estimated at this larger
%                           scale for signal-to-noise and applied at scale k as
%                           (ell_k^2/2) H. Too large and H varies across the patch.
%   'kgridMult'   [1/8 1/4 1/2 1]  multiscale grid, as multiples of kCurv
%   'density'     false     with 'ms': also subtract the tangential part of the
%                           multiscale slope, i.e. the density shift (ell^2/d) grad log p
%   'c6'          'analytic' which C6 sets .tier: 'analytic' (k||r||^2/ell^2,
%                           Proposition 3) or 'empirical' (||r||^2 over the
%                           bootstrap variance of the anchor; includes curvature
%                           and noise). Both are always returned.
%   'B'           200       replicates
%   'kRange'      [0.7 1.4] k is drawn log-uniformly over k*kRange; [1 1] disables
%   'alpha'       0.05      interval level (1 - alpha)
%   'interval'    'basic'   'basic': reflected about the point estimate, with the point
%                           estimate bias-corrected (2*theta_hat - mean theta*). The
%                           anchor's sampling jitter inflates every quadratic quantity
%                           (||r||^2, hence G, T, O, C6) once in the estimate and once
%                           more in each replicate; reflection removes that first-order
%                           bias. 'percentile': plain percentile interval about the
%                           uncorrected estimate (undercovers; kept for comparison).
%   'alignTol'    0.1       below this alignment G, O, g are undefined (NaN)
%   'sources'     true      per-source spread (adds 4*Bsource replicates)
%   'Bsource'     100
%   'nNull'       0         held-out reference points decomposed as test points
%                           with the point-estimate settings; gives p-values for
%                           g^2 and ||r_O||^2 against reference states themselves
%   'nullScope'   'local'   'local': nulls drawn from the kDim pool around z;
%                           'global': anywhere in A
%   'refTime'     []        nRef-by-1 sample times of A
%   'blockLen'    0         with refTime: weights drawn per block of this length
%   'testTime'    []        nTest-by-1 sample times of Z
%   'exclusion'   0         with refTime/testTime: reference samples closer than this
%                           in time to z (or to a null point) are not used
%   'seed'        []        rng seed
%   'keepBoot'    false     return the replicate matrices in .boot
%   'verbose'     true      print a summary table
%
% RETURNS a struct R. For each quantity Q in {G,T,O,g,normT,normO,align,C6}:
%   R.est.Q   nTest-by-1 point estimate (bias-corrected with 'basic')
%   R.raw.Q   nTest-by-1 uncorrected estimate
%   R.ci.Q    nTest-by-2 percentile interval
%   R.sd.Q    nTest-by-1 bootstrap SD
% plus
%   R.d.est, R.d.cont, R.d.prob (nTest-by-dMax), R.d.method
%   R.curv.mode (cellstr), .agree, .xi, .normHms, .normHqf, .biasBound
%   R.C6emp, R.fracDegenerate, R.tier (cellstr: 'good' C6>=20, 'fair' 5-20, 'poor' <5,
%     'degenerate' when a < alignTol at the point estimate)
%   R.null.pG, .pO, .O, .normO (medians of the null), when nNull > 0
%   R.src.names, R.src.G/.O/.g (nTest-by-4 SDs), when sources is on
%   R.opts

ip = inputParser;
ip.addParameter('k', 40);
ip.addParameter('d', {'mle','pr'});
ip.addParameter('kDim', []);
ip.addParameter('mleK', 20);
ip.addParameter('dMax', []);
ip.addParameter('curvature', 'auto');
ip.addParameter('agreeTol', 0.98);
ip.addParameter('kCurv', []);
ip.addParameter('kgridMult', [1/8 1/4 1/2 1]);
ip.addParameter('density', false);
ip.addParameter('c6', 'analytic');
ip.addParameter('B', 200);
ip.addParameter('kRange', [0.7 1.4]);
ip.addParameter('alpha', 0.05);
ip.addParameter('interval', 'basic');
ip.addParameter('alignTol', 0.1);
ip.addParameter('sources', true);
ip.addParameter('Bsource', 100);
ip.addParameter('nNull', 0);
ip.addParameter('nullScope', 'local');
ip.addParameter('refTime', []);
ip.addParameter('blockLen', 0);
ip.addParameter('testTime', []);
ip.addParameter('exclusion', 0);
ip.addParameter('seed', []);
ip.addParameter('keepBoot', false);
ip.addParameter('verbose', true);
ip.parse(varargin{:});
o = ip.Results;
if ~isempty(o.seed), rng_set(o.seed); end

[M, F] = size(Z);  nRef = size(A, 1);
if size(A, 2) ~= F, error('gto2_estimate:dim', 'A and Z must have the same number of columns.'); end
if isempty(o.dMax), o.dMax = F - 2; end
if isempty(o.kDim), o.kDim = max(200, 5*o.k); end
if isempty(o.kCurv), o.kCurv = 4*o.k; end
o.kDim = min(o.kDim, nRef - 1);
o.curvature = lower(o.curvature);
dm = o.d;  if ischar(dm), dm = {dm}; end
if isnumeric(dm), dm = {}; end
o.dMethods = lower(dm);
kHi   = ceil(max(o.kRange) * max(o.k, o.kCurv * max(o.kgridMult)));
P     = min(nRef, max(o.kDim, kHi) + 1);
if o.kCurv * min(o.kRange) * min(o.kgridMult) < 4
    warning('gto2_estimate:smallk', 'The smallest multiscale neighbourhood has fewer than 4 points.');
end
hasT = ~isempty(o.refTime);
if hasT
    o.refTime = o.refTime(:);
    if o.blockLen > 0, blk = floor((o.refTime - min(o.refTime)) / o.blockLen) + 1;
    else,              blk = (1:nRef).';
    end
else
    blk = (1:nRef).';
end
A2 = sum(A.^2, 2);

Q = {'G','T','O','g','normT','normO','align','C6'};
for q = 1:numel(Q)
    R.est.(Q{q}) = nan(M,1); R.raw.(Q{q}) = nan(M,1); R.ci.(Q{q}) = nan(M,2); R.sd.(Q{q}) = nan(M,1);
end
R.d.est = nan(M,1); R.d.cont = nan(M,1); R.d.prob = zeros(M, o.dMax); R.d.method = o.dMethods;
R.curv.mode = cell(M,1); R.curv.agree = nan(M,1); R.curv.xi = nan(M,1);
R.curv.normHms = nan(M,1); R.curv.normHqf = nan(M,1); R.curv.biasBound = nan(M,1);
R.C6emp = nan(M,1); R.fracDegenerate = nan(M,1); R.tier = cell(M,1);
if o.nNull > 0, R.null.pG = nan(M,1); R.null.pO = nan(M,1); R.null.O = nan(M,1); R.null.normO = nan(M,1); end
srcNames = {'dimension','sampling','curvature','scale'};
if o.sources
    R.src.names = srcNames;
    R.src.G = nan(M,4); R.src.O = nan(M,4); R.src.g = nan(M,4);
end
if o.keepBoot, R.boot = cell(M,1); end

for i = 1:M
    z = Z(i,:).';
    allow = true(nRef,1);
    if hasT && ~isempty(o.testTime) && o.exclusion > 0
        allow = abs(o.refTime - o.testTime(i)) >= o.exclusion;
    end
    idx = pool_of(z, A, A2, allow, P);
    X = A(idx,:);  bX = blk(idx);

    % ---------- dimension: per-point statistics on the local pool ----------
    DS = dim_stats(A, A2, idx(1:o.kDim), o, hasT, allow);
    [d0, dc0] = dim_point(DS, o);
    R.d.est(i) = d0;  R.d.cont(i) = dc0;

    % ---------- point estimate (unit weights) ----------
    w1 = ones(size(X,1),1);
    mode0 = o.curvature;
    K0 = gto2_kern(z, X, w1, w1, d0, o.k, o, 'none');
    R.curv.agree(i) = K0.agree;  R.curv.xi(i) = K0.xi;
    R.curv.normHms(i) = norm(K0.Hms); R.curv.normHqf(i) = norm(K0.Hqf);
    if strcmp(mode0, 'auto')
        if isfinite(K0.agree) && K0.agree >= o.agreeTol, mode0 = 'ms'; else, mode0 = 'none'; end
    end
    R.curv.mode{i} = mode0;
    if strcmp(mode0, 'none')
        R.curv.biasBound(i) = K0.ell2/2 * norm(K0.Hms);
    else
        K0 = gto2_kern(z, X, w1, w1, d0, o.k, o, mode0);
    end
    for q = 1:numel(Q), R.raw.(Q{q})(i) = K0.(Q{q}); end

    % ---------- joint bootstrap ----------
    [Bm, muB, dB] = run_boot(z, X, bX, DS, o, mode0, o.B, [1 1 1 1]);
    fin = isfinite(Bm(:,1));
    R.fracDegenerate(i) = 1 - mean(fin);
    for q = 1:numel(Q)
        v = Bm(:,q);  v = v(isfinite(v));  x0 = K0.(Q{q});
        if any(strcmp(Q{q}, {'normT','normO'})), v = v.^2; x0 = x0^2; end   % work on energies
        if numel(v) >= 10 && isfinite(x0)
            qq = prctile_(v, 100*[o.alpha/2, 1-o.alpha/2]);
            if strcmpi(o.interval, 'basic')
                % reflect about the point estimate: the anchor's sampling jitter adds
                % energy to every quadratic quantity once in the estimate and once
                % more in each replicate, so (theta* - theta_hat) mirrors
                % (theta_hat - theta). This removes that first-order bias.
                ci = [2*x0 - qq(2), 2*x0 - qq(1)];  xe = 2*x0 - mean(v);
            else
                ci = qq;  xe = x0;
            end
            if any(strcmp(Q{q}, {'G','T','O','align'})), ci = min(max(ci,0),1); xe = min(max(xe,0),1); end
            if any(strcmp(Q{q}, {'normT','normO','C6'})), ci = max(ci,0); xe = max(xe,0); end
            if any(strcmp(Q{q}, {'normT','normO'})), ci = sqrt(ci); xe = sqrt(xe); v = sqrt(v); end
            R.ci.(Q{q})(i,:) = ci;  R.est.(Q{q})(i) = xe;  R.sd.(Q{q})(i) = std(v);
        else
            R.est.(Q{q})(i) = x0;
        end
    end
    for dd = 1:o.dMax, R.d.prob(i,dd) = mean(dB == dd); end
    Cmu = cov(muB);
    R.C6emp(i) = K0.rnorm2 / max(trace(Cmu), eps);
    if o.keepBoot, R.boot{i} = struct('vals', Bm, 'names', {Q}, 'd', dB); end

    % ---------- one source at a time ----------
    if o.sources
        for s = 1:4
            on = zeros(1,4); on(s) = 1;
            Bs = run_boot(z, X, bX, DS, o, mode0, o.Bsource, on);
            R.src.G(i,s) = nstd(Bs(:,1));  R.src.O(i,s) = nstd(Bs(:,3));  R.src.g(i,s) = nstd(Bs(:,4));
        end
    end

    % ---------- null: held-out reference states ----------
    if o.nNull > 0
        if strcmpi(o.nullScope, 'local'), cand = idx(1:o.kDim); else, cand = find(allow); end
        cand = cand(randperm(numel(cand), min(o.nNull, numel(cand))));
        gN = nan(numel(cand),1); oN = nan(numel(cand),1); ON = nan(numel(cand),1);
        for j = 1:numel(cand)
            zj = A(cand(j),:).';
            al = true(nRef,1); al(cand(j)) = false;
            if hasT && o.exclusion > 0, al = al & abs(o.refTime - o.refTime(cand(j))) >= o.exclusion; end
            ij = pool_of(zj, A, A2, al, P);
            Kj = gto2_kern(zj, A(ij,:), ones(numel(ij),1), ones(numel(ij),1), d0, o.k, o, mode0);
            gN(j) = Kj.g^2;  oN(j) = Kj.normO^2;  ON(j) = Kj.O;
        end
            R.null.pG(i)    = (1 + sum(gN >= K0.g^2))     / (1 + sum(isfinite(gN)));
        R.null.pO(i)    = (1 + sum(oN >= K0.normO^2)) / (1 + sum(isfinite(oN)));
        R.null.O(i)     = median(ON(isfinite(ON)));
        R.null.normO(i) = sqrt(median(oN(isfinite(oN))));
    end

    c6 = R.est.C6(i);  if strcmpi(o.c6, 'empirical'), c6 = R.C6emp(i); end
    if ~isfinite(R.est.G(i)),  R.tier{i} = 'degenerate';
    elseif c6 >= 20,           R.tier{i} = 'good';
    elseif c6 >= 5,            R.tier{i} = 'fair';
    else,                      R.tier{i} = 'poor';
    end
end
R.opts = o;
if o.verbose, print_summary(R); end
end

% =====================================================================
function [Bm, muB, dB] = run_boot(z, X, bX, DS, o, mode0, nb, on)
% on = [dimension sampling curvature scale]: which sources vary.
F = size(X,2);  P = size(X,1);
Bm = nan(nb, 8);  muB = nan(nb, F);  dB = nan(nb,1);
[ub, ~, ib] = unique(bX);
[dfix, ~] = dim_point(DS, o);
for b = 1:nb
    if on(2), w  = dirichlet_w(ib, numel(ub)); else, w  = ones(P,1); end
    if on(3), wc = dirichlet_w(ib, numel(ub)); else, wc = ones(P,1); end
    if on(2) && on(3), wc = w; end          % joint run: one draw moves everything
    if on(1), d = dim_draw(DS, o);  else, d = dfix; end
    if on(4)
        k = round(o.k * exp(log(o.kRange(1)) + rand*diff(log(o.kRange))));
    else
        k = o.k;
    end
    k = max(min(k, P - 1), d + 3);
    K = gto2_kern(z, X, w, wc, d, k, o, mode0);
    Bm(b,:) = [K.G K.T K.O K.g K.normT K.normO K.align K.C6];
    muB(b,:) = K.mu.';  dB(b) = d;
end
end

% =====================================================================
function DS = dim_stats(A, A2, pidx, o, hasT, allow)
% Per-point statistics on the local pool from which each estimator is a weighted
% function, so the Bayesian bootstrap over pool points gives its uncertainty.
DS.methods = o.dMethods;  DS.F = size(A,2);
Xp = A(pidx,:);  n = numel(pidx);
need = any(ismember(o.dMethods, {'twonn','mle'}));
if need
    m = max(2, o.mleK);
    nd = zeros(n, m);
    for c0 = 1:50:n
        ii = c0:min(n, c0+49);
        D2 = sum(Xp(ii,:).^2, 2) + A2.' - 2*Xp(ii,:)*A.';
        D2(:, ~allow) = Inf;
        for t = 1:numel(ii), D2(t, pidx(ii(t))) = Inf; end
        D2 = sort(max(D2, 0), 2);
        nd(ii,:) = sqrt(D2(:, 1:m));
    end
    nd = max(nd, eps);
    lmu = log(nd(:,2) ./ nd(:,1));                 % TwoNN: log(r2/r1) ~ Exp(d)
    keep = lmu <= prctile_(lmu, 90) & lmu > 0;    % drop the heaviest 10% (Facco et al.)
    DS.twonn = lmu;  DS.twonnKeep = keep;
    DS.mle = mean(log(nd(:,m) ./ nd(:,1:m-1)), 2); % Levina-Bickel inverse estimate per point
end
DS.Xp = Xp;
end

function x = dim_cont(DS, meth, w)
switch meth
    case 'twonn'
        kk = DS.twonnKeep;  x = sum(w(kk)) / sum(w(kk).*DS.twonn(kk));
    case 'mle'
        x = sum(w) / sum(w.*DS.mle);                % MacKay-Ghahramani: average the inverses
    case {'pr','gap'}
        X = DS.Xp;  wn = w / sum(w);
        mu = wn.'*X;  Y = (X - mu) .* sqrt(wn);
        lam = sort(svd(Y).^2, 'descend');
        if strcmp(meth, 'pr')
            x = sum(lam)^2 / sum(lam.^2);
        else
            jm = min(numel(lam)-1, DS.F - 2);
            [~, x] = max(lam(1:jm) ./ max(lam(2:jm+1), eps));
        end
    otherwise
        error('gto2_estimate:dmethod', 'Unknown dimension method ''%s''.', meth);
end
end

function [d, x] = dim_point(DS, o)
if isnumeric(o.d), d = o.d; x = o.d; return, end
n = size(DS.Xp,1);  xs = zeros(numel(DS.methods),1);
for j = 1:numel(DS.methods), xs(j) = dim_cont(DS, DS.methods{j}, ones(n,1)); end
x = median(xs);
d = min(max(round(x), 1), o.dMax);
end

function d = dim_draw(DS, o)
if isnumeric(o.d), d = o.d; return, end
n = size(DS.Xp,1);
meth = DS.methods{randi(numel(DS.methods))};
x = dim_cont(DS, meth, -log(rand(n,1)));
d = floor(x) + (rand < x - floor(x));          % stochastic rounding
d = min(max(d, 1), o.dMax);
end

% =====================================================================
function idx = pool_of(z, A, A2, allow, P)
D2 = A2 - 2*A*z + z.'*z;
D2(~allow) = Inf;
[~, ord] = sort(D2);
idx = ord(1:min(P, sum(allow)));
end

function w = dirichlet_w(ib, nb)
g = -log(rand(nb,1));          % Exp(1) per block: flat Dirichlet after normalising
w = g(ib);
end

function s = nstd(v)
v = v(isfinite(v));  s = NaN;  if numel(v) >= 10, s = std(v); end
end

function y = prctile_(v, p)
% percentiles without toolboxes (linear interpolation, as MATLAB's prctile)
v = sort(v(:));  n = numel(v);
y = zeros(size(p));
for j = 1:numel(p)
    h = (n) * p(j)/100 + 0.5;
    if h <= 1, y(j) = v(1); elseif h >= n, y(j) = v(n);
    else, lo = floor(h); y(j) = v(lo) + (h - lo)*(v(lo+1) - v(lo)); end
end
end

function rng_set(s)
try, rng(s); catch, end
end

% =====================================================================
function print_summary(R)
M = numel(R.est.G);
fprintf('\n gto2_estimate: %d test point(s), %d%% intervals, d by %s, curvature %s\n', ...
    M, round(100*(1-R.opts.alpha)), dlabel(R), R.opts.curvature);
fprintf(' %4s %3s %-6s %-22s %-22s %-22s %8s %6s %-10s\n', 'i', 'd', 'curv', 'G', 'O', 'g', 'C6', 'a', 'tier');
for i = 1:M
    fprintf(' %4d %3d %-6s %-22s %-22s %-22s %8.1f %6.2f %-10s\n', i, R.d.est(i), R.curv.mode{i}, ...
        ci_str(R.est.G(i), R.ci.G(i,:)), ci_str(R.est.O(i), R.ci.O(i,:)), ci_str(R.est.g(i), R.ci.g(i,:)), ...
        R.est.C6(i), R.est.align(i), R.tier{i});
end
if isfield(R, 'src')
    fprintf('\n spread of O by source (SD): %s\n', strjoin(R.src.names, ' / '));
    for i = 1:M
        fprintf(' %4d  %s   (joint %.3f)\n', i, sprintf('%.3f  ', R.src.O(i,:)), R.sd.O(i));
    end
end
if isfield(R, 'null')
    fprintf('\n null (held-out reference states): p(g^2), p(||r_O||^2)\n');
    for i = 1:M, fprintf(' %4d  %.3f  %.3f\n', i, R.null.pG(i), R.null.pO(i)); end
end
fprintf('\n');
end

function s = dlabel(R)
if isempty(R.d.method), s = sprintf('fixed d = %d', R.opts.d); else, s = strjoin(R.d.method, '+'); end
end

function s = ci_str(x, c)
s = sprintf('%.3f [%.3f, %.3f]', x, c(1), c(2));
end
