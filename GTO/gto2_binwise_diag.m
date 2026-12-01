function D = gto2_binwise_diag(R, X, varargin)
% GTO2_BINWISE_DIAG  Sanity checks for one gto2_binwise run, with PASS/WARN/FAIL.
%
% D = GTO2_BINWISE_DIAG(R, X) checks the assumptions behind R = gto2_binwise(X, t, ...)
% on the data themselves. X must be the same rate matrix (Hz); counts are recovered
% as X * binSize, so binSize must match the binning.
%
%  1 dimension     d used vs the spike-split signal dimension (gto2_dim_splitspike),
%                  local at k and 3k. Spectrum estimators on raw rates count
%                  Poisson-noise dimensions; this one does not. It uses a third of
%                  the spikes, so it under-counts when signal is weak (check 2
%                  then decides whether there is structure at all).
%  2 frame         stability of the d-dimensional frame between two independent
%                  thirds of the spikes (neighbours selected on the remaining third):
%                  0 = chance, 1 = identical. Thirds are noisier than the full data,
%                  so this is a lower bound.
%  3 neighbours    median time lag to the k neighbours. Lags just beyond the
%                  exclusion window mean the "manifold" at each bin is its own
%                  recent past (slow drift), not recurring states.
%  4 null fit      p-value histogram and pi0 = 2*P(p > 0.5): ~1 when most bins are
%                  null and the empirical null fits; >1.1 means the null is too wide
%                  (conservative), well below 1 means it is too narrow or most bins
%                  are off-manifold.
%  5 alignment     fraction of bins with a < alignTol (G, O undefined there)
%  6 C6            distribution of the conditioning index (tiers good/fair/poor)
%  7 curvature     fraction corrected; uncorrected anchor bias relative to ||r||
%  8 rate          Spearman correlation of z_O with the summed rate (z_G is reported
%                  but is rate-dependent by construction)
%  9 spike-in      positive control: novel patterns and gain changes injected into
%                  random bins of THESE data, and the analysis rerun. Gives power
%                  (FDR and uncorrected), the score shift in null-SD units, and
%                  cross-talk at this noise level.
% 10 shuffle       negative control: each cell circularly shifted by its own random
%                  lag (keeps rates and autocorrelation, destroys co-activity). Off
%                  and gain calls should stay at the FDR floor.
%
% OPTIONS
%   'binSize'      []     s; [] = median(diff(R.t))
%   'nSub'         100    bins for the frame-stability check
%   'spikeIn'      true
%   'nEvents'      20     injected events per type
%   'novelCells'   0.1    fraction of cells in an injected novel pattern
%   'novelFactor'  3      each such cell gets extra rate = novelFactor x its mean rate;
%                         a vector gives a detection curve (one rerun per value)
%   'gainFactor'   1.5    injected gain (extra spikes in proportion to the bin's own);
%                         scalar, or a vector paired with novelFactor
%   'shuffle'      true
%   'plot'         true
%   'seed'         1
%
% RETURNS D.checks (cell array: name, value, verdict, note), D.splitspike,
% D.frameOverlap, D.spikeIn, D.shuffle, and prints the checklist.

ip = inputParser;
ip.addParameter('binSize', []);  ip.addParameter('nSub', 100);
ip.addParameter('spikeIn', true);  ip.addParameter('nEvents', 20);
ip.addParameter('novelCells', 0.1);  ip.addParameter('novelFactor', 3);  ip.addParameter('gainFactor', 1.5);
ip.addParameter('shuffle', true);  ip.addParameter('plot', true);  ip.addParameter('seed', 1);
ip.parse(varargin{:});  q = ip.Results;
try, rng(q.seed); catch, end
o = R.opts;  t = R.t;  [N, F] = size(X);
if isempty(q.binSize), q.binSize = median(diff(t)); end
Cn = round(max(X, 0) * q.binSize);
ok = R.tested & isfinite(R.pO);
D.checks = {};

% ---------- 1 dimension ----------
ref = R.isRef;
S = gto2_dim_splitspike(Cn(ref,:), 'k', o.k, 't', t(ref), 'exclusion', o.exclusion, 'nLocal', 100, 'seed', q.seed);
S3 = gto2_dim_splitspike(Cn(ref,:), 'k', min(3*o.k, sum(ref) - 2*ceil(o.exclusion/q.binSize) - 1), 't', t(ref), ...
                         'exclusion', o.exclusion, 'nLocal', 100, 'nPerm', 10, 'seed', q.seed);
S.dLocal3k = S3.dLocal;  S.dLocal3kMed = S3.dLocalMed;  S.dLocal3kIQR = S3.dLocalIQR;
D.splitspike = S;
note = sprintf('local median %g [IQR %g-%g] at k, %g [IQR %g-%g] at 3k; global %d; used %d', ...
    S.dLocalMed, S.dLocalIQR, S3.dLocalMed, S3.dLocalIQR, S.d, R.d);
% compare with the decomposition's own scale k; fall back to 3k only when the test
% at k finds nothing (it is conservative) and 3k is still local (< a quarter of bins)
useRef = S;  sc = 'k';
if S.dLocalMed == 0 && 3*o.k <= sum(ref)/4, useRef = struct('dLocalMed', S3.dLocalMed, 'dLocalIQR', S3.dLocalIQR); sc = '3k'; end
if 3*o.k > sum(ref)/4, note = [note ' (3k is not local here)']; end
if S.dLocalSaturated > 0.5 || S.saturated
    v = 'WARN';  note = [note '. Estimate at its cap: a lower bound only'];
elseif useRef.dLocalMed == 0
    v = 'WARN';  note = [note '. Local test found nothing (it uses a third of the spikes, so it is conservative): see frame'];
elseif R.d > useRef.dLocalIQR(2) + 1
    v = 'WARN';  note = [note sprintf('. d is above the %s-scale signal dimension: likely counts noise dimensions', sc)];
elseif R.d < useRef.dLocalIQR(1) - 1
    v = 'WARN';  note = [note sprintf('. d is below the %s-scale signal dimension: tangential variance booked as O', sc)];
else
    v = 'PASS';
end
add('dimension', sprintf('%d vs %g/%g', R.d, S.dLocalMed, S3.dLocalMed), v, note);

% ---------- 2 frame stability ----------
d = R.d;  ov = nan(q.nSub,1);  ch = d / F;
[Ssel, A3, B3] = thin3(Cn);
Ss2 = sum(Ssel.^2, 2);  refIdx = find(ref);
pick = find(ok);  pick = pick(randperm(numel(pick), min(q.nSub, numel(pick))));
for j = 1:numel(pick)
    i = pick(j);
    D2 = Ss2(refIdx) + Ss2(i) - 2*Ssel(refIdx,:)*Ssel(i,:).';
    D2(abs(t(refIdx) - t(i)) < o.exclusion) = Inf;  D2(refIdx == i) = Inf;
    [~, ord] = sort(D2);  nb = refIdx(ord(1:o.k));
    VA = topk(A3(nb,:), d);  VB = topk(B3(nb,:), d);
    ov(j) = (norm(VA.'*VB, 'fro')^2 / d - ch) / (1 - ch);
end
D.frameOverlap = ov;  mo = median(ov(isfinite(ov)));
if mo >= 0.5, v = 'PASS'; elseif mo >= 0.2, v = 'WARN'; else, v = 'FAIL'; end
nt = sprintf('median overlap between independent thirds, 0 = chance (%.2f raw)', ch);
if mo < 0.2, nt = [nt '. The frame is noise: no reproducible manifold at this k and d']; end
add('frame', sprintf('%.2f', mo), v, nt);

% ---------- 3 neighbour lags ----------
lag = R.nbLag(ok);  f2 = mean(lag < 2*o.exclusion);
if f2 > 0.5, v = 'WARN'; else, v = 'PASS'; end
add('neighbours', sprintf('%.0f s', median(lag)), v, ...
    sprintf('median lag to the k neighbours (exclusion %g s); %.0f%% of bins within 2x exclusion', o.exclusion, 100*f2));

% ---------- 4 null fit ----------
p = R.pO(ok);  pi0 = min(2, 2*mean(p > 0.5));  f05 = mean(p < 0.05);
if pi0 > 1.1, v = 'WARN'; note = 'null wider than the bulk: conservative';
elseif pi0 < 0.8, v = 'WARN'; note = 'many small p: null too narrow, or most bins differ';
else, v = 'PASS'; note = ''; end
add('null fit', sprintf('pi0 %.2f', pi0), v, sprintf('P(p_O<.05) = %.3f; null centre %.2f, scale %.2f %s', ...
    f05, R.null.centerO, R.null.scaleO, note));

% ---------- 5 alignment ----------
fa = mean(R.align(R.tested & isfinite(R.align)) < o.alignTol);
if fa > 0.05, v = 'WARN'; else, v = 'PASS'; end
add('alignment', sprintf('%.1f%%', 100*fa), v, sprintf('bins with a < %.2f; median a %.2f', o.alignTol, median(R.align(ok))));

% ---------- 6 C6 ----------
c6 = R.C6(ok);
add('C6', sprintf('median %.1f', median(c6)), 'INFO', sprintf(['good (>=20) %.0f%%, fair %.0f%%, poor (<5) %.0f%%. ' ...
    'C6 measures the displacement against the anchor''s jitter only; it does not include the bin''s own ' ...
    'spiking noise, which the null handles'], 100*mean(c6 >= 20), 100*mean(c6 >= 5 & c6 < 20), 100*mean(c6 < 5)));

% ---------- 7 curvature ----------
rn = sqrt(R.normT.^2 + R.g.^2 + R.normO.^2);
bb = R.biasBound(ok) ./ rn(ok);  bb = bb(isfinite(bb));
fc = mean(R.curvMode(ok) > 0);  mb = median(bb);
if isempty(bb), mb = 0; end
if mb > 0.2, v = 'WARN'; else, v = 'PASS'; end
add('curvature', sprintf('%.0f%% corrected', 100*fc), v, sprintf('uncorrected anchor bias bound / ||r||: median %.2f', mb));

% ---------- 8 rate confound ----------
rO = spear(R.zO(ok), R.rate(ok));  rG = spear(R.zG(ok), R.rate(ok));
if abs(rO) > 0.3, v = 'WARN'; else, v = 'PASS'; end
add('rate', sprintf('%.2f', rO), v, sprintf(['Spearman of z_O with summed rate (z_G: %.2f, expected to be ' ...
    'positive, since a gain change is a rate change)'], rG));

% ---------- 9 positive control ----------
% One rerun per (novelFactor, gainFactor) pair; vectors give a detection curve.
% Besides the FDR call, report the uncorrected rate p < .05 and the mean shift of
% the score (in null-SD units) at the injected bins: the effect size, which can be
% clear even when single bins do not survive FDR.
D.spikeIn = [];
if q.spikeIn
    nf = numel(q.novelFactor);  gf = q.gainFactor;  if isscalar(gf), gf = repmat(gf, 1, nf); end
    zs = @(z, RR, w) (z - RR.null.(['center' w])) / RR.null.(['scale' w]);
    for m = 1:nf
        cand = find(ok);  cand = cand(randperm(numel(cand), min(2*q.nEvents, numel(cand))));
        nov = cand(1:floor(end/2));  gai = cand(floor(end/2)+1:end);
        X2 = X;  mr = mean(X(ref,:), 1);  nc = max(1, round(q.novelCells*F));
        for i = nov.'
            cc = randperm(F, nc);
            X2(i,cc) = X2(i,cc) + poiss(q.novelFactor(m) * mr(cc) * q.binSize) / q.binSize;
        end
        for i = gai.'
            X2(i,:) = X2(i,:) + poiss((gf(m) - 1) * X(i,:) * q.binSize) / q.binSize;
        end
        R2 = rerun(R, X2);
        rest = ok;  rest([nov; gai]) = false;
        s = struct('novelFactor', q.novelFactor(m), 'gainFactor', gf(m), ...
            'novelOff', mean(R2.off(nov)), 'novelP05', mean(R2.pO(nov) < 0.05), ...
            'novelDz', mean(zs(R2.zO(nov), R2, 'O') - zs(R.zO(nov), R, 'O')), ...
            'novelGainUp', mean(R2.gainUp(nov)), ...
            'gainUp', mean(R2.gainUp(gai)), 'gainP05', mean(R2.pG(gai) < 0.05 & R2.g(gai) > 0), ...
            'gainDz', mean(zs(R2.zG(gai), R2, 'G') - zs(R.zG(gai), R, 'G')), ...
            'gainOff', mean(R2.off(gai)), 'restOff', mean(R2.off(rest)));
        D.spikeIn = [D.spikeIn; s];
        add('spike-in', sprintf('novel %.0f%%, gain %.0f%%', 100*s.novelOff, 100*s.gainUp), 'INFO', ...
            sprintf(['novel (%.0f%% of cells at +%gx mean rate): FDR %.0f%%, p<.05 %.0f%%, shift %+.1f SD; ' ...
                     'gain x%g: FDR %.0f%%, p<.05 %.0f%%, shift %+.1f SD; gain called off %.0f%%, novel called gain-up %.0f%%'], ...
            100*q.novelCells, s.novelFactor, 100*s.novelOff, 100*s.novelP05, s.novelDz, ...
            s.gainFactor, 100*s.gainUp, 100*s.gainP05, s.gainDz, 100*s.gainOff, 100*s.novelGainUp));
    end
end

% ---------- 10 negative control ----------
D.shuffle = [];
if q.shuffle
    X3 = X;
    for c = 1:F, X3(:,c) = circshift(X(:,c), randi([ceil(N/10), N - ceil(N/10)])); end
    R3 = rerun(R, X3);  m3 = R3.tested & isfinite(R3.pO);
    D.shuffle = struct('off', mean(R3.off(m3)), 'gain', mean(R3.gainUp(m3) | R3.gainDown(m3)), 'p05', mean(R3.pO(m3) < 0.05));
    s = D.shuffle;
    if s.off > 0.01 || s.gain > 0.02, v = 'WARN'; else, v = 'PASS'; end
    add('shuffle', sprintf('off %.1f%%', 100*s.off), v, sprintf('circularly shifted cells: gain calls %.1f%%, P(p_O<.05) %.3f', 100*s.gain, s.p05));
end

% ---------- print ----------
fprintf('\n gto2_binwise_diag: d = %d, k = %d, exclusion %g s, %d bins\n', R.d, o.k, o.exclusion, sum(ok));
for j = 1:size(D.checks,1)
    fprintf('  %-5s %-11s %-22s %s\n', D.checks{j,3}, D.checks{j,1}, D.checks{j,2}, D.checks{j,4});
end
fprintf('\n');

if q.plot
    figure('Color','w');
    subplot(2,3,1); n = min(numel(S.lambda), 3*max(S.d,5));
    plot(1:n, S.lambda(1:n), 'k.-', 1:n, S.thr(1:n), 'r-'); xline(R.d, 'b:');
    xlabel('rank'); ylabel('cross-cov eigenvalue'); title('1 signal spectrum (global)'); legend('data','null','d used');
    subplot(2,3,2); histogram(ov, 20); xlabel('frame overlap (0 = chance)'); title('2 frame stability');
    subplot(2,3,3); histogram(R.nbLag(ok), 40); xline(o.exclusion, 'r'); xlabel('median neighbour lag (s)'); title('3 neighbours');
    subplot(2,3,4); histogram(p, 0:0.05:1); xlabel('p_O'); title(sprintf('4 null fit, pi0 = %.2f', pi0));
    subplot(2,3,5); z = sort((R.zO(ok) - R.null.centerO)/R.null.scaleO); nz = numel(z);
    plot(sqrt(2)*erfinv(2*((1:nz).' - 0.5)/nz - 1), z, 'k.'); hold on; plot([-4 4], [-4 4], 'r');
    xlabel('Gaussian quantile'); ylabel('z_O (null scale)'); title('4 null fit, QQ');
    subplot(2,3,6); plot(R.rate(ok), R.zO(ok), '.', 'MarkerSize', 2); xlabel('summed rate (Hz)'); ylabel('z_O');
    title(sprintf('8 rate, rho = %.2f', rO));
end

    function add(name, val, verdict, note)
        D.checks(end+1,:) = {name, val, verdict, note};
    end
end

% =====================================================================
function R2 = rerun(R, X2)
o = R.opts;
R2 = gto2_binwise(X2, R.t, 'd', R.d, 'k', o.k, 'kCurv', o.kCurv, 'kgridMult', o.kgridMult, ...
    'curvature', o.curvature, 'agreeTol', o.agreeTol, 'density', o.density, 'alignTol', o.alignTol, ...
    'exclusion', o.exclusion, 'refMask', o.refMask, 'testMask', o.testMask, 'nullK', o.nullK, ...
    'alpha', o.alpha, 'normalize', o.normalize, 'pMethod', o.pMethod, 'chunk', o.chunk, 'verbose', false);
end

function V = topk(Y, d)
Y = Y - mean(Y, 1);
[V, L] = eig(Y.'*Y);  [~, s] = sort(diag(L), 'descend');  V = V(:, s(1:d));
end

function [S, A, B] = thin3(C)
S = bin_(C, 1/3);  Rm = C - S;  A = bin_(Rm, 1/2);  B = Rm - A;
end

function A = bin_(C, p)
A = zeros(size(C));
for j = 1:max(C(:)), A = A + ((C >= j) & (rand(size(C)) < p)); end
end

function k = poiss(L)
k = zeros(size(L));  E = exp(-L);  P = ones(size(L));  act = L > 0;
while any(act(:))
    u = rand(size(P));  P(act) = P(act) .* u(act);  act = act & (P > E);  k(act) = k(act) + 1;
end
end

function r = spear(a, b)
f = isfinite(a) & isfinite(b);  a = rk(a(f));  b = rk(b(f));
r = sum((a - mean(a)).*(b - mean(b))) / sqrt(sum((a - mean(a)).^2) * sum((b - mean(b)).^2));
end

function r = rk(x)
[~, o] = sort(x);  r = zeros(size(x));  r(o) = 1:numel(x);
end
