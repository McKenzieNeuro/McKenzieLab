function S = gto2_binsummary(R, mask, varargin)
% GTO2_BINSUMMARY  Summaries of gto2_binwise output over a set of bins, with
% block-bootstrap error bars that respect temporal dependence between bins.
%
% S = GTO2_BINSUMMARY(R, mask) summarises the tested bins selected by mask
% (logical nBins-by-1, e.g. R.t < 100 for the first 100 s). Statistics:
%   Gpool, Opool, Tpool   energy-weighted fractions: sum g^2 / sum ||r||^2, etc.
%                         Preferred: bins with tiny displacements, whose fractions
%                         are mostly noise, contribute little.
%   Gmean, Omean          plain means of the per-bin fractions
%   fracOff               fraction of bins called off-manifold (R.off)
%   fracGainUp/Down       fraction with a significant gain-axis displacement
%   gMean                 mean signed gain coordinate (Hz)
%   zOmean, zGmean        mean scores, on the scale of the fitted null (about 0
%                         under the null; slightly below 0 for zO, whose null is
%                         left-skewed, so compare epochs rather than test against 0).
%                         The most sensitive epoch-level statistics: single 100-ms
%                         bins have little power after FDR, but their scores pool.
%   excessOff             (fraction with p_O < .05 - 0.05) / 0.95: an estimate of
%                         the proportion of off-manifold bins that, unlike fracOff,
%                         does not depend on per-bin power surviving FDR
% Each comes with a (1-alpha) percentile interval from resampling contiguous time
% blocks of 'blockLen' seconds with replacement.
%
% OPTIONS  'blockLen' 30 (s)   'B' 2000   'alpha' 0.05   'seed' []
%
% RETURNS S.names, S.est (1-by-nStat), S.ci (2-by-nStat), S.n (bins), S.nBlocks,
% and S.(name) = [est lo hi] for each statistic.

ip = inputParser;
ip.addParameter('blockLen', 30);
ip.addParameter('B', 2000);
ip.addParameter('alpha', 0.05);
ip.addParameter('seed', []);
ip.parse(varargin{:});
o = ip.Results;
if ~isempty(o.seed), try, rng(o.seed); catch, end, end

m = mask(:) & R.tested & isfinite(R.O) & isfinite(R.pO);
f = find(m);
rn2 = R.normT.^2 + R.g.^2 + R.normO.^2;
% scores on the scale of the fitted null (Efron), so 0 = typical and epochs and
% sessions are comparable
zO = R.zO;  zG = R.zG;
if isfield(R, 'null') && isfinite(R.null.scaleO)
    zO = (zO - R.null.centerO) / R.null.scaleO;
    zG = (zG - R.null.centerG) / R.null.scaleG;
end
V = [R.g(f).^2, R.normT(f).^2, R.normO(f).^2, rn2(f), R.G(f), R.O(f), ...
     R.off(f), R.gainUp(f), R.gainDown(f), R.g(f), zO(f), zG(f), R.pO(f) < 0.05];
S.names = {'Gpool','Tpool','Opool','Gmean','Omean','fracOff','fracGainUp','fracGainDown','gMean', ...
           'zOmean','zGmean','excessOff'};
S.n = numel(f);
blk = floor((R.t(f) - min(R.t(f))) / o.blockLen) + 1;
[ub, ~, ib] = unique(blk);  nb = numel(ub);  S.nBlocks = nb;
% per-block sums, so each replicate is a weighted sum over blocks
Sb = zeros(nb, size(V,2));  cnt = accumarray(ib, 1, [nb 1]);
for j = 1:size(V,2), Sb(:,j) = accumarray(ib, V(:,j), [nb 1]); end
S.est = stat(sum(Sb,1), sum(cnt));
Bm = zeros(o.B, numel(S.names));
for b = 1:o.B
    pick = randi(nb, nb, 1);
    w = accumarray(pick, 1, [nb 1]);
    Bm(b,:) = stat(w.'*Sb, w.'*cnt);
end
S.ci = [prctile_(Bm, 100*o.alpha/2); prctile_(Bm, 100*(1-o.alpha/2))];
for j = 1:numel(S.names), S.(S.names{j}) = [S.est(j) S.ci(:,j).']; end
end

function s = stat(t, n)
% t: column sums of [g2 rT2 rO2 rn2 G O off up down g zO zG p05]
s = [t(1)/t(4), t(2)/t(4), t(3)/t(4), t(5)/n, t(6)/n, t(7)/n, t(8)/n, t(9)/n, t(10)/n, ...
     t(11)/n, t(12)/n, (t(13)/n - 0.05)/0.95];
end

function y = prctile_(M, p)
M = sort(M, 1);  n = size(M,1);
h = n*p/100 + 0.5;  lo = min(max(floor(h),1),n);  hi = min(lo+1, n);
y = M(lo,:) + (h - lo) .* (M(hi,:) - M(lo,:));
if h <= 1, y = M(1,:); elseif h >= n, y = M(n,:); end
end
