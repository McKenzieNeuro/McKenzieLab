function S = gto2_dim_splitspike(C, varargin)
% GTO2_DIM_SPLITSPIKE  Signal dimension of spike-count data, free of Poisson noise.
%
% S = GTO2_DIM_SPLITSPIKE(C) takes spike COUNTS C (nBins-by-nCells, non-negative
% integers) and splits every count by binomial thinning into two halves A and B.
% For Poisson (or Cox) spiking the halves are independent given the underlying
% rates, so their cross-covariance estimates the covariance of the rates with no
% Poisson-noise term on the diagonal. Its diagonal still holds each cell's PRIVATE
% rate variance (bursting, phase locking, any single-cell extra-Poisson
% variability), which both halves share, so the diagonal is removed and only
% covariance between cells is analysed. The null keeps each cell's own variance
% and destroys co-activity: each cell's two halves are shifted in time together,
% by a lag drawn separately for each cell (parallel analysis). d = number of
% leading eigenvalues above the (1-alpha) quantile of their null counterparts:
% the number of SHARED dimensions. Without these two steps private variance counts
% as signal and d runs to its cap.
%
% Spectrum-based estimators applied to the raw rates (participation ratio, gap)
% count noise dimensions: with Poisson noise the raw covariance is the signal
% covariance plus diag(rate/binSize), which lifts every eigenvalue.
%
% LOCAL ESTIMATE ('k' given): the same test inside kNN neighbourhoods. Counts are
% thinned three ways: neighbours are SELECTED on one third and the cross-covariance
% is computed from the other two. Selecting on all the spikes would make the noise
% in the two halves dependent within the neighbourhood and create spurious signal.
% Each third carries a third of the spikes, so the local estimate is conservative.
%
% OPTIONS
%   'k'          []     neighbourhood size for the local estimate ([] = global only)
%   'nLocal'     100    neighbourhoods (random bins) for the local estimate
%   't'          []     bin times (s), for 'exclusion'
%   'exclusion'  0      s; neighbours closer than this in time are not used
%   'nPerm'      50     null replicates
%   'alpha'      0.05
%   'dMax'       []     largest d tested (default min(nCells, nBins)/2)
%   'seed'       []
%
% RETURNS
%   S.d            global shared-signal dimension
%   S.saturated    true if S.d hit dMax (the estimate is then a lower bound only)
%   S.lambda       global cross-covariance eigenvalues (descending)
%   S.thr          their null thresholds
%   S.PRsignal     participation ratio of the positive signal eigenvalues
%   S.dLocal       nLocal-by-1 local dimensions (if k given)
%   S.dLocalMed, S.dLocalIQR, S.dLocalSaturated (fraction of neighbourhoods at cap)

ip = inputParser;
ip.addParameter('k', []);  ip.addParameter('nLocal', 100);  ip.addParameter('t', []);
ip.addParameter('exclusion', 0);  ip.addParameter('nPerm', 50);  ip.addParameter('alpha', 0.05);
ip.addParameter('dMax', []);  ip.addParameter('seed', []);
ip.parse(varargin{:});  o = ip.Results;
if ~isempty(o.seed), try, rng(o.seed); catch, end, end
C = round(max(C, 0));  [n, F] = size(C);
if isempty(o.dMax), o.dMax = floor(min(F, n)/2); end

% ---------- global ----------
[A, B] = thin2(C);
[S.lambda, S.thr, S.d] = pa(A, B, o.nPerm, o.alpha, o.dMax);
lp = S.lambda(S.lambda > 0);  S.PRsignal = sum(lp)^2 / sum(lp.^2);
S.dMax = o.dMax;  S.saturated = S.d >= o.dMax;

% ---------- local ----------
S.dLocal = [];
if ~isempty(o.k)
    k = o.k;  t = o.t;  if isempty(t), t = (1:n).'; end
    [Ssel, A3, B3] = thin3(C);
    Ss2 = sum(Ssel.^2, 2);
    pick = randperm(n, min(o.nLocal, n));
    S.dLocal = nan(numel(pick), 1);
    for j = 1:numel(pick)
        i = pick(j);
        D2 = Ss2 + Ss2(i) - 2*Ssel*Ssel(i,:).';
        D2(abs(t - t(i)) < o.exclusion) = Inf;  D2(i) = Inf;
        [~, ord] = sort(D2);  nb = ord(1:k);
        nb = nb(isfinite(D2(nb)));
        if numel(nb) < k, continue, end
        [~, ~, S.dLocal(j)] = pa(A3(nb,:), B3(nb,:), max(20, round(o.nPerm/2)), o.alpha, floor(min(F, k)/2), true);
    end
    S.dLocalMax = floor(min(F, k)/2);
    S.dLocalSaturated = mean(S.dLocal(isfinite(S.dLocal)) >= S.dLocalMax);
    S.dLocalMed = median(S.dLocal(isfinite(S.dLocal)));
    S.dLocalIQR = quant(S.dLocal(isfinite(S.dLocal)), [0.25 0.75]);
end
end

% =====================================================================
function [lam, thr, d] = pa(A, B, nPerm, alpha, dMax, shuffleRows)
% Parallel analysis on the symmetrised cross-covariance of A and B. The null keeps
% each cell's own variance, including private (single-cell, extra-Poisson) rate
% fluctuations, which the two halves share, and destroys only co-activity between
% cells: cell c's two halves are shifted (time series) or permuted (neighbourhood
% rows) TOGETHER, by a lag or permutation drawn separately for each cell.
if nargin < 6, shuffleRows = false; end
[n, F] = size(A);
lam = xeig(A, B);
L0 = zeros(nPerm, numel(lam));
Ap = A;  Bp = B;
for p = 1:nPerm
    for c = 1:F
        if shuffleRows, pr = randperm(n);
        else,           pr = circshift((1:n).', randi([ceil(n/10), n - ceil(n/10)]));
        end
        Ap(:,c) = A(pr,c);  Bp(:,c) = B(pr,c);
    end
    L0(p,:) = xeig(Ap, Bp).';
end
thr = quant(L0, 1 - alpha).';
above = lam(1:dMax) > thr(1:dMax);
d = find(~above, 1) - 1;  if isempty(d), d = dMax; end
end

function lam = xeig(A, B)
% eigenvalues of the symmetrised cross-covariance with its diagonal removed: only
% covariance BETWEEN cells counts. Private (single-cell) variance and Poisson noise
% are both diagonal, so neither can be mistaken for shared signal.
n = size(A,1);
Ac = A - mean(A,1);  Bc = B - mean(B,1);
X = (Ac.'*Bc) / (n - 1);  X = (X + X.')/2;
X(1:size(X,1)+1:end) = 0;
lam = sort(real(eig(X)), 'descend');
end

function [A, B] = thin2(C)
A = binom_half(C, 1/2);  B = C - A;
end

function [S, A, B] = thin3(C)
S = binom_half(C, 1/3);  R = C - S;
A = binom_half(R, 1/2);  B = R - A;
end

function A = binom_half(C, p)
% Binomial(C, p) without the Statistics Toolbox
A = zeros(size(C));
for j = 1:max(C(:))
    A = A + ((C >= j) & (rand(size(C)) < p));
end
end

function y = quant(X, p)
% column quantiles (linear interpolation)
X = sort(X, 1);  n = size(X,1);  y = zeros(numel(p), size(X,2));
for j = 1:numel(p)
    h = n*p(j) + 0.5;  lo = min(max(floor(h),1),n);  hi = min(lo+1,n);
    y(j,:) = X(lo,:) + max(0, min(1, h - lo)) .* (X(hi,:) - X(lo,:));
end
end
