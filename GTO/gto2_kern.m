function K = gto2_kern(z, X, w, wc, d, k, o, mode, Hfix)
% GTO2_KERN  One G/T/O decomposition of state z against a sorted reference pool.
%
% K = GTO2_KERN(z, X, w, wc, d, k, o, mode) decomposes z (F-by-1) against the first
% k rows of X (P-by-F, sorted by distance to z). w weights the anchor and frame,
% wc the curvature estimate (ones for an unweighted estimate). mode is the anchor
% correction: 'none', 'qf' or 'ms'. o carries kCurv, k (the reference k for
% scaling kCurv), kgridMult, density and alignTol.
%
% K = GTO2_KERN(..., Hfix) skips the curvature estimate and uses Hfix, a struct
% with fields Hqf, Hms, sT, agree from an earlier call (for fast resampling).
%
% Shared by gto2_estimate and gto2_binwise so both use identical code.
% Fields: G T O g normT normO align C6 ell2 rnorm2 mu xi Hqf Hms sT agree.
if nargin < 9, Hfix = []; end
F = size(X,2);
[mu, Vd, ell2, lam] = wframe(X(1:k,:), w(1:k), d);
PN = eye(F) - Vd*Vd.';
mrank = min(numel(lam), k - 1);
K.xi = NaN;  if mrank >= d + 3, K.xi = lam(d+1) / median(lam(d+2:mrank)); end
K.ell2 = ell2;

% ---- curvature: quadratic fit and multiscale regression, weights wc ----
if ~isempty(Hfix)
    K.Hqf = Hfix.Hqf;  K.Hms = Hfix.Hms;  sT = Hfix.sT;  K.agree = Hfix.agree;
    hq = K.Hqf;  hm = K.Hms;
else
% H is a local property of the manifold, not of the neighbourhood, so it is
% estimated at its own (larger) scale kc for signal-to-noise, and the bias it
% implies is then evaluated at the decomposition scale k: (ell_k^2/2) H.
kc = min(size(X,1), max(round(o.kCurv * k / o.k), d + 4));
K.Hqf = nan(F,1);  K.Hms = nan(F,1);  sT = zeros(F,1);
[muc_, Vc] = wframe(X(1:kc,:), wc(1:kc), d);
nq = d*(d+1)/2;
if kc >= 2 + d + nq
    ww = wc(1:kc) / mean(wc(1:kc));
    Y = X(1:kc,:) - muc_.';
    U = Y*Vc;  W = Y - U*Vc.';
    Qm = zeros(kc, nq); dg = false(nq,1); col = 0;
    for p = 1:d
        for q = p:d
            col = col + 1;  Qm(:,col) = U(:,p).*U(:,q) * (1 + (p ~= q));  dg(col) = (p == q);
        end
    end
    Dm = [ones(kc,1), U, Qm];  sw = sqrt(ww);
    Bq = (Dm.*sw) \ (W.*sw);
    K.Hqf = PN * ((2/d) * sum(Bq(d+1+find(dg), :), 1).');
end
kg = unique(round(kc * o.kgridMult));
kg = kg(kg >= d + 3 & kg <= size(X,1));
if numel(kg) >= 2
    mus = zeros(numel(kg), F); l2 = zeros(numel(kg),1);
    for j = 1:numel(kg)
        [mj, ~, l2(j)] = wframe(X(1:kg(j),:), wc(1:kg(j)), d);
        mus(j,:) = mj.';
    end
    cf = [ones(numel(kg),1), l2/2] \ mus;
    s = cf(2,:).';
    K.Hms = PN * s;  sT = s - K.Hms;
end
hq = K.Hqf; hm = K.Hms;
K.agree = NaN;
if all(isfinite(hq)) && all(isfinite(hm)) && norm(hq) > 0 && norm(hm) > 0
    K.agree = hq.'*hm / (norm(hq)*norm(hm));
end

end
K.sT = sT;

% ---- anchor correction ----
switch mode
    case 'qf', if all(isfinite(hq)), mu = mu - ell2/2 * hq; end
    case 'ms'
        if all(isfinite(hm))
            mu = mu - ell2/2 * hm;
            if o.density, mu = mu - ell2/2 * sT; end
        end
end
K.mu = mu;

% ---- decomposition ----
r = z - mu;  nr2 = sum(r.^2);
rT = Vd*(Vd.'*r);  PNr = r - rT;
rho = mu / (norm(mu) + eps);  pr = PN*rho;  a = norm(pr);
K.align = a;  K.rnorm2 = nr2;
K.T = sum(rT.^2) / (nr2 + eps);  K.normT = norm(rT);
K.C6 = k * nr2 / max(ell2, eps);
if a < o.alignTol
    K.G = NaN; K.O = NaN; K.g = NaN; K.normO = NaN;
else
    ng = pr / a;  g = ng.'*r;  rO = PNr - g*ng;
    K.g = g;  K.G = g^2 / (nr2 + eps);
    K.O = sum(rO.^2) / (nr2 + eps);  K.normO = norm(rO);
end
end

% =====================================================================
function [mu, Vd, ell2, lam] = wframe(X, w, d)
% Weighted centroid, frame and tangential extent with the (k-1) normalisation of
% gto2_core. Weights are rescaled to sum to k, so unit weights reproduce gto2_core.
k = size(X,1);
w = w(:) / sum(w) * k;
mu = (w.'*X).' / k;
Y = (X - mu.') .* sqrt(w);
if size(Y,1) > 2*size(Y,2)
    % tall: eigendecomposition of the F-by-F scatter is much faster than an SVD
    [V, L] = eig(Y.'*Y);  [lam, o_] = sort(max(diag(L), 0), 'descend');  V = V(:, o_);
    lam = lam(1:min(k, numel(lam)));
else
    [~, S, V] = svd(Y, 'econ');  lam = diag(S).^2;
end
Vd = V(:, 1:min(d, size(V,2)));
lam = lam / (k - 1);
ell2 = sum(sum((Y*Vd).^2)) / (k - 1);
end

