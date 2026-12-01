function V = gto2_binwise_validate(varargin)
% GTO2_BINWISE_VALIDATE  Calibration and power of gto2_binwise on simulated spiking.
%
% F place cells on a linear track (Gaussian fields), the animal running back and
% forth (period 'period' s). Spike counts are Poisson in 100-ms bins and converted
% to rates, as populationMatrix does. The manifold is the 1-D curve of rate
% vectors along the track. Single-bin events are inserted at known times:
%   novel     'nCellsNovel' random cells fire an extra 'novelRate' Hz
%   gain up   all rates x gainUp
%   gain down all rates x gainDown
% and gto2_binwise is run with every bin tested against the rest.
%
% Reports, per bin class, the fraction called off-manifold, gain-up and gain-down
% (FDR alpha), plus the fraction of unperturbed bins with p_O < 0.05 (size of the
% uncorrected local test; nominal 0.05).
%
% OPTIONS  'F' 60  'T' 600 (s)  'period' 20  'nEvents' 30 (per class)
%          'nCellsNovel' 8  'novelRate' 15  'gainUp' 2  'gainDown' 0.3
%          'k' 100  'exclusion' 5  'd' 1  'seed' 1   plus 'extra' {} for gto2_binwise

ip = inputParser;
ip.addParameter('F', 60);  ip.addParameter('T', 600);  ip.addParameter('period', 20);
ip.addParameter('nEvents', 30);  ip.addParameter('nCellsNovel', 8);  ip.addParameter('novelRate', 15);
ip.addParameter('gainUp', 2);  ip.addParameter('gainDown', 0.3);
ip.addParameter('k', 100);  ip.addParameter('exclusion', 5);  ip.addParameter('d', 1);
ip.addParameter('seed', 1);  ip.addParameter('extra', {});
ip.parse(varargin{:});  o = ip.Results;
try, rng(o.seed); catch, end

dt = 0.1;  t = (dt/2 : dt : o.T).';  N = numel(t);
x = abs(mod(t / (o.period/2), 2) - 1);                  % triangle wave on [0,1]
ctr = rand(1, o.F);  wid = 0.05 + 0.05*rand(1, o.F);  pk = 5 + 15*rand(1, o.F);
lam = 0.2 + pk .* exp(-(x - ctr).^2 ./ (2*wid.^2));     % N-by-F rates (Hz)

cls = zeros(N,1);                                        % 0 none, 1 novel, 2 up, 3 down
ev = randperm(N - 200, 3*o.nEvents) + 100;               % keep away from the edges
cls(ev(1:o.nEvents)) = 1;  cls(ev(o.nEvents+1:2*o.nEvents)) = 2;  cls(ev(2*o.nEvents+1:end)) = 3;
for i = find(cls == 1).'
    cc = randperm(o.F, o.nCellsNovel);  lam(i,cc) = lam(i,cc) + o.novelRate;
end
lam(cls == 2,:) = lam(cls == 2,:) * o.gainUp;
lam(cls == 3,:) = lam(cls == 3,:) * o.gainDown;
X = poissrnd_(lam * dt) / dt;

R = gto2_binwise(X, t, 'd', o.d, 'k', o.k, 'exclusion', o.exclusion, 'verbose', false, o.extra{:});
lab = {'unperturbed','novel','gain up','gain down'};
V.rows = zeros(4, 4);
for c = 0:3
    m = cls == c & isfinite(R.pO);
    V.rows(c+1,:) = [mean(R.off(m)), mean(R.gainUp(m)), mean(R.gainDown(m)), mean(R.pO(m) < 0.05)];
    fprintf('%-12s n=%5d  off %.3f  gain up %.3f  gain down %.3f   (p_O<.05 %.3f)\n', lab{c+1}, sum(m), V.rows(c+1,:));
end
fprintf('curvature corrected in %.0f%% of bins; median C6 %.1f\n', 100*mean(R.curvMode(isfinite(R.pO)) > 0), median(R.C6(isfinite(R.C6))));
V.R = R;  V.cls = cls;
end

function k = poissrnd_(L)
% Poisson draws without the Statistics Toolbox (Knuth for small means; fine here)
k = zeros(size(L));  E = exp(-L);  P = ones(size(L));  act = true(size(L));
while any(act(:))
    P(act) = P(act) .* rand(nnz(act), 1);
    act = act & (P > E);
    k(act) = k(act) + 1;
end
end
