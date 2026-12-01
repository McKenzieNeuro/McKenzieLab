function S = exampleSweep(session, t0, shank, varargin)
%EXAMPLESWEEP  Example sweep: wideband 30 kHz traces from one shank above a raster of every cell,
%   cells grouped by shank (and by depth within a shank), on one time axis.
%
%   exampleSweep(session, t0, shank)
%   exampleSweep(session, t0, shank, 'Duration', 2, 'Filter', 'hp', ...)
%   S = exampleSweep(...)                       % returns the traces, spikes and cell table
%
%   session  the .dat itself (full path; its folder is taken as the session folder), the session
%            folder (full path), or its name, e.g. 'CP17_251027_085954', searched for under
%            Root\<animal>\** (animal = text before the first '_')
%   t0       start of the sweep, s from the start of the .dat; [] with 'Ripple', k centres the
%            sweep on the k-th ripple of *.ripples.events.mat
%   shank    electrode group whose channels are drawn (1-based, as cell_metrics.shankID)
%
%   options (name, value)
%     'Duration'   1          s shown
%     'Ripple'     []         ripple index used when t0 is []
%     'Filter'     'raw'      'raw' (wideband, per-channel median removed) | 'hp' (300 Hz high-pass,
%                             3rd-order Butterworth, zero phase)
%     'UvPerBit'   0.195      .dat scaling (Intan RHD default)
%     'Spacing'    []         uV between traces; [] = 6 x the median robust SD of the channels
%     'Types'      {}         putativeCellType values kept in the raster ({} = every cell)
%     'MarkSpikes' true       mark each spike of the drawn shank's cells on its max channel
%     'MarkRipples' true      shade ripples (*.ripples.events.mat) inside the sweep
%     'Root'       'R:\TransPlasticity\Ephys'
%     'Out'        ''         folder for <session>_t<t0>_sh<shank>.pdf ('' = no file)
%
%   Inputs read from the session folder:
%     <base>.dat                          wideband, int16, interleaved
%     <base>.session.mat (CellExplorer)   channel count, sampling rate, electrode groups
%       or <base>.xml (LoadXml)            ... if there is no session.mat
%     *.spikes.cellinfo.mat               spike times (s, same clock as the .dat)
%     *.cell_metrics.cellinfo.mat         shankID, maxWaveformCh1, putativeCellType
%     *.ripples.events.mat                optional, for 'Ripple' and 'MarkRipples'
%
%   Within a shank, channels are drawn in electrode-group order (top of the shank first, the
%   CellExplorer/NeuroScope convention), and cells are ordered by the position of their max
%   channel in that list, so the raster's depth order matches the traces.
%   Colours: pyramidal black, narrow interneurons red, wide interneurons orange, other grey.
%   The drawn shank's rows are shaded in the raster.
%
%   Needs LoadBinary (buzcode) or falls back on memmapfile; LoadXml only without session.mat.

p = inputParser;
p.addParameter('Duration', 1);
p.addParameter('Ripple', []);
p.addParameter('Filter', 'raw');
p.addParameter('UvPerBit', 0.195);
p.addParameter('Spacing', []);
p.addParameter('Types', {});
p.addParameter('MarkSpikes', true);
p.addParameter('MarkRipples', true);
p.addParameter('Root', 'R:\TransPlasticity\Ephys');
p.addParameter('Out', '');
p.parse(varargin{:}); o = p.Results;

% ---- session folder and files ----
if exist(session, 'file') == 2                   % a .dat given directly: its folder is the session
    [fld, base, ext] = fileparts(session); [~, sesName] = fileparts(fld);
    dat = struct('name', [base ext]);
else
    fld = local_findSession(session, o.Root);
    [~, sesName] = fileparts(fld);
    dat = dir(fullfile(fld, '*.dat'));
    dat = dat(~contains({dat.name}, {'temp_wh', 'amplifier_analogin', 'auxiliary', 'digitalin', 'time.dat'}));
end
if isempty(dat), error('exampleSweep:dat', 'no .dat in %s', fld); end
if numel(dat) > 1                                 % prefer <folder name>.dat
    k = find(strcmp({dat.name}, [sesName '.dat']), 1); if isempty(k), k = 1; end
    dat = dat(k);
end
datFile = fullfile(fld, dat.name); [~, base] = fileparts(datFile);
G = local_layout(fld, base);                     % nCh, fs, groups (1-based channels, top first)
if shank < 1 || shank > numel(G.groups), error('exampleSweep:shank', 'shank %d of %d', shank, numel(G.groups)); end
chans = G.groups{shank};

% ---- ripples and sweep start ----
rip = zeros(0, 2);
rf = dir(fullfile(fld, '*.ripples.events.mat'));
if ~isempty(rf)
    Q = load(fullfile(rf(1).folder, rf(1).name)); fn = fieldnames(Q); r = Q.(fn{1});
    if isfield(r, 'timestamps'), rip = r.timestamps; end
end
if isempty(t0)
    if isempty(o.Ripple) || o.Ripple > size(rip, 1), error('exampleSweep:t0', 'give t0, or ''Ripple'' k <= %d', size(rip, 1)); end
    t0 = mean(rip(o.Ripple, :)) - o.Duration / 2;
end
t1 = t0 + o.Duration;

% ---- wideband traces ----
nS = round(o.Duration * G.fs);
x = local_read(datFile, G.nCh, G.fs, chans, t0, nS) * o.UvPerBit;      % samples x channels, uV
x = x - median(x, 1);
if strcmpi(o.Filter, 'hp')
    [b, a] = butter(3, 300 / (G.fs / 2), 'high'); x = filtfilt(b, a, x);
end
tt = t0 + (0:size(x, 1) - 1)' / G.fs;
sp = o.Spacing;
if isempty(sp), sp = 6 * median(1.4826 * median(abs(x - median(x, 1)), 1)); end
if strcmpi(o.Filter, 'raw'), sp = max(sp, 0.8 * median(range(x, 1))); end   % wideband: keep the LFP from overlapping

% ---- cells ----
C = local_cells(fld, G);
if ~isempty(o.Types), C = C(ismember(C.type, o.Types), :); end
C = sortrows(C, {'shank', 'depth'});

% ---- figure ----
fig = figure('Color', 'w', 'Position', [60 60 900 820], 'Name', sprintf('%s  %.2f s  shank %d', sesName, t0, shank));
nC = height(C); nT = numel(chans);
h1 = 0.42 * max(0.6, min(1, nT / 32)) + 0.10;     % trace panel height grows with channel count
ax1 = axes(fig, 'Position', [0.10 0.97 - h1 0.86 h1 - 0.02]); hold(ax1, 'on');
ax2 = axes(fig, 'Position', [0.10 0.07 0.86 0.97 - h1 - 0.10]); hold(ax2, 'on');

% ripples
if o.MarkRipples && ~isempty(rip)
    k = find(rip(:, 2) > t0 & rip(:, 1) < t1);
    for q = k'
        for ax = [ax1 ax2]
            patch(ax, rip(q, [1 2 2 1]), [-1e9 -1e9 1e9 1e9], [0.85 0.90 1.00], 'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
    end
end

% traces (top of the shank at the top)
off = -(0:nT - 1) * sp;
plot(ax1, tt, x + off, '-', 'Color', [0.25 0.25 0.25], 'LineWidth', 0.4);
if o.MarkSpikes
    k = find(C.shank == shank);
    for q = k'
        ci = find(chans == C.maxCh(q), 1);
        s = C.times{q}; s = s(s >= t0 & s < t1);
        if isempty(ci) || isempty(s), continue; end
        ii = min(max(round((s - t0) * G.fs) + 1, 1), size(x, 1));
        plot(ax1, s, x(ii, ci) + off(ci), 'o', 'MarkerSize', 3, 'MarkerFaceColor', C.color(q, :), 'MarkerEdgeColor', 'none');
    end
end
ylim(ax1, [off(end) - 1.2 * sp, 1.2 * sp]);
yticks(ax1, fliplr(off)); yticklabels(ax1, arrayfun(@(c) sprintf('%d', c), fliplr(chans), 'UniformOutput', false));
ylabel(ax1, sprintf('shank %d, channel (1-based)', shank));
title(ax1, sprintf('%s   %s, %.3f-%.3f s', strrep(sesName, '_', '\_'), local_ifc(strcmpi(o.Filter, 'hp'), ...
    '300 Hz high-pass', 'wideband'), t0, t1), 'FontWeight', 'normal');
sb = local_nice(2 * sp);                         % vertical scale bar
xs = t1 - 0.02 * o.Duration;
plot(ax1, [xs xs], off(end) - 1.1 * sp + [0 sb], 'k-', 'LineWidth', 1.5, 'Clipping', 'off');
text(ax1, xs, off(end) - 1.1 * sp + sb / 2, sprintf(' %g \\muV', sb), 'HorizontalAlignment', 'left', 'FontSize', 8, 'Clipping', 'off');
ax1.XTickLabel = {}; ax1.TickDir = 'out'; ax1.Box = 'off'; ax1.FontSize = 8;

% raster: one row per cell, shanks separated by a gap; rows of the drawn shank shaded
gap = 1; row = zeros(nC, 1); y = 0; sh = unique(C.shank)';
yl = zeros(numel(sh), 2);
for g = 1:numel(sh)
    k = find(C.shank == sh(g));
    row(k) = y + (1:numel(k))'; yl(g, :) = [y + 0.5, y + numel(k) + 0.5]; y = y + numel(k) + gap;
end
for g = 1:numel(sh)
    if sh(g) == shank
        patch(ax2, [t0 t1 t1 t0], yl(g, [1 1 2 2]), [0.95 0.95 0.80], 'EdgeColor', 'none');
    end
end
for q = 1:nC
    s = C.times{q}; s = s(s >= t0 & s < t1);
    if isempty(s), continue; end
    X = [s(:)'; s(:)'; nan(1, numel(s))]; Y = row(q) + [-0.4; 0.4; NaN] .* ones(1, numel(s));
    plot(ax2, X(:), Y(:), '-', 'Color', C.color(q, :), 'LineWidth', 0.8);
end
for g = 1:numel(sh) - 1, yline(ax2, yl(g, 2) + gap / 2, '-', 'Color', [0.8 0.8 0.8]); end
set(ax2, 'YDir', 'reverse', 'YTick', mean(yl, 2), 'YTickLabel', arrayfun(@(s) sprintf('sh %d', s), sh, 'UniformOutput', false), ...
    'TickDir', 'out', 'Box', 'off', 'FontSize', 8);
ylim(ax2, [0, max(y - gap, 1) + 0.5]);
xlabel(ax2, 'time (s)'); ylabel(ax2, sprintf('%d cells, by shank and depth', nC));
linkaxes([ax1 ax2], 'x'); xlim(ax1, [t0 t1]);
ty = unique(C.type, 'stable'); hL = gobjects(1, numel(ty));
for k = 1:numel(ty)
    c = C.color(find(strcmp(C.type, ty{k}), 1), :);
    hL(k) = plot(ax2, NaN, NaN, '-', 'Color', c, 'LineWidth', 2);
end
legend(ax2, hL, ty, 'Location', 'southoutside', 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 8);

fprintf('%s | %.3f-%.3f s | shank %d: %d channels | raster: %d cells on %d shanks (%d on shank %d)\n', ...
    sesName, t0, t1, shank, nT, nC, numel(sh), sum(C.shank == shank), shank);
if ~isempty(o.Out)
    f = fullfile(o.Out, sprintf('%s_t%.0f_sh%d.pdf', sesName, t0, shank));
    exportgraphics(fig, f, 'ContentType', 'vector'); fprintf('wrote %s\n', f);
end
if nargout, S = struct('t', tt, 'x', x, 'chans', chans, 'cells', C, 'fs', G.fs, 'folder', fld); end
end


% ===================================================================================================
function fld = local_findSession(session, root)
if exist(session, 'dir'), fld = session; return; end
an = regexp(session, '^[^_]+', 'match', 'once');
d = dir(fullfile(root, an, '**', [session '*']));
d = d([d.isdir] & ~ismember({d.name}, {'.', '..'}));
if isempty(d), error('exampleSweep:session', 'no folder %s* under %s', session, fullfile(root, an)); end
[~, k] = min(cellfun(@numel, fullfile({d.folder}, {d.name})));      % the shortest match
fld = fullfile(d(k).folder, d(k).name);
end


function G = local_layout(fld, base)
% channel count, sampling rate and electrode groups (1-based channels), session.mat first
sm = dir(fullfile(fld, '*.session.mat'));
if ~isempty(sm)
    Q = load(fullfile(sm(1).folder, sm(1).name), 'session'); e = Q.session.extracellular;
    G.nCh = e.nChannels; G.fs = e.sr;
    G.groups = cellfun(@(c) c(:)', e.electrodeGroups.channels, 'UniformOutput', false);   % 1-based
    return
end
[~, fn] = fileparts(fld);
xf = fullfile(fld, [base '.xml']);
if ~exist(xf, 'file'), xf = fullfile(fld, [fn '.xml']); end          % <folder name>.xml
if ~exist(xf, 'file')
    d = dir(fullfile(fld, '*.xml'));
    if isempty(d), error('exampleSweep:layout', 'no session.mat or .xml in %s', fld); end
    xf = fullfile(d(1).folder, d(1).name);
end
xml = LoadXml(xf);
G.nCh = xml.nChannels; G.fs = xml.SampleRate;
G.groups = arrayfun(@(g) g.Channels(:)' + 1, xml.AnatGrps, 'UniformOutput', false);       % stored 0-based
if isfield(xml.AnatGrps, 'Skip')                  % drop skipped channels
    for k = 1:numel(G.groups), G.groups{k} = G.groups{k}(~logical(xml.AnatGrps(k).Skip)); end
end
end


function x = local_read(f, nCh, fs, chans, t0, nS)
if exist('LoadBinary', 'file') == 2
    x = double(LoadBinary(f, 'frequency', fs, 'nChannels', nCh, 'channels', chans, ...
        'start', t0, 'duration', nS / fs));
    x = x(1:min(nS, end), :); return
end
fi = dir(f); nTot = fi.bytes / 2 / nCh;
m = memmapfile(f, 'Format', {'int16', [nCh nTot], 'x'});
i0 = round(t0 * fs) + 1; i1 = min(i0 + nS - 1, nTot);
x = double(m.Data.x(chans, i0:i1))';
end


function C = local_cells(fld, G)
sf = dir(fullfile(fld, '*spikes.cellinfo.mat')); cf = dir(fullfile(fld, '*cell_metrics.cellinfo.mat'));
if isempty(sf), error('exampleSweep:spikes', 'no spikes.cellinfo.mat in %s', fld); end
Q = load(fullfile(sf(1).folder, sf(1).name)); sp = Q.spikes;
n = numel(sp.times);
times = cellfun(@(t) sort(t(:)), sp.times(:), 'UniformOutput', false);
shank = nan(n, 1); maxCh = nan(n, 1); type = repmat({'unknown'}, n, 1);
if isfield(sp, 'shankID'), shank = double(sp.shankID(:)); end
if isfield(sp, 'maxWaveformCh1'), maxCh = double(sp.maxWaveformCh1(:));
elseif isfield(sp, 'maxWaveformCh'), maxCh = double(sp.maxWaveformCh(:)) + 1; end          % 0-based
if ~isempty(cf)
    Q = load(fullfile(cf(1).folder, cf(1).name)); cm = Q.cell_metrics;
    if numel(cm.putativeCellType) == n
        type = cellstr(string(cm.putativeCellType(:)));
        if isfield(cm, 'shankID'), shank = double(cm.shankID(:)); end
        if isfield(cm, 'maxWaveformCh1'), maxCh = double(cm.maxWaveformCh1(:)); end
    else
        warning('exampleSweep:cm', 'cell_metrics has %d cells, spikes %d: cell types not used', numel(cm.putativeCellType), n);
    end
end
depth = nan(n, 1);                                % position of the max channel in its group, top = 1
for q = 1:n
    if isfinite(shank(q)) && shank(q) >= 1 && shank(q) <= numel(G.groups)
        k = find(G.groups{shank(q)} == maxCh(q), 1); if ~isempty(k), depth(q) = k; end
    end
end
color = repmat([0.55 0.55 0.55], n, 1);
color(contains(type, 'Pyramidal'), :) = repmat([0 0 0], sum(contains(type, 'Pyramidal')), 1);
color(contains(type, 'Narrow'), :) = repmat([0.85 0.15 0.15], sum(contains(type, 'Narrow')), 1);
color(contains(type, 'Wide'), :) = repmat([0.95 0.55 0.10], sum(contains(type, 'Wide')), 1);
C = table((1:n)', shank, maxCh, depth, type, color, times, ...
    'VariableNames', {'unit', 'shank', 'maxCh', 'depth', 'type', 'color', 'times'});
C = C(isfinite(C.shank), :);
end


function v = local_nice(x)
% round to 1, 2 or 5 x 10^k
e = 10^floor(log10(x)); m = x / e;
if m < 1.5, v = e; elseif m < 3.5, v = 2*e; elseif m < 7.5, v = 5*e; else, v = 10*e; end
end


function x = local_ifc(t, a, b)
if t, x = a; else, x = b; end
end