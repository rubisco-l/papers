function [audit, intervals] = match_bla_events(bla, hpc, spikes, clean, fs, cfg)
% Within each uninterrupted clean NREM interval, pair BLA peaks with control anchors.
% Return all eligible BLA events, including zero/tied lags and unmatched events.
margin = ceil(fs * (cfg.window_s + cfg.low_tf_window_s / 2)) + 1;
halfWindow = cfg.coincidence_s * fs;
lagBin = cfg.bin_s * fs;
blaSample = round(bla.peak_s * fs);
hpcSample = round(hpc.peak_s * fs);
group = nan(height(bla), 1);
segment = group;
nearest = group;
lag = group;
pseudo = group;
pseudoNearest = group;
pseudoLag = group;
pre = group;
pseudoPre = group;
preWeighted = group;
pseudoPreWeighted = group;
stride = max(1, round(cfg.pseudo_stride_s * fs));
intervals = array2table(clean, 'VariableNames', {'start_s', 'stop_s'});
intervals.segment = (1:height(intervals))';
for si = 1:size(clean, 1)
    left = ceil(clean(si,1) * fs);
    right = ceil(clean(si,2) * fs) - 1;
    ids = find(blaSample >= left + margin & blaSample <= right - margin & ...
        bla.start_s >= clean(si,1) & bla.stop_s <= clean(si,2));
    if isempty(ids)
        continue
    end
    hp = find(hpcSample >= left & hpcSample <= right);
    x = blaSample(ids);
    [g, offset, chosen] = classify(x, hpcSample(hp), halfWindow);
    group(ids) = g;
    segment(ids) = si;
    lag(ids) = offset;
    valid = ~isnan(chosen);
    nearest(ids(valid)) = hp(chosen(valid));

    candidates = (left + margin + randi(stride) - 1:stride:right - margin)';
    bs = unique(blaSample(blaSample >= left & blaSample <= right));
    [~, nearBla] = classify(candidates, bs, round(cfg.pseudo_bla_guard_s * fs));
    candidates = candidates(abs(nearBla) > cfg.pseudo_bla_guard_s * fs | isnan(nearBla));
    [cg, cLag, cNearest] = classify(candidates, hpcSample(hp), halfWindow);
    [preX, preC, weightedX, weightedC] = pre_counts(spikes, x / fs, candidates / fs, cfg);
    pre(ids) = preX;
    preWeighted(ids) = weightedX;
    used = false(size(candidates));
    % Match the nearest SWR on the same signed 10 ms interval in co-occurring groups.
    originalBin = floor(abs(offset) / lagBin);
    candidateBin = floor(abs(cLag) / lagBin);
    scale = max(1, sqrt(mean(weightedX) + 1));
    % Prioritize co-occurring groups, which have fewer possible control anchors.
    order = [find(g == 2 | g == 3); find(g == 1)];
    for j = order'
        distance = abs(candidates - x(j)) / fs;
        ok = ~used & cg == g(j) & distance >= cfg.match_min_offset_s & ...
            distance <= cfg.match_max_offset_s;
        if g(j) > 1
            ok = ok & candidateBin == originalBin(j) & cNearest ~= chosen(j);
        end
        ix = find(ok);
        if isempty(ix)
            continue
        end
        cost = distance(ix) / cfg.match_time_scale_s + ...
            cfg.match_pre_weight * abs(weightedC(ix) - weightedX(j)) / scale;
        if g(j) > 1
            cost = cost + abs(cLag(ix) - offset(j)) / lagBin;
        end
        [~, best] = min(cost);
        q = ix(best);
        used(q) = true;
        k = ids(j);
        pseudo(k) = candidates(q) / fs;
        pseudoLag(k) = cLag(q) / fs;
        if ~isnan(cNearest(q))
            pseudoNearest(k) = hp(cNearest(q));
        end
        pseudoPre(k) = preC(q);
        pseudoPreWeighted(k) = weightedC(q);
    end
end
eventId = find(~isnan(segment));
audit = table(eventId, bla.epoch(eventId), segment(eventId), group(eventId), ...
    blaSample(eventId)/fs, nearest(eventId), lag(eventId)/fs, pseudo(eventId), ...
    pseudoNearest(eventId), pseudoLag(eventId), pre(eventId), pseudoPre(eventId), ...
    preWeighted(eventId), pseudoPreWeighted(eventId), ...
    'VariableNames', {'bla_event_row','epoch','segment','group','bla_s','hpc_event_row', ...
    'hpc_lag_s','pseudo_s','pseudo_hpc_event_row','pseudo_hpc_lag_s','pre_spikes', ...
    'pseudo_pre_spikes','pre_weighted_spikes','pseudo_pre_weighted_spikes'});
assert(numel(unique(audit.pseudo_s(isfinite(audit.pseudo_s)))) == nnz(isfinite(audit.pseudo_s)));
end

function [group, lag, index] = classify(anchor, target, halfWindow)
% Return signed target minus anchor lag for nearest target. Code 0 marks ambiguous anchors.
target = target(:);
if isempty(target)
    group = ones(size(anchor));
    lag = nan(size(anchor));
    index = lag;
    return
end
[t, ids] = unique(target, 'stable');
assert(issorted(t));
bin = discretize(anchor, [-Inf; t; Inf]);
prior = [-Inf; t];
next = [t; Inf];
left = anchor - prior(bin);
right = next(bin) - anchor;
index = ids(min(max(bin - (left <= right), 1), numel(t)));
lag = target(index) - anchor;
group = ones(size(anchor));
near = abs(lag) <= halfWindow;
group(near & lag > 0) = 2;
group(near & lag < 0) = 3;
group(near & (lag == 0 | left == right)) = 0;
end

function [x, y, weightedX, weightedY] = pre_counts(spikes, anchors, candidates, cfg)
% Count pooled spikes and apply a soft taper to avoid matching abrupt window boundaries.
edges = linspace(cfg.pre_s(1), cfg.pre_s(2), cfg.pre_bins + 1);
weight = (1-cos(2*pi*((1:cfg.pre_bins)'-.5)/cfg.pre_bins));
counts = diff(count_through(spikes, [anchors; candidates] + edges), 1, 2);
total = sum(counts,2);
weighted = counts * weight;
x = total(1:numel(anchors));
y = total(numel(anchors)+1:end);
weightedX = weighted(1:numel(anchors));
weightedY = weighted(numel(anchors)+1:end);
end
