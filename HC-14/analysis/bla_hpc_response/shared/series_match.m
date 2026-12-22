function pairs = series_match(s, anchors, mode, window, cfg)
% Match same-segment anchors for isolation or for a prospective next-SWR comparison.
% Prospective controls use only prior SWR history; there is no selection on future SWRs.
pairs = table('Size',[0 9], 'VariableTypes',repmat({'double'},1,9), ...
    'VariableNames',{'event_id','segment','actual_s','pseudo_s','actual_prior_s', ...
    'pseudo_prior_s','actual_next_s','pseudo_next_s','distance_s'});
anchors = round(anchors(:)*s.fs)/s.fs;
peaks = s.hpc.peak_s;
[spikeT,~,key] = unique(s.pooled);
prefix = [0; cumsum(accumarray(key,1))];
spikeEdges = [-Inf; spikeT; Inf];
preEdges = linspace(cfg.pre_s(1),cfg.pre_s(2),cfg.pre_bins+1);
weights = 1-cos(2*pi*((1:cfg.pre_bins)'-.5)/cfg.pre_bins);
stride = max(1,round(cfg.pseudo_stride_s*s.fs));
margin = cfg.window_s + cfg.low_tf_window_s/2 + 2/s.fs;
bp = sort(unique([s.bla.peak_s; anchors(isfinite(anchors))]));
for j = 1:height(s.clean)
    left = s.clean.start_s(j);
    right = s.clean.stop_s(j);
    ids = find(anchors>=left+margin & anchors<right-margin & ...
        s.bla.start_s>=left & s.bla.stop_s<=right);
    if isempty(ids), continue; end
    hp = peaks(peaks>=left & peaks<right);
    actual = anchors(ids);
    cand = (ceil((left+margin)*s.fs):stride:floor((right-margin)*s.fs))'/s.fs;
    [bpast,bnext] = series_peak_lags(cand,bp);
    cand = cand(min(bpast,bnext)>cfg.pseudo_bla_guard_s);
    [ap, an] = series_peak_lags(actual,hp);
    [cp, cn] = series_peak_lags(cand,hp);
    if mode == "isolated"
        good = min(ap,an)>window+1e-10;
        ids = ids(good); actual = actual(good); ap = ap(good); an = an(good);
        good = min(cp,cn)>window+1e-10;
        cand = cand(good); cp = cp(good); cn = cn(good);
    end
    if isempty(actual) || isempty(cand), continue; end
    query = [actual;cand] + preEdges;
    was = reshape(prefix(discretize(query,spikeEdges)),size(query));
    rate = diff(was,1,2)*weights;
    n = numel(actual);
    used = false(size(cand));
    scale = sqrt(mean(rate(1:n))+1);
    local = nan(n,1);
    for e = 1:n
        dist = abs(cand-actual(e));
        ok = ~used & dist>=cfg.match_min_offset_s & dist<=cfg.match_max_offset_s;
        if mode == "prospective"
            ok = ok & (isfinite(ap(e))==isfinite(cp));
        end
        q = find(ok);
        if isempty(q), continue; end
        cost = dist(q)/cfg.match_time_scale_s + abs(rate(n+q)-rate(e))*cfg.match_pre_weight/scale;
        if mode == "prospective" && isfinite(ap(e))
            cost = cost + abs(log1p(cp(q)/.05)-log1p(ap(e)/.05));
        end
        [~,best] = min(cost);
        local(e) = q(best);
        used(q(best)) = true;
    end
    have = isfinite(local);
    k = local(have);
    pairs = [pairs; table(ids(have),repmat(j,nnz(have),1),actual(have),cand(k), ...
        ap(have),cp(k),an(have),cn(k),abs(actual(have)-cand(k)), ...
        'VariableNames',pairs.Properties.VariableNames)];
end
assert(numel(unique(pairs.pseudo_s))==height(pairs));
end
