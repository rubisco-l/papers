function [plan,t] = cox_circular_plan(c,s,region,cfg,seed)
% Shift the original trigger trains independently within eligible NREM epochs.
reference = fullfile(cfg.shift_reference,'events',s.name);
g = readtable(fullfile(reference,'trial_grid.csv'));
assert(isequal(g.clock_first,c.first) && isequal(g.compressed_first,c.pos) && isequal(g.samples,c.count), ...
    'Prepared NREM clock differs from the original for %s.',s.name);
t = readtable(fullfile(reference,cfg.regions(region)+"_anchors.csv"));
use = logical(t.accepted);
trial = t.trial(use);
offset = t.clock_sample(use)-c.first(trial);
stride = c.fs/cfg.tf_fs;
half = cfg.half_s*c.fs;

% Erode the support before compression. Every retained 1 kHz anchor also
% has a valid nearest 250 Hz center, so surrogate ITPC uses equal trial counts.
left = max(half,ceil(half/stride)*stride-floor(stride/2));
limit = c.count-1-half;
right = min(limit,floor(limit/stride)*stride+ceil(stride/2)-1);
lengths = max(0,right-left+1);
assert(all(offset>=left & offset<=right(trial)));

bounds = s.params(1).intervals*c.fs;
epoch = zeros(size(c.first));
for e=1:size(bounds,1)
    inside = c.first>=bounds(e,1)-1e-6 & c.first<bounds(e,2);
    assert(~any(epoch(inside)));
    epoch(inside) = e;
end
assert(all(epoch>0) && isequal(epoch(trial),t.epoch(use)));
plan.actual = uint32(c.pos(trial)+offset);
plan.surrogate = zeros(numel(trial),cfg.n_event_surrogates,'uint32');
plan.seed = seed;
plan.radius = half;
plan.pool_n = sum(lengths);
plan.null_rule = 'epoch_circular_shift_on_eligible_anchor_support';
plan.trial_epoch = epoch;
plan.first_eligible_offset = left;
plan.trial_eligible_samples = lengths;
plan.epoch_eligible_samples = accumarray(epoch,lengths,[size(bounds,1) 1]);
plan.shift_samples = nan(size(bounds,1),cfg.n_event_surrogates);
rng(seed,'twister');
minShift = round(cfg.shift_min_s*c.fs);
for e=1:size(bounds,1)
    rows = find(epoch(trial)==e);
    if isempty(rows), continue; end
    domain = find(epoch==e & lengths>0);
    edges = [0;cumsum(lengths(domain))];
    total = edges(end);
    assert(total>2*minShift,'Too little eligible NREM for circular shifts in %s epoch %d.',s.name,e);
    [found,local] = ismember(trial(rows),domain);
    assert(all(found));
    source = edges(local)+offset(rows)-left;
    shifts = randi([minShift,total-minShift],1,cfg.n_event_surrogates);
    plan.shift_samples(e,:) = shifts;
    % Each repetition applies the same offset to every event of this epoch.
    for start=1:256:numel(shifts)
        ix = start:min(start+255,numel(shifts));
        moved = mod(source+shifts(ix),total);
        which = discretize(moved,edges);
        destination = domain(which);
        first = reshape(c.pos(destination),size(moved));
        segmentStart = reshape(edges(which),size(moved));
        plan.surrogate(rows,ix) = uint32(first+left+moved-segmentStart);
    end
end
end
