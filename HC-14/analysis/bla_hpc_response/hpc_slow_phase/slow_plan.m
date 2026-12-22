function [plan,support] = slow_plan(c,ev,base,cfg,guard,isolated,seed)
% Rotate native-tick event trains on eligible within-epoch supports.
% Return 1 kHz sample indices for analysis and per-epoch occupancy weights.
ratio = c.raw_fs/c.fs;
assert(ratio==1.25);
rng(seed,'twister');
h = c.anchors{2};
gate = floor(cfg.gate_ms*c.raw_fs/1000);
origin = round(c.first*ratio);
left = max(guard,base.first_eligible_offset);
last = min(c.count-1-guard,base.first_eligible_offset+base.trial_eligible_samples-1);
use = ev.clock_sample-c.first(ev.trial)>=left & ev.clock_sample-c.first(ev.trial)<=last(ev.trial);
if isolated, use = use & ev.group=="isolated"; end
plan.ids = find(use);
t = ev(use,:);
plan.actual = uint32(c.pos(t.trial)+t.clock_sample-c.first(t.trial));
plan.surrogate = zeros(height(t),cfg.nshift,'uint32');
plan.use_native = true;
assert(height(t)>1);
support = struct('sample',{},'fraction',{});
for e=unique(t.epoch)'
    rows = find(t.epoch==e);
    trials = find(base.trial_epoch==e & last>=left);
    domain = cell(numel(trials),1);
    source = zeros(numel(rows),1);
    total = 0;
    for j=1:numel(trials)
        k = trials(j);
        lo = ceil((left-.5)*ratio);
        hi = ceil((last(k)+.5)*ratio)-1;
        keep = true(hi-lo+1,1);
        if isolated
            hp = round(h.envelope_peak_s(h.trial==k)*c.raw_fs)-origin(k);
            for v=hp'
                keep(max(1,v-gate-lo+1):min(numel(keep),v+gate-lo+1)) = false;
            end
        end
        ticks = find(keep)+lo-1;
        ix = find(t.trial(rows)==k);
        if ~isempty(ix)
            [found,pos] = ismember(t.sample(rows(ix))-origin(k),ticks);
            assert(all(found));
            source(ix) = total+pos;
        end
        domain{j} = uint32(c.pos(k)+round(ticks/ratio));
        total = total+numel(ticks);
    end
    samples = vertcat(domain{:});
    assert(all(source>0) && isequal(samples(source),plan.actual(rows)));
    offset = round(cfg.min_shift_s*c.raw_fs);
    assert(total>2*offset);
    delta = randi([offset,total-offset],1,cfg.nshift);
    for first=1:256:numel(delta)
        ix = first:min(first+255,numel(delta));
        dest = 1+mod(source-1+delta(ix),total);
        plan.surrogate(rows,ix) = reshape(samples(dest),size(dest));
    end
    plan.shifts(e,:) = delta;
    plan.lengths(e) = total;
    support(end+1).sample = samples;
    support(end).fraction = numel(rows)/height(t);
end
assert(all(plan.surrogate>0,'all'));
end
