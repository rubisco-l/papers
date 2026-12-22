function [plan, t] = cox_event_plan(c,region,cfg,seed)
% Generate independent equal-size surrogate sets on the common 1 kHz clock.
t = c.anchors{region};
t.clock_sample = round(t.envelope_peak_s*c.fs);
stride = c.fs/cfg.tf_fs;
half = cfg.half_s*c.fs;
% Use nearest 250 Hz grid center for time-frequency analysis and ensure it too fits.
tfOffset = round((t.clock_sample-c.first(max(t.trial,1)))/stride)*stride;
erpOffset = t.clock_sample-c.first(max(t.trial,1));
last = c.count(max(t.trial,1))-1;
t.accepted = t.trial>0 & min(erpOffset,tfOffset)>=half & max(erpOffset,tfOffset)+half<=last;
plan.actual = uint32(c.pos(t.trial(t.accepted))+erpOffset(t.accepted));
plan.seed = seed;
plan.radius = half;
plan.pool_n = 0;
plan.null_rule = 'accepted_trigger_windows';
plan.surrogate = zeros(numel(plan.actual),0,'uint32');
if isempty(plan.actual)
    return
end
% A candidate's complete window cannot touch a detected trigger's complete window.
% Cox discards triggers lacking a clean window before defining the null.
blocked = t.clock_sample(t.accepted);
blockedTF = c.first(t.trial(t.accepted))+tfOffset(t.accepted);
pool = cell(numel(c.first),1);
for k = 1:numel(c.first)
    lo = c.first(k)+half;
    hi = c.first(k)+c.count(k)-1-half;
    if lo>hi, continue; end
    candidates = (lo:hi)';
    nearestTF = c.first(k)+round((candidates-c.first(k))/stride)*stride;
    valid = nearestTF>=lo & nearestTF<=hi;
    local = blocked(blocked>=lo-2*half & blocked<=hi+2*half);
    localTF = blockedTF(blockedTF>=lo-2*half & blockedTF<=hi+2*half);
    valid = valid & ~window_block(candidates,local,2*half);
    valid = valid & ~window_block(nearestTF,localTF,2*half);
    pool{k} = uint32(c.pos(k)+candidates(valid)-c.first(k));
end
pool = vertcat(pool{:});
plan.pool_n = numel(pool);
if isempty(pool), return; end
rng(seed,'twister');
plan.surrogate = pool(randi(numel(pool),numel(plan.actual),cfg.n_event_surrogates));
end

function bad = window_block(candidates,centers,guard)
% Mark any candidate at or within guard samples of an anchor.
if isempty(centers)
    bad = false(size(candidates));
    return
end
bounds = merge_intervals_matlab([centers-guard centers+guard+1]);
i = discretize(candidates,[-Inf;bounds(:,1);Inf])-1;
bad = i>0 & candidates<bounds(max(i,1),2);
end
