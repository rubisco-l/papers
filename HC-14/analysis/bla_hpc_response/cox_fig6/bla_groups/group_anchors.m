function events = group_anchors(c,cfg)
% Classify usable BLA envelope peaks by nearest within-bout HPC peak on native ticks.
b = c.anchors{1};
h = c.anchors{2};
events = b(b.accepted,:);
events.event_id = find(b.accepted);
events.sample = round(events.envelope_peak_s*c.raw_fs);
events.hpc_id = nan(height(events),1);
events.lag_ms = nan(height(events),1);
events.group = repmat("isolated",height(events),1);
events.neighbors = zeros(height(events),1);
events.trough_group = events.group;
for k=unique(events.trial)'
    ix = find(events.trial==k);
    ids = find(h.trial==k);
    if isempty(ids), continue; end
    hp = round(h.envelope_peak_s(ids)*c.raw_fs);
    gate = floor(c.raw_fs*cfg.gate_ms/1000);
    [name,dt] = classify(events.sample(ix),hp,gate);
    events.group(ix) = name;
    events.lag_ms(ix) = dt*1000/c.raw_fs;
    [found,hit] = ismember(events.sample(ix)+dt,hp);
    events.hpc_id(ix(found)) = ids(hit(found));
    events.neighbors(ix) = count_near(hp,events.sample(ix),gate);
    events.trough_group(ix) = classify(round(events.peak_s(ix)*c.raw_fs), ...
        round(h.peak_s(ids)*c.raw_fs),gate);
end
assert(all((events.group=="isolated")==(events.neighbors==0)));
end

function [name,lag] = classify(b,h,gate)
% Give each anchor one label; ties have no signed nearest lag.
[before,after] = series_peak_lags(b,h);
name = repmat("isolated",numel(b),1);
lag = nan(size(b));
near = min(before,after)<=gate;
early = near & after<before;
late = near & before<after & before>0;
name(near) = "ambiguous";
name(early) = "BLA_first";
name(late) = "HPC_first";
lag(early) = after(early);
lag(late) = -before(late);
end

function n = count_near(h,b,gate)
% Count eligible neighboring HPC detections, including both endpoints.
n = arrayfun(@(v) nnz(abs(h-v)<=gate),b);
end
