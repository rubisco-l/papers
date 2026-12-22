function [b, files, issue] = series_behavior_bins(s,cfg,width)
% Reuse the behavior workflow's aligned position and form running-only spike bins.
b = struct();
files = {};
issue = "";
bc = config();
try
    d = load_behavior(string(cfg.data),s.name,bc);
catch ex
    issue = "behavior_input_" + string(ex.identifier);
    return
end
here = fullfile(cfg.root,'analysis','behavior_fig1');
files = [cellstr(d.files(:));{fullfile(here,'load_behavior.m');fullfile(here,'config.m'); ...
    fullfile(here,'logicalIntervals.m');fullfile(here,'infer_puff.m')}];
run = d.epoch(2);
expected = series_training_bounds(s);
assert(all(abs(expected-[run.start run.end])<1e-5),'Behavior clock differs from main run');
start = (run.start:width:run.end-width)';
mid = start+width/2;
x = interp1(run.t,run.x,mid,'linear',NaN);
v = interp1(run.t,run.v,mid,'linear',NaN);
eligible = isfinite(x) & v>=cfg.behavior_min_speed_cm_s;
b.t = start(eligible);
b.x = x(eligible);
b.edge = [b.t b.t+width];
b.counts = series_unit_bins(s.trains,b.edge);
b.track = d.limits;
b.run_start = run.start;
b.run_stop = run.end;
b.tracked_fraction = mean(isfinite(run.observed));
[zone,~] = infer_puff(d,bc);
b.puff = NaN;
if zone.valid, b.puff = zone.x; end
end
