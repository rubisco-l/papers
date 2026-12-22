function [rows,detail,files] = swr_wait_analysis(s,cfg)
% Test time to the next HPC SWR without conditioning control selection on future events.
p = series_match(s,s.bla.peak_s,"prospective",0,cfg);
assert(all(isfinite(p.actual_prior_s)==isfinite(p.pseudo_prior_s)));
stop = s.clean.stop_s(p.segment);
assert(all(stop-max(p.actual_s,p.pseudo_s)>=max(cfg.wait_bins_s)));
rows = table();
for t = cfg.wait_bins_s
    risk = mean(double(p.actual_next_s<=t+1e-10)-double(p.pseudo_next_s<=t+1e-10));
    label = "swr_risk_"+compose('%dms',round(t*1e3));
    reason = "";
    if isempty(p), reason="no_matched_events"; end
    rows = [rows;series_metric(label,risk,height(p),"probability difference",reason)];
end
detail = struct('pair_times',p);
files = {};
end
