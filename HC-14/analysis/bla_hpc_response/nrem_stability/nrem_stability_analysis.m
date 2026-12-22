function [rows,detail,files] = nrem_stability_analysis(s,cfg)
% Retain whole contiguous NREM segments as resampling blocks for isolated pairs.
p = s.pairs(s.pairs.group==1,:);
d = series_spike_contrast(s.pyr,s.pyrCount,p.bla_s,p.pseudo_s,cfg.response_s);
[segment,~,idx] = unique(p.segment);
totals = accumarray(idx,d);
n = accumarray(idx,1);
if isempty(idx), totals=zeros(0,1); n=totals; end
low = NaN;
high = NaN;
reason = "";
if isempty(d)
    reason = "no_isolated_pairs";
elseif numel(segment) >= cfg.minimum_segments
    sample = randi(numel(segment),numel(segment),cfg.bootstrap_reps);
    draw = sum(totals(sample),1)./sum(n(sample),1);
    interval = quantile(draw,[.025 .975]);
    low = interval(1); high = interval(2);
end
rows = [series_metric("pyramidal_bootstrap",mean(d),numel(d),"Hz/unit",reason,low,high); ...
    series_metric("negative_segment_fraction",mean(totals<0),numel(segment),"fraction",reason)];
detail = struct('segments',table(segment,n,totals./n, ...
    'VariableNames',{'segment','pairs','mean_effect'}));
assert(sum(n)==height(p) && (isempty(d) || abs(sum(totals)/sum(n)-mean(d))<1e-10));
files = {};
end
