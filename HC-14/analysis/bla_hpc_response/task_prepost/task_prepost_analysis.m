function [rows,detail,files] = task_prepost_analysis(s,cfg)
% Compare same-NREM matched isolated events before and after the main run.
run = series_training_bounds(s);
p = s.pairs(s.pairs.group==1,:);
isPre = p.bla_s<run(1) & p.pseudo_s<run(1);
isPost = p.bla_s>=run(2) & p.pseudo_s>=run(2);
assert(all(isPre | isPost),'A matched pair crossed the task');
d = series_spike_contrast(s.pyr,s.pyrCount,p.bla_s,p.pseudo_s,cfg.response_s);
pre = mean(d(isPre));
post = mean(d(isPost));
delta = post-pre;
reason = "";
if min(nnz(isPre),nnz(isPost))<cfg.minimum_task_pairs
    reason = "insufficient_pre_or_post_pairs";
    delta = NaN;
end
p1 = ""; p2 = "";
if ~any(isPre), p1 = "no_pre_pairs"; end
if ~any(isPost), p2 = "no_post_pairs"; end
rows = [series_metric("pre",pre,nnz(isPre),"Hz/unit",p1); ...
    series_metric("post",post,nnz(isPost),"Hz/unit",p2); ...
    series_metric("post_minus_pre",delta,min(nnz(isPre),nnz(isPost)),"Hz/unit",reason)];
period = repmat("post",numel(d),1);
period(isPre)="pre";
detail = struct('pair_effects',table(p.bla_event_row,p.segment,period,d, ...
    'VariableNames',{'event_id','segment','period','response'}), ...
    'task',table(run(1),run(2),nnz(isPre),nnz(isPost), ...
    'VariableNames',{'run_start_s','run_stop_s','pre_pairs','post_pairs'}));
files = {};
end
