function [d,metric] = cox_erp(c,plan,target,cfg)
% Compute trial-centered ERP for the observed and all surrogate event sets.
lags = -plan.radius:plan.radius;
d.axis = lags/c.fs;
d.traces = cox_average(c.lfp(:,target),cox_weights(plan,c,1),lags);
% Trial centering and the across-trial average commute by linearity.
d.traces = d.traces-mean(d.traces,2);
d.real = d.traces(1,:);
null = d.traces(2:end,:);
d.ci = prctile(null,cfg.erp_ci,1);
d.null_mean = mean(null,1);
d.z = (d.real-d.null_mean)./std(null,0,1);
outside = d.real<d.ci(1,:) | d.real>d.ci(2,:);
[~,i] = max(abs(d.z));
metric = {d.real(i)-d.null_mean(i),d.z(i),d.axis(i),NaN,NaN,nnz(outside),0,NaN, ...
    "pointwise_95_interval"};
end
