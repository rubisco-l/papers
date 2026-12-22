function m = cox_sleep_qc(m,cfg)
% Join session-level staging flags to a manifest without changing its order.
% Mapping notes do not carry all warnings in the expanded cohort.
qc = readtable(cfg.sleep_status,'TextType','string','Delimiter',',');
[found,idx] = ismember(m.session,qc.session);
assert(all(found) && numel(unique(qc.session))==height(qc));
assert(all(qc.status(idx)=="complete") && all(ismember(qc.qc_pass(idx),[0 1])));
m.sleep_qc_flag = qc.qc_pass(idx)==0;
end
