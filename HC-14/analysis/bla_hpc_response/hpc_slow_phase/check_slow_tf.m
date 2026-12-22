function err = check_slow_tf(tf,s,cfg)
% Reconcile precomputed low-frequency means with both final full Cox maps.
idx = cfg.freq>=cfg.roi(1) & cfg.freq<=cfg.roi(2);
for k=1:2
    a = load(fullfile(cfg.control,cfg.methods(k+2),s+"_BLA_to_HPC.mat"),'d');
    roi = abs(a.d.axis)<=cfg.roi_ms/1000;
    err(k,1) = abs(tf(1,k,1)-mean(a.d.real(idx,roi),'all'));
    err(k,2) = abs(mean(tf(1,k,2:end))-mean(a.d.null_mean(idx,roi),'all'));
end
assert(max(err,[],'all')<1e-6);
end
