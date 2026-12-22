function [d,metric] = cox_erp_spectrum(erp,cfg)
% Apply Welch to each average ERP using the original duration, overlap and grid.
n = round(cfg.spec_window_s*cfg.analysis_fs);
% Apply the same Hamming window to every original or surrogate average ERP.
[psd,f] = pwelch(erp.traces',hamming(n),round(cfg.spec_overlap*n),cfg.spec_nfft,cfg.analysis_fs);
keep = f>0 & f<=cfg.freq(end);
d.axis = f(keep)';
psd = psd(keep,:);
d.real = psd(:,1)';
d.null_mean = mean(psd(:,2:end),2)';
d.z = (d.real-d.null_mean)./std(psd(:,2:end),0,2)';
[peak,i] = max(d.z);
metric = {d.real(i)-d.null_mean(i),peak,NaN,NaN,d.axis(i),nnz(d.z>=3),0,NaN, ...
    "one_sided_z3_nominal"};
end
