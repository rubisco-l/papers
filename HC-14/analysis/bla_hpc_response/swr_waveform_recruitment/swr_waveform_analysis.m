function [rows,detail,files] = swr_waveform_analysis(s,cfg)
% Measure matched low-frequency HPC voltage and recruitment in paired HPC SWRs.
iso = s.pairs(s.pairs.group==1,:);
n = height(iso);
rad = round(.50*s.fs);
t = (-rad:rad)'/s.fs;
[bf,af] = butter(3,[2 20]/(s.fs/2),'bandpass');
wave = read_series_lfp(s,s.hpcChannel,[iso.bla_s;iso.pseudo_s],rad);
post = t>=0 & t<=.05;
base = t>=-.25 & t<=-.15;
show = abs(t)<=cfg.wave_window_s;
actual = nan(nnz(show),1);
pseudo = actual;
voltage = nan(n,1);
if n>0
    wave = filtfilt(bf,af,wave);
    wave = wave-mean(wave(base,:),1);
    actual = mean(wave(show,1:n),2);
    pseudo = mean(wave(show,n+1:end),2);
    voltage = mean(wave(post,1:n)-wave(post,n+1:end),1)';
end
p = s.pairs(ismember(s.pairs.group,[2 3]),:);
[~,use] = unique([p.hpc_event_row p.pseudo_hpc_event_row],'rows','stable');
p = p(use,:);
h1 = s.hpc(p.hpc_event_row,:);
h0 = s.hpc(p.pseudo_hpc_event_row,:);
assert(all(p.hpc_event_row~=p.pseudo_hpc_event_row));
m = height(p);
target = [h1.peak_s;h0.peak_s];
bounds = target+[-.020 .020];
active = zeros(2*m,1);
for k=1:numel(s.trains)
    active = active+double(diff(count_through(s.trains{k},bounds),1,2)>0);
end
active = active/numel(s.trains);
d = active(1:m)-active(m+1:end);
duration = ((h1.stop_s-h1.start_s)-(h0.stop_s-h0.start_s))*1e3;
power = h1.peak_normed_power-h0.peak_normed_power;
note = ""; if m==0, note = "no_cooccurring_matched_swr"; end
waveNote = ""; if n==0, waveNote = "no_isolated_pairs"; end
rows = [series_metric("hpc_swr_active_fraction",mean(d),m,"fraction difference",note); ...
    series_metric("hpc_swr_duration_ms",mean(duration),m,"ms",note); ...
    series_metric("hpc_swr_detector_power",mean(power),m,"detector power units",note); ...
    series_metric("isolated_hpc_post_voltage",mean(voltage),n,"ADC",waveNote)];
detail = struct('waveform',table(t(show)*1e3,actual,pseudo,actual-pseudo, ...
    'VariableNames',{'lag_ms','actual_adc','pseudo_adc','diff_adc'}), ...
    'swr_pairs',table(p.hpc_event_row,p.pseudo_hpc_event_row,p.group,d,duration,power, ...
    'VariableNames',{'actual_hpc_row','pseudo_hpc_row','bla_group','active_fraction_diff','duration_diff_ms','power_diff'}), ...
    'isolated_voltage',table(iso.bla_event_row,voltage,'VariableNames',{'event_id','post_voltage_diff'}));
files = {};
end
