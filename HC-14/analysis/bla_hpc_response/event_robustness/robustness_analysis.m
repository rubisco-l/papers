function [rows,detail,files] = robustness_analysis(s,cfg)
% Re-anchor candidate HFOs and compare matched pyramidal contrasts across definitions.
peak = s.bla.peak_s;
power = peak;
clean = s.clean;
valid = false(size(peak));
for j = 1:height(clean)
    valid = valid | (peak>=clean.start_s(j)+.65 & peak<clean.stop_s(j)-.65);
end
rad = round(.22*s.fs);
wave = read_series_lfp(s,s.blaChannel,peak(valid),rad);
if ~isempty(wave)
    [b,a] = butter(3,[100 300]/(s.fs/2),'bandpass');
    envelope = movmean(filtfilt(b,a,wave).^2,max(1,round(.008*s.fs)),1);
    ids = find(valid);
    for j = 1:numel(ids)
        i = ids(j);
        w = round(([s.bla.start_s(i) s.bla.stop_s(i)]-peak(i))*s.fs) + rad + 1;
        assert(w(1)>=1 && w(2)<=size(wave,1) && w(2)>=w(1));
        [~,m] = max(envelope(w(1):w(2),j));
        power(i) = peak(i)+(w(1)+m-rad-2)/s.fs;
    end
end
onset = s.bla.start_s;
anchors = [onset peak power];
names = ["onset","trough","power"];
rows = table();
pairRows = table();
for a = 1:3
    for w = cfg.iso_windows_s
        times = anchors(:,a);
        if a==3, times(~valid)=NaN; end
        p = series_match(s,times,"isolated",w,cfg);
        d = series_spike_contrast(s.pyr,s.pyrCount,p.actual_s,p.pseudo_s,cfg.response_s);
        label = names(a)+"_"+compose('%dms',round(w*1e3));
        reason = "";
        if isempty(d), reason = "no_matched_events"; end
        rows = [rows;series_metric(label,mean(d),height(p),"Hz/unit",reason)];
        p.metric = repmat(label,height(p),1);
        p.response = d;
        pairRows = [pairRows;p];
        assert(all(min(p.actual_prior_s,p.actual_next_s)>w & ...
            min(p.pseudo_prior_s,p.pseudo_next_s)>w));
    end
end
detail = struct('pair_effects',pairRows, ...
    'anchor_times',table((1:numel(peak))',onset,peak,power,valid, ...
    'VariableNames',{'event_id','onset_s','trough_s','power_s','power_checked'}));
files = {};
end
