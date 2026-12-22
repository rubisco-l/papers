function [eventRows, summary] = measure_bla_event_features(pairs, bla, spectra, blaSpikes, response, cfg)
% Join detector features and test within-NREM-segment associations for matched BLA pairs.
% Spectra come from the existing 250 ms raw LFP measurements aligned to detector peaks.
ix = pairs.bla_event_row;
ev = bla(ix,:);
assert(all(abs(ev.peak_s-pairs.bla_s) < 1e-8), 'BLA event row mismatch');
[found, loc] = ismember([ev.epoch round(ev.peak_s*1e6)], ...
    [spectra.epoch round(spectra.peak_s*1e6)],'rows');
assert(all(found) && all(abs(spectra.start_s(loc)-ev.start_s)<1e-8) && ...
    all(abs(spectra.stop_s(loc)-ev.stop_s)<1e-8),'BLA spectrum source mismatch');
power = ev.peak_normed_power;
duration = 1000*(ev.stop_s-ev.start_s);
frequency = spectra.peak_hz(loc);
nearLine = spectra.near_line_harmonic(loc);
active = nan(height(ev),1);
if ~isempty(blaSpikes)
    active = zeros(height(ev),1);
    for c = 1:numel(blaSpikes)
        count = diff(count_through(blaSpikes{c},[ev.start_s ev.stop_s]),1,2);
        active = active + (count > 0);
    end
    active = active / numel(blaSpikes);
end
eventRows = table(pairs.bla_event_row,pairs.segment,pairs.group,pairs.bla_s, ...
    power,duration,frequency,nearLine,active,repmat(numel(blaSpikes),height(ev),1),response, ...
    'VariableNames',{'bla_event_row','segment','group','bla_s','peak_normed_power', ...
    'duration_ms','raw_peak_hz','near_line','bla_active_fraction','bla_units','hpc_post_minus_pre_hz'});
features = ["peak_normed_power","duration_ms","raw_peak_hz","bla_active_fraction"];
summary = table();
for g = 1:3
    for feature = features
        x = eventRows.(feature);
        keep = pairs.group == g & isfinite(x);
        if feature == "raw_peak_hz"
            keep = keep & ~nearLine;
        end
        y = response(keep);
        xs = x(keep);
        segment = pairs.segment(keep);
        for s = unique(segment)'
            select = segment == s;
            xs(select) = xs(select) - mean(xs(select));
            y(select) = y(select) - mean(y(select));
        end
        variable = std(xs);
        slope = NaN;
        if numel(xs) >= cfg.feature_min_events && isfinite(variable) && variable > 0
            standardized = xs / variable;
            slope = standardized' * y / (standardized' * standardized);
        end
        summary = [summary; table(g,feature,nnz(keep),numel(unique(segment)),variable,slope, ...
            'VariableNames',{'group','feature','pairs','segments','within_segment_sd', ...
            'hz_per_within_segment_sd'})];
    end
end
end
