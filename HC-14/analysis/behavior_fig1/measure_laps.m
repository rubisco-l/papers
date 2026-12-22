function laps = measure_laps(data,current,previous,cfg)
% Separate 150-cm traversals, excursions returning to their start, and gaps.
empty = struct('session',"",'epoch',"",'bout',NaN,'start_frame',NaN,'end_frame',NaN, ...
    'start_s',NaN,'end_s',NaN,'direction',NaN,'outcome',"",'excursion_cm',NaN, ...
    'duration_s',NaN,'mean_speed_cm_s',NaN,'observed_fraction',NaN, ...
    'puff_count',NaN,'entered_current_zone',false,'crossed_current_zone',false, ...
    'current_zone_n',0,'current_zone_mean_cm_s',NaN,'current_zone_time_s',NaN, ...
    'current_zone_pause_s',NaN,'current_zone_pauses',NaN, ...
    'incomplete_zone_time_s',NaN,'incomplete_zone_pause_s',NaN,'anticipatory_mean_cm_s',NaN, ...
    'previous_zone_n',0,'previous_zone_mean_cm_s',NaN);
rows = repmat(empty,0,1);
for phase = 1:numel(data.epoch)
    e = data.epoch(phase);
    x = e.x;
    if isempty(x), continue, end
    inside = x > data.limits(1) & x < data.limits(2);
    segments = logicalIntervals(inside);
    bout = 0;
    for j = 1:size(segments,1)
        a = segments(j,1);
        b = segments(j,2);
        i = a:b;
        if range(x(i)) < cfg.minExcursionCm, continue, end
        [from,to] = deal(NaN);
        if a > 1 && isfinite(x(a-1)), from = 2*(x(a-1) <= data.limits(1))-1; end
        if b < numel(x) && isfinite(x(b+1)), to = 2*(x(b+1) >= data.limits(2))-1; end
        outcome = "censored";
        if isfinite(from) && isfinite(to)
            outcome = "turn";
            if from == to, outcome = "complete"; end
        end
        bout = bout+1;
        row = empty;
        row.session = data.session;
        row.epoch = e.name;
        row.bout = bout;
        row.start_frame = a;
        row.end_frame = b;
        row.start_s = e.t(a);
        row.end_s = e.t(b);
        row.direction = from;
        row.outcome = outcome;
        row.excursion_cm = range(x(i));
        row.duration_s = numel(i)/data.fs;
        row.mean_speed_cm_s = mean(e.v(i),'omitnan');
        row.observed_fraction = mean(isfinite(e.observed(i)));
        pulse = e.puffs(e.puffs >= row.start_s & e.puffs <= row.end_s);
        row.puff_count = numel(pulse);
        if current.valid && isfinite(from)
            distal = current.x;
            if from ~= current.direction
                distal = distal - current.direction*cfg.zoneCm;
            end
            [frames,entered,crossed,incomplete] = zone_frames(e,i,distal,from, ...
                cfg.zoneCm,cfg.minZoneFrames);
            row.entered_current_zone = entered;
            row.crossed_current_zone = crossed;
            if ~isempty(frames)
                v = e.v(frames);
                row.current_zone_n = numel(frames);
                row.current_zone_mean_cm_s = mean(v);
                row.current_zone_time_s = numel(frames)/data.fs;
                [row.current_zone_pause_s,row.current_zone_pauses] = pauseTime(v,data.fs,cfg);
                clean = true(size(frames));
                if ~isempty(pulse)
                    filterHalfWidth = (ceil(4*cfg.speedSigmaFrames) + ...
                        floor(cfg.positionMedianFrames/2)+1)/data.fs;
                    clean = e.t(frames) < pulse(1)-filterHalfWidth;
                end
                if nnz(clean) >= cfg.minZoneFrames
                    row.anticipatory_mean_cm_s = mean(v(clean));
                end
            end
            if ~isempty(incomplete)
                row.incomplete_zone_time_s = numel(incomplete)/data.fs;
                row.incomplete_zone_pause_s = pauseTime(e.v(incomplete),data.fs,cfg);
            end
        end
        if previous.valid && from == previous.direction
            frames = zone_frames(e,i,previous.x,from,cfg.zoneCm,cfg.minZoneFrames);
            row.previous_zone_n = numel(frames);
            row.previous_zone_mean_cm_s = mean(e.v(frames));
        end
        rows(end+1,1) = row; %#ok<AGROW>
    end
end
laps = struct2table(rows);
end

function [time,n] = pauseTime(v,fs,cfg)
pauses = logicalIntervals(v <= cfg.pauseSpeed);
counts = pauses(:,2)-pauses(:,1)+1;
counts = counts(counts/fs >= cfg.minPauseS);
time = sum(counts)/fs;
n = numel(counts);
end
