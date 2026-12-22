function [zone, events] = infer_puff(data,cfg)
% Infer the event location from first pulses in separate approaches.
run = data.epoch(2);
t = run.puffs;
n = numel(t);
first = [true; diff(t) > cfg.puffRepeatS];
first = first(1:n);
index = min(numel(run.t),max(1,round((t-run.start)*data.fs)+1));
x = run.x(index);
rawX = run.observed(index);
dt = run.t(index)-t;
combinedDt = dt + (round(run.start*data.fs)+run.combined_offset_frames)/data.fs-run.start;
combinedX = nan(size(x));
if isfinite(run.combined_offset_frames)
    iCombined = round(t*data.fs)-round(run.start*data.fs)-run.combined_offset_frames+1;
    available = iCombined >= 1 & iCombined <= numel(run.x);
    combinedX(available) = run.x(iCombined(available));
end
before = frameMedian(run,t-cfg.directionLookbackS(1),data.fs);
near = frameMedian(run,t-cfg.directionLookbackS(2),data.fs);
dx = near-before;
direction = sign(dx);
direction(abs(dx) < cfg.minApproachDxCm | ~isfinite(dx)) = 0;
eligible = first & isfinite(x) & direction ~= 0;
signs = direction(eligible);
chosen = sign(sum(signs));
support = sum(signs == chosen);
agreement = support/max(1,numel(signs));
used = eligible & direction == chosen & chosen ~= 0;
center = median(x(used));
spread = median(abs(x(used)-center));
valid = support >= cfg.minPuffGroups && agreement >= cfg.minDirectionAgreement && ...
    spread <= cfg.maxPuffMadCm;
source = "event_estimate";
if ~isempty(data.authorPuff)
    center = data.authorPuff(1);
    chosen = data.authorPuff(2);
    valid = true;
    source = "author_airpuff_mat";
end
if ~valid
    source = "insufficient_event_alignment";
end
if ~isfinite(center) || ~all(center-chosen*cfg.zoneCm > data.limits(1) & ...
        center-chosen*cfg.zoneCm < data.limits(2) & ...
        center > data.limits(1) & center < data.limits(2))
    valid = false;
    source = "zone_outside_lap_limits";
end
zone = struct('x',center,'direction',chosen,'valid',valid,'source',source, ...
    'count',n,'groups',sum(first),'support',support,'agreement',agreement, ...
    'mad',spread,'outside_run',numel(data.allPuffs)-n, ...
    'combined_clock_center',median(combinedX(used),'omitnan'));
events = table(repmat(data.session,n,1),t,t-run.start,index,dt,combinedDt,rawX,x,combinedX, ...
    before,near,dx,direction,cumsum(first),first,used,x-center, ...
    'VariableNames',{'source_session','event_s','run_time_s','run_frame', ...
    'frame_minus_event_s','combined_frame_minus_event_s','observed_x_cm','event_x_cm', ...
    'combined_clock_event_x_cm', ...
    'x_1s_before_cm','x_0p15s_before_cm','approach_dx_cm','approach_direction', ...
    'puff_group','first_in_group','used_for_estimate','deviation_cm'});
end

function y = frameMedian(epoch,t,fs)
y = nan(size(t));
for i = 1:numel(t)
    at = round((t(i)-epoch.start)*fs)+1;
    ids = max(1,at-2):min(numel(epoch.x),at+2);
    if numel(ids) == 5
        y(i) = median(epoch.x(ids),'omitnan');
    end
end
end
