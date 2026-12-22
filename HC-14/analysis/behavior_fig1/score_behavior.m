function [summary, byEpoch, sensitivity, laps] = score_behavior(data,current,previous,laps,cfg)
% Fig. 1b uses frame-weighted zone speeds. S gives each selected lap one vote.
phases = ["prerun";"run";"postrun"];
laps.is_puff_direction = current.valid & laps.direction == current.direction;
complete = laps.outcome == "complete";
[score,n,counts,speeds,use] = matchedScore(laps,current.direction,cfg.maxEarlyLaps,cfg.minMatchedLaps);
laps.used_for_S = use;
[exploratory,~,~,~,exploratoryUse] = matchedScore(laps,current.direction, ...
    cfg.exploratoryLaps,cfg.exploratoryLaps);
laps.used_for_exploratory_S = exploratoryUse;
control = laps;
control.current_zone_mean_cm_s(:) = NaN;
control.current_zone_n(:) = 0;
for j = find(complete & laps.is_puff_direction)'
    e = data.epoch(phases == laps.epoch(j));
    ids = laps.start_frame(j):laps.end_frame(j);
    frames = zone_frames(e,ids,current.x-current.direction*cfg.controlOffsetCm, ...
        current.direction,cfg.zoneCm,cfg.minZoneFrames);
    control.current_zone_mean_cm_s(j) = mean(e.v(frames));
    control.current_zone_n(j) = numel(frames);
end

for k = 1:3
    e = data.epoch(k);
    at = laps.epoch == phases(k);
    risk = at & laps.is_puff_direction;
    safe = at & ~laps.is_puff_direction & isfinite(laps.direction);
    completeRisk = risk & complete;
    entered = risk & laps.entered_current_zone & laps.outcome ~= "censored";
    crossed = completeRisk & laps.current_zone_n > 0;
    measuredApproach = entered & (isfinite(laps.current_zone_pause_s) | ...
        isfinite(laps.incomplete_zone_pause_s));
    paused = measuredApproach & (laps.current_zone_pause_s > 0 | laps.incomplete_zone_pause_s > 0);
    vCurrent(k,1) = weightedSpeed(laps.current_zone_mean_cm_s(completeRisk), ... %#ok<AGROW>
        laps.current_zone_n(completeRisk));
    vPrevious(k,1) = weightedSpeed(laps.previous_zone_mean_cm_s(at & complete), ... %#ok<AGROW>
        laps.previous_zone_n(at & complete));
    if vPrevious(k) + vCurrent(k) > 0
        ratio(k,1) = (vPrevious(k)-vCurrent(k))/(vPrevious(k)+vCurrent(k)); %#ok<AGROW>
    else
        ratio(k,1) = NaN; %#ok<AGROW>
    end
    nRisk(k,1) = nnz(completeRisk); %#ok<AGROW>
    nSafe(k,1) = nnz(safe & complete); %#ok<AGROW>
    nCensored(k,1) = nnz(at & laps.outcome == "censored"); %#ok<AGROW>
    turns(k,1) = nnz(risk & laps.outcome == "turn"); %#ok<AGROW>
    reached(k,1) = nnz(entered); %#ok<AGROW>
    turnedBeforePuff(k,1) = nnz(entered & ~laps.crossed_current_zone & laps.outcome == "turn"); %#ok<AGROW>
    nPuffs(k,1) = numel(e.puffs); %#ok<AGROW>
    elapsed(k,1) = e.end-e.start; %#ok<AGROW>
    lr(k,1) = nnz(at & complete & laps.direction == 1); %#ok<AGROW>
    rl(k,1) = nnz(at & complete & laps.direction == -1); %#ok<AGROW>
    nCrossed(k,1) = nnz(crossed); %#ok<AGROW>
    nApproaches(k,1) = nnz(measuredApproach); %#ok<AGROW>
    nPaused(k,1) = nnz(paused); %#ok<AGROW>
    crossingTime(k,1) = median(laps.current_zone_time_s(crossed)); %#ok<AGROW>
    trackSpeed(k,1) = median(laps.mean_speed_cm_s(at & complete),'omitnan'); %#ok<AGROW>
    vUpstream(k,1) = weightedSpeed(control.current_zone_mean_cm_s(completeRisk), ... %#ok<AGROW>
        control.current_zone_n(completeRisk));
end
hasTracking = isfinite(elapsed);
hasZone = hasTracking & current.valid;
directionalCounts = [nRisk nSafe turns reached turnedBeforePuff nCrossed nApproaches nPaused];
directionalCounts(~hasZone,:) = NaN;
trackCounts = [nPuffs nCensored lr rl];
trackCounts(~hasTracking,:) = NaN;
byEpoch = table(repmat(data.session,3,1),phases,elapsed,trackCounts(:,1), ...
    directionalCounts(:,1),directionalCounts(:,2),trackCounts(:,2), ...
    directionalCounts(:,3),directionalCounts(:,4),directionalCounts(:,5), ...
    (lr+rl)./elapsed*60,vCurrent,vPrevious,ratio,hasTracking,hasZone, ...
    trackCounts(:,3),trackCounts(:,4),directionalCounts(:,6),crossingTime, ...
    directionalCounts(:,7),directionalCounts(:,8),nPaused./nApproaches*100, ...
    turnedBeforePuff./reached*100,vUpstream,trackSpeed, ...
    'VariableNames',{'session','epoch','duration_s','puff_events','complete_puff_dir', ...
    'complete_reverse','censored','turns_puff_dir','entered_danger_puff_dir', ...
    'turned_before_puff','traversals_per_min','current_zone_cm_s','previous_zone_cm_s','R', ...
    'has_tracking','has_verified_current_zone','complete_left_to_right','complete_right_to_left', ...
    'danger_crossings_n','danger_crossing_median_s','pause_opportunities_n','paused_approaches_n', ...
    'paused_approaches_pct','turns_before_puff_pct','upstream_same_direction_cm_s', ...
    'track_traversal_median_cm_s'});

firstPuff = min([data.epoch(2).puffs; Inf]);
training = laps.epoch == "run" & complete & laps.is_puff_direction & ...
    isfinite(laps.anticipatory_mean_cm_s) & laps.start_s >= firstPuff;
trainingV = laps.anticipatory_mean_cm_s(training);
k = min(cfg.maxEarlyLaps,floor(numel(trainingV)/2));
acquisition = NaN;
if k >= cfg.minMatchedLaps
    acquisition = median(trainingV(1:k))-median(trainingV(end-k+1:end));
end

summary = table(data.session,previous.session,current.x,current.combined_clock_center, ...
    current.direction,current.source, ...
    previous.x,previous.direction,previous.source,previous.overlap,current.count,current.groups, ...
    current.support,current.mad,n,counts(1),counts(2),counts(3),counts(4), ...
    speeds(1),speeds(2),speeds(3),speeds(4),speeds(1)-speeds(2),speeds(3)-speeds(4), ...
    score,exploratory,ratio(1),ratio(2),ratio(3),ratio(3)-ratio(1),k,acquisition, ...
    hasTracking(1),current.valid,previous.valid,current.outside_run, ...
    'VariableNames',{'session','previous_session','current_zone_center_cm', ...
    'combined_clock_center_cm','puff_direction', ...
    'current_zone_source','previous_zone_center_cm','previous_puff_direction', ...
    'previous_zone_source','previous_zone_overlaps_current','puff_events','puff_groups', ...
    'aligned_puff_groups','puff_position_mad_cm', ...
    'matched_laps_per_group','puff_pre_available','puff_post_available', ...
    'reverse_pre_available','reverse_post_available','puff_pre_cm_s','puff_post_cm_s', ...
    'reverse_pre_cm_s','reverse_post_cm_s','puff_slowing_cm_s','reverse_slowing_cm_s','S_cm_s', ...
    'exploratory_S_2_laps_cm_s', ...
    'R_pre','R_run','R_post','delta_R','acquisition_laps_per_block','acquisition_slowing_cm_s', ...
    'pre_run_available','current_zone_verified','previous_zone_verified','puffs_outside_run'});

sensitivity = table('Size',[0 6], ...
    'VariableTypes',{'string','string','double','double','double','double'}, ...
    'VariableNames',{'session','method','width_cm','center_shift_cm','matched_laps_per_group','S_cm_s'});
if ~current.valid, return, end
for width = cfg.zoneChecksCm
    variant = cfg;
    variant.zoneCm = width;
    for shift = cfg.centerChecksCm
        zone = current;
        zone.x = zone.x + shift;
        trial = measure_laps(data,zone,previous,variant);
        [s,k] = matchedScore(trial,current.direction,cfg.maxEarlyLaps,cfg.minMatchedLaps);
        sensitivity(end+1,:) = {data.session,"early_matched_reverse",width,shift,k,s};
        [s,k] = matchedScore(trial,current.direction,cfg.exploratoryLaps,cfg.exploratoryLaps);
        sensitivity(end+1,:) = {data.session,"exploratory_two_laps",width,shift,k,s};
    end
end
for count = [3 Inf]
    [s,k] = matchedScore(laps,current.direction,count,cfg.minMatchedLaps);
    method = "first3_matched";
    if isinf(count), method = "all_matched"; end
    sensitivity(end+1,:) = {data.session,method,cfg.zoneCm,0,k,s};
end
allScore = NaN;
if all(counts >= cfg.minMatchedLaps)
    allMedians = groupMedians(laps,current.direction);
    allScore = allMedians(1)-allMedians(2)-allMedians(3)+allMedians(4);
end
sensitivity(end+1,:) = {data.session,"all_valid_unmatched",cfg.zoneCm,0,NaN,allScore};

both = laps(laps.is_puff_direction & laps.epoch ~= "run" & complete,:);
counterfactual = control(control.is_puff_direction & control.epoch ~= "run" & complete,:);
both.direction(:) = 1;
counterfactual.direction(:) = -1;
[s,k] = matchedScore([both;counterfactual],1,cfg.maxEarlyLaps,cfg.minMatchedLaps);
sensitivity(end+1,:) = {data.session,"same_direction_upstream_control",cfg.zoneCm,0,k,s};
[s,k] = matchedScore([both;counterfactual],1,cfg.exploratoryLaps,cfg.exploratoryLaps);
sensitivity(end+1,:) = {data.session,"exploratory_two_laps_upstream",cfg.zoneCm,0,k,s};
end

function v = weightedSpeed(speed,n)
good = isfinite(speed) & n > 0;
v = sum(speed(good).*n(good))/sum(n(good));
end

function groups = scoreGroups(laps,direction)
eligible = laps.outcome == "complete" & isfinite(laps.current_zone_mean_cm_s);
pre = laps.epoch == "prerun";
post = laps.epoch == "postrun";
puff = laps.direction == direction;
groups = [eligible & pre & puff, eligible & post & puff, ...
    eligible & pre & ~puff, eligible & post & ~puff];
end

function med = groupMedians(laps,direction)
groups = scoreGroups(laps,direction);
med = nan(1,4);
for j = 1:4
    med(j) = median(laps.current_zone_mean_cm_s(groups(:,j)));
end
end

function [score,n,counts,med,use] = matchedScore(laps,direction,maxLaps,minLaps)
groups = scoreGroups(laps,direction);
counts = sum(groups,1);
n = min([counts maxLaps]);
med = nan(1,4);
score = NaN;
use = false(height(laps),1);
if n < minLaps, return, end
for j = 1:4
    ids = find(groups(:,j),n);
    med(j) = median(laps.current_zone_mean_cm_s(ids));
    use(ids) = true;
end
score = med(1)-med(2)-med(3)+med(4);
end
