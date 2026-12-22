function verify_pilot(out)
% Reconstruct the reported statistics from written CSVs and check event alignment.
cfg = config();
out = string(out);
scores = readTextTable(fullfile(out,"session_scores.csv"));
epochs = readTextTable(fullfile(out,"epoch_summary.csv"));
assert(isequal(scores.session,cfg.sessions.session));
for k = 1:height(scores)
    s = scores(k,:);
    sub = fullfile(out,s.session);
    laps = readTextTable(fullfile(sub,"lap_metrics.csv"));
    frames = readTextTable(fullfile(sub,"tracking_alignment.csv"));
    puffs = readTextTable(fullfile(sub,"puff_alignment.csv"));
    tracked = frames.frames > 0;
    assert(all(abs(frames.duration_error_s(tracked)) < 2./frames.video_rate_hz(tracked)));
    agreement = frames.combined_matching_fraction;
    assert(all(agreement >= 0.99 | isnan(agreement)));
    run = frames(frames.epoch == "run",:);
    assert(height(puffs) == s.puff_events && run.puff_count == height(puffs));
    assert(all(puffs.event_s >= run.start_s & puffs.event_s < run.end_s));
    assert(all(abs(puffs.frame_minus_event_s) <= 0.5/run.video_rate_hz + 1e-9));
    if s.current_zone_source == "event_estimate"
        picked = logical(puffs.used_for_estimate);
        assert(nnz(picked) == s.aligned_puff_groups);
        assert(all(puffs.approach_direction(picked) == s.puff_direction));
        assert(closeValue(s.current_zone_center_cm,median(puffs.event_x_cm(picked))));
        assert(closeValue(s.combined_clock_center_cm, ...
            median(puffs.combined_clock_event_x_cm(picked),'omitnan')));
    end
    if s.previous_zone_source == "event_estimate" && isfinite(s.previous_zone_center_cm)
        old = readTextTable(fullfile(sub,"previous_puff_alignment.csv"));
        picked = logical(old.used_for_estimate);
        assert(all(old.approach_direction(picked) == s.previous_puff_direction));
        assert(closeValue(s.previous_zone_center_cm,median(old.event_x_cm(picked))));
    end
    assert(issorted(laps.start_s));
    assert(all(laps.current_zone_time_s(laps.current_zone_n > 0) > 0));
    g = laps.outcome == "complete" & isfinite(laps.current_zone_mean_cm_s);
    eligible = [g & laps.epoch == "prerun" & laps.is_puff_direction, ...
        g & laps.epoch == "postrun" & laps.is_puff_direction, ...
        g & laps.epoch == "prerun" & ~laps.is_puff_direction, ...
        g & laps.epoch == "postrun" & ~laps.is_puff_direction];
    n = sum(eligible,1);
    assert(isequal(n,[s.puff_pre_available s.puff_post_available s.reverse_pre_available s.reverse_post_available]));
    assert(s.matched_laps_per_group == min([n cfg.maxEarlyLaps]));
    validateScore(s.S_cm_s,s.matched_laps_per_group,cfg.minMatchedLaps,laps,eligible,laps.used_for_S);
    validateScore(s.exploratory_S_2_laps_cm_s,cfg.exploratoryLaps, ...
        cfg.exploratoryLaps,laps,eligible,laps.used_for_exploratory_S);
    byEpoch = epochs(epochs.session == s.session,:);
    assert(all(byEpoch.has_tracking == tracked));
    for j = 1:height(byEpoch)
        inPhase = laps.epoch == byEpoch.epoch(j) & laps.outcome == "complete";
        current = inPhase & laps.is_puff_direction & laps.current_zone_n > 0;
        past = inPhase & laps.previous_zone_n > 0;
        v = sum(laps.current_zone_mean_cm_s(current).*laps.current_zone_n(current)) ...
            /sum(laps.current_zone_n(current));
        w = sum(laps.previous_zone_mean_cm_s(past).*laps.previous_zone_n(past)) ...
            /sum(laps.previous_zone_n(past));
        assert(closeValue(v,byEpoch.current_zone_cm_s(j)) && closeValue(w,byEpoch.previous_zone_cm_s(j)));
        assert(closeValue((w-v)/(w+v),byEpoch.R(j)));
        assert(closeValue(nnz(inPhase)/byEpoch.duration_s(j)*60,byEpoch.traversals_per_min(j)));
        assert(closeValue(median(laps.mean_speed_cm_s(inPhase),'omitnan'), ...
            byEpoch.track_traversal_median_cm_s(j)));
        if byEpoch.has_verified_current_zone(j)
            times = laps.current_zone_time_s(current);
            assert(closeValue(median(times),byEpoch.danger_crossing_median_s(j)));
            assert(nnz(current) == byEpoch.danger_crossings_n(j));
            approaches = laps.epoch == byEpoch.epoch(j) & laps.is_puff_direction & ...
                laps.entered_current_zone & laps.outcome ~= "censored";
            measured = approaches & (isfinite(laps.current_zone_pause_s) | ...
                isfinite(laps.incomplete_zone_pause_s));
            paused = measured & (laps.current_zone_pause_s > 0 | laps.incomplete_zone_pause_s > 0);
            assert(nnz(measured) == byEpoch.pause_opportunities_n(j));
            assert(nnz(paused) == byEpoch.paused_approaches_n(j));
            assert(closeValue(100*nnz(paused)/nnz(measured),byEpoch.paused_approaches_pct(j)));
        end
    end
    assert(closeValue(s.delta_R,byEpoch.R(3)-byEpoch.R(1)));
    assert(all(isfile(fullfile(sub,["fig1_behavior.png" "alignment_and_laps.png"]))));
    fprintf('%s: %d puffs aligned, scores and phase speeds verified.\n',s.session,height(puffs));
end
assert(isfile(fullfile(out,"score_comparison.png")));
if cfg.scope == "nine"
    assert(all(isfile(fullfile(out,["behavior_changes.csv" "animal_summary.csv" ...
        "behavior_overview.png" "speed_profile_changes.png" "speed_profiles.csv"]))));
    verifyBatch(out,epochs,scores);
end
end

function verifyBatch(out,epochs,scores)
changes = readTextTable(fullfile(out,"behavior_changes.csv"));
animals = readTextTable(fullfile(out,"animal_summary.csv"));
profiles = readTextTable(fullfile(out,"speed_profiles.csv"));
assert(isequal(changes.session,scores.session));
assert(all(ismember(profiles.session,scores.session(logical(scores.current_zone_verified)))));
assert(all(isfinite(profiles.speed_cm_s) == (profiles.frames>0)));
metrics = string(changes.Properties.VariableNames);
metrics = erase(metrics(startsWith(metrics,"post_minus_pre_")),"post_minus_pre_");
for name = metrics
    for k = 1:height(scores)
        v = epochs(epochs.session == scores.session(k),:);
        v = v.(name);
        assert(closeValue(changes.("post_minus_pre_"+name)(k),v(3)-v(1)));
    end
end
for j = 1:height(animals)
    x = changes.(animals.metric(j));
    x = x(changes.animal == animals.animal(j) & isfinite(x));
    assert(animals.valid_sessions(j) == numel(x));
    assert(closeValue(animals.median(j),median(x)));
end
end

function validateScore(score,n,minLaps,laps,eligible,selected)
if n < minLaps || any(sum(eligible,1) < n)
    assert(isnan(score) && ~any(selected));
    return
end
med = zeros(1,4);
for j = 1:4
    ids = find(eligible(:,j),n);
    assert(isequal(ids,find(eligible(:,j) & selected)));
    med(j) = median(laps.current_zone_mean_cm_s(ids));
end
assert(closeValue(score,med*[1;-1;-1;1]));
end

function yes = closeValue(a,b)
yes = abs(a-b)<1e-9 || (isnan(a) && isnan(b));
end

function t = readTextTable(file)
t = readtable(file,'TextType','string','Delimiter',',');
end
