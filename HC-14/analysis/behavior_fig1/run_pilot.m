function out = run_pilot()
% Run the configured sessions and save verified outputs in a new directory.
cfg = config();
assert(isfolder(cfg.dataRoot), 'Set HC14_DATA_ROOT to the HC-14 data directory.');
if strlength(cfg.output)==0
    stamp = string(datetime('now','TimeZone','Asia/Shanghai','Format','yyyyMMdd_HHmmss_SSS'));
    cfg.output = fullfile(cfg.root,"result","behavior_fig1",cfg.scope+"_"+stamp);
end
assert(~isfolder(cfg.output) && ~isfile(cfg.output), 'Output already exists: %s',cfg.output);
mkdir(cfg.output);
out = cfg.output;
diary(fullfile(out,"run.log"));
cleanup = onCleanup(@() diary('off'));
disp(cfg.sessions);

for j = 1:height(cfg.sessions)
    session = cfg.sessions.session(j);
    data = load_behavior(cfg.dataRoot,session,cfg);
    [current,events] = infer_puff(data,cfg);
    if current.outside_run ~= 0
        current.valid = false;
        current.source = "puff_outside_training";
    end
    previousSession = cfg.sessions.previous_session(j);
    [previous,oldData,oldEvents] = previousPuff(previousSession,data,current,cfg);
    laps = measure_laps(data,current,previous,cfg);
    [score,byEpoch,sensitivity,laps] = score_behavior(data,current,previous,laps,cfg);
    profile = position_profiles(data,laps,current,cfg);
    [tracking,rewards] = alignmentTables(data);
    assert(all(tracking.combined_matching_fraction >= 0.99 | ...
        isnan(tracking.combined_matching_fraction)), ...
        'Combined WHL does not match the phase files for %s.', session);
    assert(all(abs(events.frame_minus_event_s) <= 0.5/data.fs + 1e-9));

    sub = fullfile(out,session);
    mkdir(sub);
    writetable(laps,fullfile(sub,"lap_metrics.csv"));
    writetable(tracking,fullfile(sub,"tracking_alignment.csv"));
    writetable(rewards,fullfile(sub,"reward_alignment.csv"));
    writetable(events,fullfile(sub,"puff_alignment.csv"));
    if ~isempty(oldData)
        writetable(oldEvents,fullfile(sub,"previous_puff_alignment.csv"));
        writetable(alignmentTables(oldData),fullfile(sub,"previous_tracking_alignment.csv"));
        files = [data.files;oldData.files];
    else
        files = data.files;
    end
    if cfg.manifest ~= "", files(end+1) = cfg.manifest; end
    sourceFiles{j} = files; %#ok<AGROW>
    plot_behavior(data,current,previous,events,laps,score,byEpoch,profile,sub,cfg);
    allScores{j} = score; %#ok<AGROW>
    allEpochs{j} = byEpoch; %#ok<AGROW>
    variants{j} = sensitivity; %#ok<AGROW>
    profiles{j} = profile; %#ok<AGROW>
    fprintf('%s | %d puffs | current %.2f cm | previous %s | S %.2f cm/s | delta R %.4f\n', ...
        session,current.count,current.x,previous.source,score.S_cm_s,score.delta_R);
end

scores = vertcat(allScores{:});
epochs = vertcat(allEpochs{:});
sensitivity = vertcat(variants{:});
writetable(scores,fullfile(out,"session_scores.csv"));
writetable(epochs,fullfile(out,"epoch_summary.csv"));
writetable(sensitivity,fullfile(out,"score_sensitivity.csv"));
plot_score_comparison(scores,sensitivity,out,cfg);
if cfg.scope == "nine"
    summarize_batch(scores,epochs,vertcat(profiles{:}),out,cfg);
end
recordProvenance(cfg,unique(vertcat(sourceFiles{:}),'stable'));
fprintf('Completed %d sessions. %s\n',height(scores),out);
end

function [zone,previous,events] = previousPuff(session,current,currentZone,cfg)
zone = struct('session',session,'x',NaN,'direction',NaN,'valid',false, ...
    'source',"previous_session_missing",'overlap',false);
previous = [];
events = table();
if session == ""
    zone.source = "no_earlier_record_in_inventory";
    return
end
roots = unique([cfg.previousRoot cfg.dataRoot],'stable');
roots(strlength(roots)==0) = [];
for root = roots
    try
        previous = load_behavior(root,session,cfg);
        break
    catch err
        if ~strcmp(err.identifier,'behavior:MissingInputs'), rethrow(err), end
        fprintf('%s\n',err.message);
    end
end
if isempty(previous), return, end
[z,events] = infer_puff(previous,cfg);
zone.source = z.source;
if ~z.valid, return, end
part = previous.epoch(2).combined_matching_fraction;
if isfinite(part) && part < 0.99
    zone.source = "previous_tracking_unverified";
    return
end
if z.outside_run ~= 0
    zone.source = "previous_puff_outside_run";
    return
end
if any(abs(previous.ends-current.ends) > cfg.maxEndpointsDifferenceCm)
    zone.source = "previous_track_geometry_unverified";
    return
end
zone.x = z.x;
zone.direction = z.direction;
zone.overlap = zone.direction == currentZone.direction && abs(zone.x-currentZone.x) < cfg.zoneCm;
limits = [zone.x zone.x-zone.direction*cfg.zoneCm];
if min(limits) <= current.limits(1) || max(limits) >= current.limits(2)
    zone.source = "previous_zone_outside_current_lap_limits";
    return
end
zone.valid = true;
end

function [tracking,rewards] = alignmentTables(data)
for k = 1:3
    e = data.epoch(k);
    rows(k) = struct('session',data.session,'epoch',e.name,'start_s',e.start,'end_s',e.end, ... %#ok<AGROW>
        'video_rate_hz',data.fs,'frames',numel(e.t),'duration_error_s',e.duration_error_s, ...
        'observed_fraction',mean(isfinite(e.observed)),'usable_fraction',mean(isfinite(e.x)), ...
        'combined_offset_frames',e.combined_offset_frames, ...
        'combined_matching_fraction',e.combined_matching_fraction,'puff_count',numel(e.puffs), ...
        'lap_left_cm',data.limits(1),'lap_right_cm',data.limits(2), ...
        'observed_x_p01_cm',data.ends(1),'observed_x_p99_cm',data.ends(2));
end
tracking = struct2table(rows);
n = numel(data.rewardTime);
phase = strings(n,1);
x = nan(n,1);
for j = 1:n
    t = data.rewardTime(j);
    for e = data.epoch
        if t >= e.start && t < e.end
            at = min(numel(e.t),round((t-e.start)*data.fs)+1);
            phase(j) = e.name;
            x(j) = e.x(at);
            break
        end
    end
end
correct = isfinite(x) & sign(x-mean(data.ends)) == data.rewardSide;
rewards = table(data.rewardTime,data.rewardSide,phase,x,isfinite(x),correct, ...
    'VariableNames',{'event_s','reward_side','epoch','event_x_cm','has_position','matches_track_half'});
end

function recordProvenance(cfg,source)
here = string(fileparts(mfilename('fullpath')));
scripts = dir(fullfile(here,'*.m'));
input = [source; fullfile(string({scripts.folder}'),string({scripts.name}'))];
hash = strings(size(input));
for j = 1:numel(input)
    fid = fopen(input(j),'r');
    assert(fid >= 0,'Cannot read input for SHA-256: %s',input(j));
    state = java.security.MessageDigest.getInstance('SHA-256');
    chunk = fread(fid,1048576,'*uint8');
    while ~isempty(chunk)
        state.update(typecast(chunk(:),'int8'));
        chunk = fread(fid,1048576,'*uint8');
    end
    fclose(fid);
    hash(j) = lower(reshape(dec2hex(typecast(state.digest(),'uint8'),2).',1,[]));
end
writetable(table(input,hash,'VariableNames',{'path','sha256'}), ...
    fullfile(cfg.output,"inputs_sha256.csv"));
[status,revision] = system('git rev-parse HEAD');
if status ~= 0, revision = 'unavailable'; end
record = struct('run_time',string(datetime('now','TimeZone','Asia/Shanghai', ...
    'Format','yyyy-MM-dd HH:mm:ss Z')),'matlab',version, ...
    'git_head_before_commit',strtrim(revision),'configuration',cfg);
fid = fopen(fullfile(cfg.output,"provenance.json"),'w');
assert(fid >= 0,'Cannot write provenance.');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(record,'PrettyPrint',true));
end
