function [rows,detail,files] = replay_analysis(s,cfg)
% Screen a behavioral place decoder and compare matched near-BLA vs isolated HPC SWR replay.
[b,files,reason] = series_behavior_bins(s,cfg,cfg.behavior_bin_s);
nUse = 0; nRun = 0; nTest = 0; errorCm = NaN; naiveCm = NaN;
nSamples = 0; delta = NaN; scoreDelta = NaN; puffDelta = NaN; direction = NaN;
eventRows = table('Size',[0 18], 'VariableTypes',repmat({'double'},1,18), ...
    'VariableNames',{'actual_hpc_row','pseudo_hpc_row','actual_score','pseudo_score', ...
    'actual_p','pseudo_p','actual_puff','pseudo_puff','actual_units','pseudo_units', ...
    'actual_start_cm','actual_stop_cm','actual_min_cm','actual_max_cm', ...
    'pseudo_start_cm','pseudo_stop_cm','pseudo_min_cm','pseudo_max_cm'});
if reason==""
    nRun = numel(b.t);
    cells = s.cells(:,5)'==1 & sum(b.counts,1)>=30;
    nUse = nnz(cells);
    reason = "insufficient_behavior_units_or_bins";
    lim = b.track(1):cfg.replay_bin_cm:b.track(2);
    centers = (lim(1:end-1)+lim(2:end))/2;
    loc = discretize(b.x,lim);
    selected = isfinite(loc);
    fold = mod(floor((b.t-b.run_start)/30),5)+1;
    if nUse>=cfg.minimum_template_units && nnz(selected)>=500
        count = b.counts(:,cells);
        absError = nan(size(loc));
        absNaive = absError;
        for k = 1:5
            train = selected & fold~=k;
            test = selected & fold==k;
            if nnz(train)<200 || nnz(test)<30, continue; end
            rate = tuning(count(train,:),loc(train),numel(centers),cfg.behavior_bin_s);
            posterior = decode(count(test,:),rate,cfg.behavior_bin_s);
            [~,best] = max(posterior,[],2);
            absError(test) = abs(centers(best)'-b.x(test));
            absNaive(test) = abs(median(b.x(train))-b.x(test));
        end
        errorCm = median(absError,'omitnan');
        naiveCm = median(absNaive,'omitnan');
        nTest = nnz(isfinite(absError));
        reason = "behavior_decoder_failed_held_out_qc";
        if nTest>=300 && errorCm<=cfg.replay_max_behavior_error_cm && errorCm<naiveCm
            rate = tuning(count(selected,:),loc(selected),numel(centers),cfg.behavior_bin_s);
            p = s.pairs(ismember(s.pairs.group,[2 3]),:);
            eventIDs = unique([p.hpc_event_row;p.pseudo_hpc_event_row]);
            [~,i1] = ismember(p.hpc_event_row,eventIDs);
            [~,i0] = ismember(p.pseudo_hpc_event_row,eventIDs);
            [z,q,hits,active,position] = score_events(s.hpc(eventIDs,:),s.trains(cells),rate,centers,b.puff,cfg);
            keep = isfinite(q(i1)) & isfinite(q(i0));
            i1 = i1(keep); i0 = i0(keep); p = p(keep,:);
            [~,uniquePair] = unique([p.hpc_event_row p.pseudo_hpc_event_row],'rows','stable');
            p = p(uniquePair,:); i1 = i1(uniquePair); i0 = i0(uniquePair);
            nSamples = height(p);
            reason = "too_few_decodable_matched_swrs";
            if height(p)>=5
                replay1 = q(i1)<.05; replay0 = q(i0)<.05;
                delta = mean(double(replay1)-double(replay0));
                scoreDelta = mean(abs(z(i1))-abs(z(i0)));
                direction = mean(replay1.*sign(z(i1))-replay0.*sign(z(i0)));
                if isfinite(b.puff), puffDelta = mean(replay1.*hits(i1)-replay0.*hits(i0)); end
                reason = "";
            end
            values = [p.hpc_event_row,p.pseudo_hpc_event_row,z(i1),z(i0), ...
                q(i1),q(i0),hits(i1),hits(i0),active(i1),active(i0),position(i1,:),position(i0,:)];
            eventRows = array2table(values,'VariableNames',eventRows.Properties.VariableNames);
        end
    end
end
puffReason = reason;
if ~isfinite(puffDelta) && puffReason=="", puffReason="unverified_air_puff_position"; end
rows = [series_metric("replay_fraction_change",delta,nSamples,"probability difference",reason); ...
    series_metric("replay_abs_score_change",scoreDelta,nSamples,"absolute score difference",reason); ...
    series_metric("replay_direction_balance",direction,nSamples,"probability difference",reason); ...
    series_metric("decoded_puff_crossing_change",puffDelta,nSamples,"probability difference",puffReason)];
detail = struct('screening',table(nUse,nRun,nTest,errorCm,naiveCm,string(reason), ...
    'VariableNames',{'eligible_units','running_bins','heldout_bins','error_cm','naive_error_cm','reason'}), ...
    'replay_pairs',eventRows);
end

function rate = tuning(spikes, bin, k, width)
% Estimate smoothed occupancy-normalized rates from training bins.
occupancy = accumarray(bin,1,[k 1])*width;
rate = zeros(k,size(spikes,2));
for j = 1:size(spikes,2)
    n = accumarray(bin,spikes(:,j),[k 1]);
    rate(:,j) = (movsum(n,3)+.05)./(movsum(occupancy,3)+.1);
end
end

function posterior = decode(spikes,rate,width)
% Independent Poisson position likelihood with a uniform position prior.
ll = spikes*log(max(rate,1e-4))'-width*sum(rate,2)';
p = exp(ll-max(ll,[],2));
posterior = p./sum(p,2);
end

function [score,p,hits,active,location] = score_events(events,trains,rate,positions,zone,cfg)
% Test sequence correlation by permuting time bins within each eligible SWR.
n = height(events);
score = nan(n,1); p = score; hits = score; active = zeros(n,1);
location = nan(n,4);
dt = cfg.replay_bin_s;
nb = floor((events.stop_s-events.start_s)/dt+1e-8);
pairs = cell(n,1);
for j = find(nb>=cfg.replay_min_bins)'
    edges = events.start_s(j)+(0:nb(j))'*dt;
    pairs{j} = [edges(1:end-1) edges(2:end)];
end
bounds = vertcat(pairs{:});
if isempty(bounds), return; end
spikes = series_unit_bins(trains,bounds);
last = 0;
for j = find(nb>=cfg.replay_min_bins)'
    at = last+(1:nb(j));
    last = last+nb(j);
    active(j) = nnz(sum(spikes(at,:),1));
    if active(j)<cfg.replay_min_active_units, continue; end
    post = decode(spikes(at,:),rate,dt);
    ex = post*positions(:);
    variance = sum(post*(positions(:).^2))-numel(ex)*mean(ex)^2;
    time = (1:numel(ex))'-mean(1:numel(ex));
    norm = sqrt(sum(time.^2)*variance);
    if ~isfinite(norm) || norm<=0, continue; end
    score(j) = (time'*ex)/norm;
    location(j,:) = [ex(1) ex(end) min(ex) max(ex)];
    nExtreme = 0;
    for k = 1:cfg.replay_shuffles
        nExtreme = nExtreme + (abs(time'*ex(randperm(numel(ex)))/norm)>=abs(score(j))-1e-12);
    end
    p(j) = (1+nExtreme)/(1+cfg.replay_shuffles);
    if isfinite(zone), hits(j) = min(ex)<=zone && max(ex)>=zone; end
end
end
