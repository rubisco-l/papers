function [rows,detail,files] = assembly_analysis(s,cfg)
% Fit behavior coactivity templates and score matched BLA-event sleep windows.
[b,files,reason] = series_behavior_bins(s,cfg,cfg.assembly_bin_s);
nUnits = 0; nModes = 0; nRun = 0; matched = 0;
primary = NaN; co = NaN; nCo = 0; adjusted = NaN;
eventRows = table('Size',[0 4],'VariableTypes',{'double','double','double','double'}, ...
    'VariableNames',{'event_id','group','assembly_difference','spike_difference'});
weights = table('Size',[0 4],'VariableTypes',repmat({'double'},1,4), ...
    'VariableNames',{'mode','shank','cluster','weight'});
if reason==""
    nRun = numel(b.t);
    candidate = logical(mod(floor((b.t-b.run_start)/20),3)~=1);
    sleepCounts = sum(series_unit_bins(s.trains,[s.clean.start_s s.clean.stop_s]),1);
    use = sum(b.counts(candidate,:),1)>=20 & sleepCounts>=30;
    nUnits = nnz(use);
    reason = "insufficient_behavior_sleep_units_or_bins";
    if nUnits>=cfg.minimum_template_units && min(nnz(candidate),nnz(~candidate))>=300
        x = b.counts(:,use);
        center = mean(x(candidate,:),1);
        scale = std(x(candidate,:),0,1);
        z = (x-center)./scale;
        [proj,eigenvalue] = eig((z(candidate,:)'*z(candidate,:))/nnz(candidate),'vector');
        selected = eigenvalue>(1+sqrt(nUnits/nnz(candidate)))^2;
        projected = proj(:,selected);
        holdout = expression(z(~candidate,:),projected);
        keep = mean(holdout,1)>0 & std(holdout,0,1)>1e-6;
        projected = projected(:,keep);
        nModes = size(projected,2);
        reason = "no_positive_held_out_assembly";
        if nModes>0
            normal = std(holdout(:,keep),0,1);
            p = s.pairs;
            n = height(p);
            widths = [-2 -1 0 1 2]*cfg.assembly_bin_s;
            q = [p.bla_s;p.pseudo_s]+widths;
            left = q(:,1:end-1); right = q(:,2:end);
            counts = series_unit_bins(s.trains(use),[left(:) right(:)]);
            score = expression((counts-center)./scale,projected)./normal;
            score = reshape(mean(score,2),2*n,4);
            d = mean(score(:,3:4),2)-mean(score(:,1:2),2);
            contrast = d(1:n)-d(n+1:end);
            spikeCount = reshape(sum(counts,2),2*n,4);
            sp = sum(spikeCount(:,3:end),2)-sum(spikeCount(:,1:2),2);
            iso = p.group==1;
            matched = nnz(iso); nCo = nnz(~iso);
            primary = mean(contrast(iso));
            co = mean(contrast(~iso));
            spikeDifference = sp(1:n)-sp(n+1:end);
            if matched>=30 && std(spikeDifference(iso))>0
                beta = [ones(matched,1) spikeDifference(iso)] \ contrast(iso);
                adjusted = beta(1);
            end
            eventRows = table(p.bla_event_row,p.group,contrast,spikeDifference, ...
                'VariableNames',eventRows.Properties.VariableNames);
            chosen = s.cells(use,:);
            modeId = repmat(1:nModes,nUnits,1);
            weights = table(modeId(:),repmat(double(chosen(:,3)),nModes,1), ...
                repmat(double(chosen(:,4)),nModes,1),projected(:), ...
                'VariableNames',weights.Properties.VariableNames);
            reason = ""; if ~any(iso), reason="no_isolated_pairs"; end
        end
    end
end
coReason = reason; if ~isfinite(co) && coReason=="", coReason="no_cooccurring_pairs"; end
adjustReason = reason;
if ~isfinite(adjusted) && adjustReason=="", adjustReason="insufficient_spike_difference_variation"; end
rows = [series_metric("assembly_change",primary,matched,"held-out SD",reason); ...
    series_metric("assembly_at_zero_spike_difference",adjusted,matched,"held-out SD",adjustReason); ...
    series_metric("co_assembly_change",co,nCo,"held-out SD",coReason)];
detail = struct('screening',table(nUnits,nModes,nRun,string(reason), ...
    'VariableNames',{'eligible_units','retained_modes','running_bins','reason'}), ...
    'assembly_pairs',eventRows,'template_weights',weights);
end

function scores = expression(z,w)
% Project standardized activity on off-diagonal outer products to exclude self-spikes.
scores = (z*w).^2-z.^2*(w.^2);
end
