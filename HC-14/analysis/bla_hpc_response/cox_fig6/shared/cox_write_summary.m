function cox_write_summary(t,out)
% Write identical session and equal-session-weight animal summary tables.
writetable(t,fullfile(out,'by_session.csv'));
keys = unique(t(:,{'method','rat','direction'}),'stable');
animals = table();
for k=1:height(keys)
    row = keys(k,:);
    g = t(t.method==row.method & t.rat==row.rat & t.direction==row.direction,:);
    ok = isfinite(g.peak_stat);
    isMap = row.method>=3;
    if isMap
        hits = g.reference_clusters>0 & ok;
    else
        hits = g.threshold_points>0 & ok;
    end
    ids = "";
    if any(hits), ids = strjoin(g.session(hits),";"); end
    tail = table(height(g),nnz(ok),sum(g.events,'omitnan'),sum(g.blocks,'omitnan'), ...
        sum(g.clean_min,'omitnan'),median(g.effect,'omitnan'),median(g.peak_stat,'omitnan'), ...
        nnz(hits),ids, ...
        'VariableNames',{'sessions','usable_sessions','events','blocks','clean_min', ...
        'median_session_peak_effect','median_session_peak_stat','sessions_meeting_criterion','session_ids'});
    animals = [animals;[row tail]];
end
writetable(animals,fullfile(out,'by_rat.csv'));
end
