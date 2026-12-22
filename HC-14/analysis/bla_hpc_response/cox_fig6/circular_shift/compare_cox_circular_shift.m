function compare_cox_circular_shift()
% Pair circular-shift results with the original analysis, checking the real data.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here),here);
cfg = cox_shift_config();
allSessions = table();
allRats = table();
for method=1:numel(cfg.methods)
    out = fullfile(cfg.output,cfg.methods(method));
    reference = fullfile(cfg.shift_reference,cfg.methods(method));
    shifted = readtable(fullfile(out,'by_session.csv'),'TextType','string');
    original = readtable(fullfile(reference,'by_session.csv'),'TextType','string');
    key = {'method','session','rat','direction'};
    [found,order] = ismember(shifted(:,key),original(:,key));
    assert(all(found) && numel(unique(order))==height(shifted));
    original = original(order,:);
    assert(isequal(shifted.events,original.events) && ...
        all(abs(shifted.clean_min-original.clean_min)<1e-9));
    if method<3
        oldCount = original.threshold_points;
        newCount = shifted.threshold_points;
    else
        oldCount = original.reference_clusters;
        newCount = shifted.reference_clusters;
    end
    oldHit = oldCount>0;
    newHit = newCount>0;
    text = ["neither","lost","gained","retained"];
    status = reshape(text(1+oldHit+2*newHit),[],1);
    oldShared = nan(height(shifted),1);
    newShared = oldShared;
    sharedPixels = oldShared;
    realDifference = oldShared;
    for j=1:height(shifted)
        file = shifted.session(j)+"_"+shifted.direction(j)+".mat";
        a = load(fullfile(reference,file),'d');
        b = load(fullfile(out,file),'d');
        assert(isequal(a.d.axis,b.d.axis),'Analysis axes changed');
        delta = max(abs(a.d.real-b.d.real),[],'all');
        assert(delta<1e-8*max(1,max(abs(a.d.real),[],'all')),'Observed data changed for %s',file);
        realDifference(j) = delta;
        if method>=3
            assert(isequal(a.d.frequency_hz,b.d.frequency_hz));
            [oldShared(j),newShared(j),sharedPixels(j)] = map_overlap(a.d,b.d,cfg.tf_reference_z);
        end
    end
    comparisons = [shifted(:,[key {'events','clean_min'}]), table( ...
        original.surrogates,shifted.surrogates,oldCount,newCount,status, ...
        original.peak_stat,shifted.peak_stat,original.peak_time_s,shifted.peak_time_s, ...
        original.response_hz,shifted.response_hz,oldShared,newShared,sharedPixels,realDifference, ...
        'VariableNames',{'original_surrogates','shift_surrogates','original_count','shift_count','status', ...
        'original_peak_z','shift_peak_z','original_peak_s','shift_peak_s', ...
        'original_peak_hz','shift_peak_hz','original_clusters_with_overlap', ...
        'shift_clusters_with_overlap','shared_signed_pixels','max_abs_real_difference'})];
    rats = summarize_rats(comparisons);
    writetable(comparisons,fullfile(out,'comparison_by_session.csv'));
    writetable(rats,fullfile(out,'comparison_by_rat.csv'));
    allSessions = [allSessions;comparisons];
    allRats = [allRats;rats];
    fprintf('PASS paired Cox comparison %s: %d unchanged observed arrays\n',cfg.methods(method),height(shifted));
end
writetable(allSessions,fullfile(cfg.output,'comparison_by_session.csv'));
writetable(allRats,fullfile(cfg.output,'comparison_by_rat.csv'));
export_cox_clusters(cfg);
end

function [nOld,nNew,nPixels] = map_overlap(a,b,level)
% Count qualifying clusters and pixels that overlap with the same Z sign.
nOld = 0;
nNew = 0;
nPixels = 0;
for sign=[-1 1]
    old = a.clusters.indices(a.clusters.level==level & a.clusters.sign==sign);
    new = b.clusters.indices(b.clusters.level==level & b.clusters.sign==sign);
    if isempty(old) || isempty(new), continue; end
    oldMask = false(size(a.z));
    newMask = false(size(b.z));
    oldMask(vertcat(old{:})) = true;
    newMask(vertcat(new{:})) = true;
    nOld = nOld+nnz(cellfun(@(ix) any(newMask(ix)),old));
    nNew = nNew+nnz(cellfun(@(ix) any(oldMask(ix)),new));
    nPixels = nPixels+nnz(oldMask & newMask);
end
end

function rats = summarize_rats(pairs)
% Aggregate classification changes within rat and direction across sessions.
keys = unique(pairs(:,{'method','rat','direction'}),'stable');
rats = table();
for j=1:height(keys)
    k = keys(j,:);
    r = pairs(pairs.rat==k.rat & pairs.direction==k.direction,:);
    bothMap = r.status=="retained" & r.shared_signed_pixels>0;
    row = table(height(r),nnz(r.original_count>0),nnz(r.shift_count>0), ...
        nnz(r.status=="retained"),nnz(r.status=="lost"),nnz(r.status=="gained"),nnz(bothMap), ...
        'VariableNames',{'sessions','original_hits','shift_hits','retained','lost','gained','shared_cluster_sessions'});
    rats = [rats;[k row]];
end
end
