function profile = position_profiles(data,laps,current,cfg)
% Bin frame-level speeds from complete traversals along the air-puff-aligned track.
profile = table('Size',[0 6], ...
    'VariableTypes',{'string','string','string','double','double','double'}, ...
    'VariableNames',{'session','epoch','direction','position_cm','speed_cm_s','frames'});
if ~current.valid, return, end
edges = (-1:0.025:1)*cfg.lapSpanCm;
centers = (edges(1:end-1)+edges(2:end))'/2;
n = numel(centers);
for e = data.epoch
    at = laps.epoch == e.name & laps.outcome == "complete";
    if ~any(at), continue, end
    for isRisk = [true false]
        name = "reverse";
        if isRisk, name = "puff"; end
        selected = laps(at & laps.is_puff_direction == isRisk,:);
        frames = false(size(e.t));
        for j = 1:height(selected)
            frames(selected.start_frame(j):selected.end_frame(j)) = true;
        end
        x = e.x(frames);
        v = e.v(frames);
        ids = discretize(current.direction*(x-current.x),edges);
        keep = isfinite(ids) & isfinite(v);
        speed = accumarray(ids(keep),v(keep),[n 1],@mean,NaN);
        samples = accumarray(ids(keep),ones(nnz(keep),1),[n 1]);
        profile = [profile; table(repmat(data.session,n,1),repmat(e.name,n,1), ...
            repmat(name,n,1),centers,speed,samples,'VariableNames',profile.Properties.VariableNames)]; %#ok<AGROW>
    end
end
end
