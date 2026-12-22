function [frames, entered, crossed, incomplete] = zone_frames(epoch, indices, distal, direction, width, minFrames)
% First full passage through a window, from its approach edge to its distal edge.
frames = zeros(1,0);
incomplete = zeros(1,0);
z = direction*(epoch.x(indices)-distal);
entries = find(z(1:end-1) < -width & z(2:end) >= -width) + 1;
entered = ~isempty(entries);
crossed = false;
for a = entries(:)'
    departure = find(z(a:end) < -width | z(a:end) >= 0,1);
    if isempty(departure) || z(a+departure-1) < 0
        b = numel(indices);
        if ~isempty(departure), b = a+departure-2; end
        if isempty(incomplete), incomplete = indices(a:b); end
        continue
    end
    crossed = true;
    pick = indices(a:a+departure-2);
    if numel(pick) >= minFrames && all(isfinite(epoch.v(pick)))
        frames = pick;
        return
    end
end
end
