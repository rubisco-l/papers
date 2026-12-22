function counts = series_unit_bins(trains,bounds)
% Count all unit spike trains in half-open analysis bins, using the common endpoint convention.
counts = zeros(size(bounds,1),numel(trains));
for i = 1:numel(trains)
    counts(:,i) = diff(count_through(trains{i},bounds),1,2);
end
end
