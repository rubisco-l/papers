function intervals = logicalIntervals(mask)
% Inclusive indices of contiguous true blocks in a frame-level mask.
edges = diff([false; mask(:); false]);
intervals = [find(edges == 1), find(edges == -1)-1];
end
