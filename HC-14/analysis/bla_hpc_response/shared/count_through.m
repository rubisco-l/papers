function count = count_through(times, boundaries)
% For sorted event times, count events at or before each boundary.
if isempty(times)
    count = zeros(size(boundaries));
    return
end
[time, ~, index] = unique(times);
cumulative = [0; cumsum(accumarray(index, 1))];
count = reshape(cumulative(discretize(boundaries, [-Inf; time; Inf])), size(boundaries));
end
