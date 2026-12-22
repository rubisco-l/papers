function [previous, following] = series_peak_lags(at, sorted)
% Return nonnegative time since the previous peak and strictly future lag.
at = at(:);
previous = inf(size(at));
following = previous;
if isempty(sorted), return; end
sorted = unique(sorted(:));
bin = discretize(at,[-Inf; sorted; Inf]);
prev = [-Inf; sorted];
next = [sorted; Inf];
previous = at-prev(bin);
following = next(bin)-at;
end
