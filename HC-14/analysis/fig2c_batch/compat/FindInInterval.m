function indices = FindInInterval(values,interval,from)
%FINDININTERVAL MATLAB compatibility replacement for FMAToolbox MEX helper.
% Returns first/last indices with interval(1) <= values <= interval(2).
values = values(:);
if nargin < 3 || isempty(from), from = 1; end
from = max(1,min(numel(values),round(from)));
lo = lowerBound(values,interval(1),from);
hi = upperBound(values,interval(2),lo)-1;
if lo>numel(values) || hi<lo
    if lo > numel(values), indices = []; else, indices = [lo, lo-1]; end
else
    indices = [lo hi];
end
end

function i = lowerBound(x,target,left)
right = numel(x)+1;
while left < right
    mid = floor((left+right)/2);
    if mid<=numel(x) && x(mid)<target
        left=mid+1;
    else
        right=mid;
    end
end
i=left;
end

function i = upperBound(x,target,left)
right = numel(x)+1;
while left < right
    mid = floor((left+right)/2);
    if mid<=numel(x) && x(mid)<=target
        left=mid+1;
    else
        right=mid;
    end
end
i=left;
end
