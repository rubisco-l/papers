function flags=interval_overlap_flags(start,stop,bad)
% Strict half-open interval overlap; works with a union of merged masks.
flags=false(size(start));for i=1:size(bad,1),flags=flags|(start<bad(i,2)&stop>bad(i,1));end
end
