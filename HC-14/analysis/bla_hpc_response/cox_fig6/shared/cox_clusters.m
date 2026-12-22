function [groups,labels] = cox_clusters(mask,extent)
% Return 8-connected suprathreshold clusters meeting both minimum axis spans.
[nr,nc] = size(mask);
ix = find(mask);
labels = zeros(nr,nc);
groups = {};
if isempty(ix), return; end
% The four forward offsets describe every undirected edge once.
[r,c] = ind2sub(size(mask),ix);
key = zeros(nr,nc);
key(ix) = 1:numel(ix);
a = [];
b = [];
for gap=[0 1;1 -1;1 0;1 1]'
    rc = r+gap(1);
    cc = c+gap(2);
    within = find(rc>=1 & rc<=nr & cc>=1 & cc<=nc);
    linked = key(sub2ind(size(mask),rc(within),cc(within)));
    a = [a;within(linked>0)];
    b = [b;linked(linked>0)];
end
component = conncomp(graph(a,b,[],numel(ix)))';
parts = accumarray(component,ix,[],@(v){v});
for j=1:numel(parts)
    p = parts{j};
    [x,y] = ind2sub(size(mask),p);
    if max(x)-min(x)+1>=extent(1) && max(y)-min(y)+1>=extent(2)
        groups{end+1} = p;
        labels(p) = numel(groups);
    end
end
end
