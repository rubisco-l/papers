function spike = bla_hpc_spike_peth(times, units, anchors, groups, roles, edges, bin_s)
% Convert matched spike counts to Hz per unit: bin by cell class by group by role.
% The spike trains and unit counts are ordered as all, pyramidal and interneuron.
spike = nan(numel(edges)-1, 3, 3, 2);
for g = 1:3
    for r = 1:2
        at = anchors(groups == g & roles == r);
        if isempty(at)
            continue
        end
        query = at + edges;
        for c = 1:3
            if units(c) > 0
                spike(:,c,g,r) = mean(diff(count_through(times{c}, query),1,2),1)' / ...
                    (bin_s * units(c));
            end
        end
    end
end
end
