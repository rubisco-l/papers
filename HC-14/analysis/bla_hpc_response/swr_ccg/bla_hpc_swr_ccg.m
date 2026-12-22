function ccg = bla_hpc_swr_ccg(swr, anchors, groups, roles, edges, bin_s)
% Count SWR peaks around matched anchors; return events per second by bin, group and role.
ccg = nan(numel(edges)-1, 3, 2);
for g = 1:3
    for r = 1:2
        at = anchors(groups == g & roles == r);
        if isempty(at)
            continue
        end
        query = at + edges;
        ccg(:,g,r) = mean(diff(count_through(swr, query),1,2),1)' / bin_s;
    end
end
end
