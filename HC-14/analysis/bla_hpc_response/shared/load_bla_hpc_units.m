function [times, files] = load_bla_hpc_units(stem, cells, fs)
% Read sorted spike trains for the given author unit rows, retaining their row order.
times = cell(height(cells),1);
files = cell(0,1);
for shank = unique(cells(:,3))'
    rf = sprintf('%s.res.%d', stem, shank);
    cf = sprintf('%s.clu.%d', stem, shank);
    t = readmatrix(rf, 'FileType','text') / fs;
    labels = readmatrix(cf, 'FileType','text');
    label = labels(2:end);
    assert(numel(t) == numel(label) && issorted(t), 'Invalid spike stream %s', rf);
    for c = find(cells(:,3) == shank)'
        times{c} = t(label == cells(c,4));
    end
    files = [files; {rf; cf}];
end
end
