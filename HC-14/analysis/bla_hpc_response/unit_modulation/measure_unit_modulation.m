function [units, response] = measure_unit_modulation(pairs, cells, spikes, window)
% Score the paired pre/post response per unit and return pooled per-event responses.
% The number of cells and matches are kept separate from independent animals.
n = height(pairs);
unitCount = size(cells,1);
actual = pairs.bla_s + [-window 0 window];
pseudo = pairs.pseudo_s + [-window 0 window];
counts = zeros(n,4,unitCount);
for c = 1:unitCount
    counts(:,:,c) = [diff(count_through(spikes{c},actual),1,2), ...
        diff(count_through(spikes{c},pseudo),1,2)];
end
change = (counts(:,2,:)-counts(:,1,:)-counts(:,4,:)+counts(:,3,:))/window;
response = mean(change,3);
units = table();
for g = 1:3
    ix = pairs.group == g;
    rates = reshape(mean(counts(ix,:,:),1),4,unitCount)' / window;
    delta = reshape(mean(change(ix,:,:),1),unitCount,1);
    units = [units; table(cells(:,3),cells(:,4),cells(:,5),repmat(g,unitCount,1), ...
        repmat(nnz(ix),unitCount,1),rates(:,1),rates(:,2),rates(:,3),rates(:,4),delta, ...
        'VariableNames',{'shank','cluster','cell_type','group','pairs','actual_pre_hz', ...
        'actual_post_hz','pseudo_pre_hz','pseudo_post_hz','post_minus_pre_hz'})];
end
end
