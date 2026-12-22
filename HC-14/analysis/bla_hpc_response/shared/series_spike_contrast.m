function d = series_spike_contrast(spikes, units, observed, control, width)
% Compute per-pair (observed post minus pre) minus (control post minus pre), in Hz/unit.
edges = [-width 0 width];
a = diff(count_through(spikes,observed(:)+edges),1,2);
b = diff(count_through(spikes,control(:)+edges),1,2);
d = (a(:,2)-a(:,1)-b(:,2)+b(:,1)) / (width*units);
end
