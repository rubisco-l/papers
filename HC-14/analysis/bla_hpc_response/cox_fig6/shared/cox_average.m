function m = cox_average(signal,w,lags)
% Return event-triggered means for real anchors followed by each surrogate set.
if isfield(w,'samples')
    assert(all(diff(lags)==1),'The native window kernel requires contiguous lags.');
    m = cox_average_windows_mex(signal,w.samples,lags(1),lags(end),maxNumCompThreads).';
    return
end
weights = w.weight;
m = zeros(size(weights,1),numel(lags),'like',double(signal(1)));
for start = 1:12:numel(lags)
    cols = start:min(start+11,numel(lags));
    m(:,cols) = weights * double(signal(w.centers+lags(cols)));
end
end
