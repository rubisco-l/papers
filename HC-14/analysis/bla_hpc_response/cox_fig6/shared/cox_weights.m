function w = cox_weights(plan,c,stride)
% Compress draws into sparse repetition weights; preserve every draw after rounding.
persistent nativeFound
if isfield(plan,'shift_samples') || isfield(plan,'use_native')
    if isempty(nativeFound)
        rehash;
        nativeFound = exist('cox_average_windows_mex','file')==3;
        if nativeFound, fprintf('Using verified native window averaging for event anchors.\n'); end
    end
    if nativeFound
        % Bound working memory when mapping millions of native event indices.
        % Each repetition is sorted independently, exactly as in the dense path.
        if stride~=1
            start = [1;1+cumsum(ceil(c.count(1:end-1)/stride))];
            lookup = zeros(sum(c.count),1,'uint32');
            for j=1:numel(c.count)
                offset = (0:c.count(j)-1)';
                lookup(c.pos(j)+offset) = uint32(start(j)+round(offset/stride));
            end
        end
        [n,reps] = size(plan.surrogate);
        w.samples = zeros(n,reps+1,'uint32');
        for first=0:256:reps
            cols = first:min(first+255,reps);
            if first==0
                x = [plan.actual plan.surrogate(:,cols(2:end))];
            else
                x = plan.surrogate(:,cols);
            end
            if stride~=1, x = reshape(lookup(x),size(x)); end
            w.samples(:,cols+1) = sort(uint32(x),1);
        end
        return
    end
end
samples = double([plan.actual plan.surrogate]);
if stride~=1
    trial = discretize(samples,[c.pos;Inf]);
    start = [1; 1+cumsum(ceil(c.count(1:end-1)/stride))];
    samples = start(trial)+round((samples-c.pos(trial))/stride);
end
[w.centers,~,row] = unique(samples(:));
[n,reps] = size(samples);
columns = repelem((1:reps)',n,1);
w.weight = sparse(columns,row,1/n,reps,numel(w.centers));
end
