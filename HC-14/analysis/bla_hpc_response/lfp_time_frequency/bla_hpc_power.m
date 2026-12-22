function [power, frequency] = bla_hpc_power(file, nch, channel0, fs, anchors, groups, roles, time, cfg)
% Average peri-anchor one-sided LFP PSD for each group and role using two Hann windows.
% LFP is interleaved little-endian int16. Read contiguous spans of the selected channel once.
rad = round(fs * [cfg.low_tf_window_s cfg.high_tf_window_s] / 2);
nfft = [512 256];
allFreq = {(0:256)'*fs/512, (0:128)'*fs/256};
keep = {allFreq{1} >= 4 & allFreq{1} < 36, allFreq{2} >= 36 & allFreq{2} <= 250};
frequency = [allFreq{1}(keep{1}); allFreq{2}(keep{2})];
power = nan(numel(frequency), numel(time), 3, 2);
if isempty(anchors)
    return
end
offsets = round(time * fs);
margin = max(abs(offsets)) + max(rad);
[anchor, order] = sort(round(anchors * fs));
groups = groups(order);
roles = roles(order);
sums = zeros(size(power));
counts = accumarray([groups roles], 1, [3 2]);
fileID = fopen(file, 'r', 'ieee-le');
assert(fileID >= 0, 'Could not open %s', file);
closeFile = onCleanup(@() fclose(fileID));
cuts = [0; find(diff(anchor) > 2*margin + round(fs*.10)); numel(anchor)];
windows = cell(1,2);
bases = cell(1,2);
tapers = cell(1,2);
for j = 1:2
    windows{j} = single(.5 - .5*cos(2*pi*(0:2*rad(j))'/(2*rad(j))));
    bases{j} = ((-rad(j):rad(j))' + offsets);
    tapers{j} = 2/(fs*sum(windows{j}.^2));
end
for b = 1:numel(cuts)-1
    use = (cuts(b)+1):cuts(b+1);
    begin = anchor(use(1)) - margin;
    len = anchor(use(end)) + margin - begin + 1;
    assert(fseek(fileID, 2*(begin*nch + channel0), 'bof') == 0);
    % '1*' gives a skip after every individual channel sample.
    x = fread(fileID, len, '1*int16=>single', 2*(nch-1));
    assert(numel(x) == len, 'LFP read ended early');
    for i = use
        local = anchor(i) - begin + 1;
        row = 0;
        for j = 1:2
            samples = x(local + bases{j});
            z = fft((samples - mean(samples,1)) .* windows{j}, nfft(j), 1);
            spectralPower = abs(z(keep{j},:)).^2 * tapers{j};
            rows = row + (1:size(spectralPower,1));
            sums(rows,:,groups(i),roles(i)) = sums(rows,:,groups(i),roles(i)) + double(spectralPower);
            row = row + numel(rows);
        end
    end
end
for g = 1:3
    for r = 1:2
        if counts(g,r) > 0
            power(:,:,g,r) = sums(:,:,g,r) / counts(g,r);
        end
    end
end
end
