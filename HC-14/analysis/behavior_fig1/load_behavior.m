function data = load_behavior(root, session, cfg)
% Read Neuroscope files and reconstruct each running epoch on the event clock.
folder = fullfile(root, extractBefore(session, "-"), session);
base = fullfile(folder, session);
catFile = base + ".cat.evt";
puffFile = base + ".puf.evt";
xmlFile = base + ".xml";
assert(all(isfile([catFile puffFile xmlFile])), 'behavior:MissingInputs', ...
    'Missing .cat.evt, .puf.evt, or .xml for %s in %s.', session, folder);

xml = fileread(xmlFile);
rate = regexp(xml, '<video>\s*<samplingRate>([^<]+)</samplingRate>', 'tokens', 'once');
assert(~isempty(rate), 'No video sampling rate in %s.', xmlFile);
fs = str2double(rate{1});
assert(isfinite(fs) && fs > 0, 'Invalid video sampling rate in %s.', xmlFile);
[times, labels] = readEvents(catFile);
segments = regexp(cellstr(labels), '^(beginning|end) of (.+)$', 'tokens', 'once');
assert(all(~cellfun(@isempty, segments)) && mod(numel(times),2) == 0, ...
    'Unexpected .cat.evt format in %s.', catFile);
segments = vertcat(segments{:});
names = string(segments(1:2:end,2));
assert(all(strcmp(segments(1:2:end,1),'beginning')) && ...
    all(strcmp(segments(2:2:end,1),'end')) && ...
    all(names == string(segments(2:2:end,2))) && ...
    all(diff(times) >= 0), 'Inconsistent epoch boundaries in %s.', catFile);
starts = times(1:2:end);
ends = times(2:2:end);
phases = ["prerun" "run" "postrun"];
puffs = readEvents(puffFile);
files = [catFile; puffFile; xmlFile];
fullFile = base + ".whl";
if isfile(fullFile)
    full = readWhl(fullFile);
    files(end+1) = fullFile;
else
    full = [];
end

for k = 1:numel(phases)
    if session == cfg.epochOverride.session
        row = cfg.epochOverride.rows(k);
        if isnan(row), row = []; end
    else
        row = find(endsWith(names, "-" + phases(k)));
    end
    if isempty(row) && phases(k) == "prerun"
        epoch(k) = struct('name',phases(k),'start',NaN,'end',NaN, ... %#ok<AGROW>
            't',zeros(0,1),'observed',zeros(0,1),'x',zeros(0,1),'signed',zeros(0,1), ...
            'v',zeros(0,1),'puffs',zeros(0,1),'duration_error_s',NaN, ...
            'combined_offset_frames',NaN,'combined_matching_fraction',NaN);
        continue
    end
    assert(isscalar(row), 'behavior:MissingInputs', ...
        'Expected one explicitly labeled %s in %s.', phases(k), catFile);
    file = fullfile(folder, names(row) + ".whl");
    assert(isfile(file), 'behavior:MissingInputs', 'Missing position file %s.', file);
    raw = readWhl(file);
    files(end+1) = file;
    frames = size(raw,1);
    durationError = frames/fs - (ends(row)-starts(row));
    assert(abs(durationError) < 2/fs, 'Tracking/event duration disagreement in %s.', file);

    nominal = round(starts(row)*fs)+1;
    offsets = NaN;
    agreement = NaN;
    if ~isempty(full)
        [offsets, agreement] = matchTracking(full,raw,nominal);
    end
    t = starts(row) + (0:frames-1)'/fs;
    xLed = raw(:,1:2:end);
    yLed = raw(:,2:2:end);
    valid = xLed >= 0 & yLed >= 0;
    xLed(~valid) = NaN;
    observed = mean(xLed,2,'omitnan') * cfg.cmPerPixel;
    x = observed;
    gaps = logicalIntervals(~isfinite(x));
    for j = 1:size(gaps,1)
        a = gaps(j,1)-1;
        b = gaps(j,2)+1;
        if a >= 1 && b <= frames && (b-a-1)/fs <= cfg.maxInterpS
            x(a:b) = interp1([a b],x([a b]),a:b);
        end
    end
    signed = nan(size(x));
    blocks = logicalIntervals(isfinite(x));
    for j = 1:size(blocks,1)
        ids = blocks(j,1):blocks(j,2);
        if numel(ids) >= 2
            x(ids) = movmedian(x(ids),cfg.positionMedianFrames);
            signed(ids) = gaussianVelocity(x(ids),fs,cfg.speedSigmaFrames);
        end
    end
    epoch(k) = struct('name',phases(k),'start',starts(row),'end',ends(row), ... %#ok<AGROW>
        't',t,'observed',observed,'x',x,'signed',signed,'v',abs(signed), ...
        'puffs',puffs(puffs >= starts(row) & puffs < ends(row)), ...
        'duration_error_s',durationError,'combined_offset_frames',offsets, ...
        'combined_matching_fraction',agreement);
end

q = quantile(vertcat(epoch.x),[0.01 0.99]);
limits = mean(q) + [-1 1]*cfg.lapSpanCm/2;
assert(diff(q) > cfg.lapSpanCm, 'Observed track span too short for %s.', session);

rewardTime = [];
rewardSide = [];
for side = [-1 1]
    if side == -1, file = base + ".lrw.evt"; else, file = base + ".rrw.evt"; end
    if isfile(file)
        a = readEvents(file);
        rewardTime = [rewardTime; a]; %#ok<AGROW>
        rewardSide = [rewardSide; repmat(side,numel(a),1)]; %#ok<AGROW>
        files(end+1) = file; %#ok<AGROW>
    end
end
authorFile = fullfile(folder,"airpuff.mat");
author = [];
if isfile(authorFile)
    source = load(authorFile,"airpuff");
    if isfield(source,"airpuff")
        a = source.airpuff;
        assert(isscalar(a.loc) && isfinite(a.loc) && ismember(string(a.dir),["LtoR" "RtoL"]));
        author = [a.loc*cfg.cmPerPixel, 2*strcmp(a.dir,'LtoR')-1];
        files(end+1) = authorFile;
    end
end
data = struct('session',session,'fs',fs,'epoch',epoch,'limits',limits,'ends',q, ...
    'allPuffs',puffs,'files',files,'rewardTime',rewardTime,'rewardSide',rewardSide, ...
    'authorPuff',author);
end

function [time, label] = readEvents(file)
fid = fopen(file,'r');
assert(fid >= 0, 'Cannot read %s.', file);
cleanup = onCleanup(@() fclose(fid));
a = textscan(fid,'%f%[^\n]','Delimiter','','Whitespace',' \t\r','EndOfLine','\n');
time = a{1}/1000;
label = strtrim(string(a{2}));
assert(all(isfinite(time)) && all(diff(time) >= 0), 'Invalid event times in %s.', file);
end

function data = readWhl(file)
fid = fopen(file,'r');
assert(fid >= 0, 'Cannot read %s.', file);
head = fgetl(fid);
fclose(fid);
delimiter = char(9);
if contains(head,','), delimiter = ','; end
if ~contains(head,delimiter), delimiter = ' '; end
data = readmatrix(file,'FileType','text','Delimiter',delimiter);
assert(size(data,2) == 4 || size(data,2) == 2, 'Invalid WHL LED columns in %s.', file);
end

function [offset, fraction] = matchTracking(full,part,nominal)
n = size(part,1);
probe = unique(round(linspace(1,n,min(n,1000))));
offset = NaN;
fraction = NaN;
best = -Inf;
for shift = [0 -1 1 -2 2 -3 3]
    start = nominal + shift;
    if start < 1 || start+n-1 > size(full,1), continue, end
    hit = mean(all(full(start+probe-1,:) == part(probe,:),2));
    if hit > best
        best = hit;
        offset = shift;
    end
end
if isfinite(offset)
    idx = nominal + offset + (0:n-1);
    fraction = mean(all(full(idx,:) == part,2));
end
end

function v = gaussianVelocity(x,fs,sigma)
% Same Gaussian-then-difference convention as FMAToolbox LinearVelocity.
h = -ceil(4*sigma):ceil(4*sigma);
w = exp(-h.^2/(2*sigma^2));
w = w/sum(w);
smoothed = conv(x,w,'same')./conv(ones(size(x)),w,'same');
v = gradient(smoothed)*fs;
end
