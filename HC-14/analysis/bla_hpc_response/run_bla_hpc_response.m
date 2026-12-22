function run_bla_hpc_response()
% Run matched BLA-triggered responses on selected sessions; save curves, figures and audit rows.
cfg = config_bla_hpc_response();
here = fileparts(mfilename('fullpath'));
shared = fullfile(cfg.root, 'analysis', 'ripple_detection');
addpath(shared, fullfile(here, 'shared'), fullfile(here, 'spike_peth'), ...
    fullfile(here, 'lfp_time_frequency'), fullfile(here, 'swr_ccg'));
mkdir(cfg.output);
diary(fullfile(cfg.output, 'run.log'));
logCleanup = onCleanup(@() diary('off'));
rng(cfg.seed, 'twister');
m = readtable(cfg.manifest, 'Delimiter', ',', 'TextType', 'string');
if any(strlength(cfg.sessions) > 0)
    assert(all(ismember(cfg.sessions, m.session)), 'Unknown requested session');
    m = m(ismember(m.session, cfg.sessions), :);
end
assert(height(m) > 0 && numel(unique(m.session)) == height(m));
typePath = fullfile(cfg.archive, 'AllRats-FinalType.mat');
indexPath = fullfile(cfg.archive, 'sessionindexing.mat');
types = load(typePath, 'finalType');
index = load(indexPath);
inputs = {cfg.manifest; typePath; indexPath};
for i = 1:height(m)
    [result, files] = session_response(m(i,:), types.finalType, index, cfg);
    if i == 1
        sessions = result;
    else
        sessions(i) = result;
    end
    inputs = [inputs; files];
    fprintf('%s: eligible/matched: %s / %s. Ambiguous: %d.\n', ...
        result.name, mat2str(result.eligible), mat2str(result.matched), result.ambiguous);
end
save_bla_hpc_results(sessions, cfg);
code = dir(fullfile(here, '**', '*.m'));
code = fullfile({code.folder}', {code.name}');
code = [code; {fullfile(shared,'merge_intervals_matlab.m'); ...
    fullfile(shared,'analysis_provenance.m'); fullfile(shared,'file_sha256.m')}];
notes = ['Pre/post NREM pooled after same clean NREM matching. LFP files are recorded ' ...
    'by path, size, mtime and channel in lfp_inputs.csv, with small inputs hashed. ' ...
    'Lags are differences of filtered negative trough times. Co-occurring controls ' ...
    'match the nearest HPC peak on a different SWR.'];
analysis_provenance(cfg.output, cfg, inputs, code, notes);
fprintf('Completed %d sessions.\n', numel(sessions));
end

function [result, inputs] = session_response(entry, types, index, cfg)
% Combine event inputs, state, LFP and classified spikes for a single session.
name = char(entry.session);
rat = char(entry.rat);
stem = fullfile(cfg.data, rat, name, name);
det = fullfile(cfg.events, name);
xml = [stem '.xml'];
state = char(entry.states_file);
if ~startsWith(state, filesep)
    state = fullfile(cfg.root, state);
end
files = @(region, suffix) fullfile(det, [region suffix]);
parameters = files('HPC', '_parameters.json');
blaParameters = files('BLA', '_parameters.json');
par = jsondecode(fileread(parameters));
bp = jsondecode(fileread(blaParameters));
assert(isequal(par.intervals, bp.intervals), 'Regional detection epochs differ');
doc = xmlread(xml);
acq = doc.getElementsByTagName('acquisitionSystem').item(0);
field = doc.getElementsByTagName('fieldPotentials').item(0);
nch = xml_number(acq, 'nChannels');
spikeFs = xml_number(acq, 'samplingRate');
fs = xml_number(field, 'lfpSamplingRate');
assert(fs == par.sample_rate && fs == bp.sample_rate && par.channel0 < nch);
s = readtable(state);
hm = files('HPC','_artifact_intervals.csv');
bm = files('BLA','_artifact_intervals.csv');
hmask = readtable(hm);
bmask = readtable(bm);
mask = merge_intervals_matlab([hmask.start_s hmask.stop_s; bmask.start_s bmask.stop_s]);
clean = clean_nrem(s, par.intervals, mask);
hFile = files('HPC','_epoch_events.csv');
bFile = files('BLA','_epoch_events.csv');
hpc = sortrows(readtable(hFile), 'peak_s');
bla = sortrows(readtable(bFile), 'peak_s');
assert(issorted(hpc.peak_s) && issorted(bla.peak_s));
inputs = {xml; state; parameters; blaParameters; hm; bm; hFile; bFile};
ratNumber = str2double(rat(4:end));
which = find(index.ratsessionindex(:,1) == ratNumber & ...
    endsWith(regexprep(string(index.xmlpath), '[/\\]+$', ''), name));
assert(isscalar(which), 'Ambiguous archive session %s', name);
sessionID = index.ratsessionindex(which,2);
shanks = str2double(split(string(entry.hpc_shanks), ';'));
cells = types(types(:,1) == ratNumber & types(:,2) == sessionID & ...
    ismember(types(:,3),shanks) & ismember(types(:,5),[1 2]), :);
assert(~isempty(cells), 'No classified hippocampal units in %s', name);
[times, channels, spikeFiles] = read_spikes(stem, cells, spikeFs);
inputs = [inputs; spikeFiles];
[events, good] = match_bla_events(bla, hpc, times{1}, clean, fs, cfg);
lfp = [stem '.lfp'];
info = dir(lfp);
assert(isscalar(info) && mod(info.bytes, 2*nch) == 0 && ...
    ceil(max(clean(:,2))*fs) <= info.bytes/(2*nch));

out = fullfile(cfg.output, 'sessions', name);
mkdir(out);
writetable(events, fullfile(out,'event_pairs.csv'));
writetable(good, fullfile(out,'clean_nrem.csv'));
edges = -cfg.window_s:cfg.bin_s:cfg.window_s;
time = -cfg.window_s:cfg.bin_s:cfg.window_s;
matched = isfinite(events.pseudo_s);
anchors = [events.bla_s(matched); events.pseudo_s(matched)];
groups = repmat(events.group(matched),2,1);
roles = [ones(nnz(matched),1); 2*ones(nnz(matched),1)];
spike = bla_hpc_spike_peth(times, channels, anchors, groups, roles, edges, cfg.bin_s);
ccg = bla_hpc_swr_ccg(hpc.peak_s, anchors, groups, roles, edges, cfg.bin_s);
[power, frequency] = bla_hpc_power(lfp, nch, par.channel0, fs, ...
    anchors, groups, roles, time, cfg);
eligible = accumarray(events.group(events.group > 0),1,[3 1])';
matchedCount = accumarray(events.group(matched),1,[3 1])';
preDifference = nan(1,3);
matchDistance = nan(1,3);
matchLagError = nan(1,3);
for g = 1:3
    select = matched & events.group == g;
    preDifference(g) = mean(events.pre_spikes(select)-events.pseudo_pre_spikes(select));
    matchDistance(g) = median(abs(events.bla_s(select)-events.pseudo_s(select)));
    if g > 1
        matchLagError(g) = median(abs(events.hpc_lag_s(select)-events.pseudo_hpc_lag_s(select)));
    end
end
result = struct('name', string(name), 'rat', string(rat), ...
    'eligible', eligible, 'matched', matchedCount, 'ambiguous', nnz(events.group == 0), ...
    'units', channels, 'preDifference', preDifference, 'matchDistance', matchDistance, ...
    'matchLagError', matchLagError, 'time', time, ...
    'binTime', (edges(1:end-1)+edges(2:end))/2, 'spike', spike, 'ccg', ccg, ...
    'power', power, 'frequency', frequency, 'lfp', string(lfp), 'lfpBytes', info.bytes, ...
    'lfpDate', string(info.date), 'channel0', par.channel0, 'lfpFs', fs, 'spikeFs', spikeFs);
end

function value = xml_number(node, tag)
% Extract a positive sampling rate or channel count from the indicated XML element.
value = str2double(char(node.getElementsByTagName(tag).item(0).getTextContent()));
assert(isfinite(value) && value > 0);
end

function out = clean_nrem(states, epochs, mask)
% Keep NREM within detection epochs and split at either region's artifact intervals.
s = merge_intervals_matlab([states.start_s(states.buz_state==3), ...
    states.end_s(states.buz_state==3)]);
out = zeros(0,2);
for e = 1:size(epochs,1)
    a = [max(s(:,1),epochs(e,1)), min(s(:,2),epochs(e,2))];
    a = a(a(:,2)>a(:,1),:);
    for i = 1:size(a,1)
        left = a(i,1);
        right = a(i,2);
        overlaps = mask(mask(:,2)>left & mask(:,1)<right,:);
        for j = 1:size(overlaps,1)
            if overlaps(j,1) > left
                out(end+1,:) = [left min(right,overlaps(j,1))];
            end
            left = max(left,overlaps(j,2));
        end
        if left < right
            out(end+1,:) = [left right];
        end
    end
end
assert(~isempty(out));
end

function [times, counts, files] = read_spikes(stem, cells, fs)
% Load authors' putative pyramidal/interneuron clusters and combine their spike times.
pyr = cell(0,1);
inter = cell(0,1);
files = cell(0,1);
for shank = unique(cells(:,3))'
    rf = sprintf('%s.res.%d',stem,shank);
    cf = sprintf('%s.clu.%d',stem,shank);
    t = readmatrix(rf,'FileType','text') / fs;
    rawLabels = readmatrix(cf,'FileType','text');
    label = rawLabels(2:end);
    assert(numel(t)==numel(label) && issorted(t));
    selected = cells(cells(:,3)==shank,:);
    pyr{end+1,1} = t(ismember(label, selected(selected(:,5)==1,4)));
    inter{end+1,1} = t(ismember(label, selected(selected(:,5)==2,4)));
    files = [files; {rf; cf}];
end
pyr = sort(vertcat(pyr{:}));
inter = sort(vertcat(inter{:}));
times = {sort([pyr; inter]), pyr, inter};
counts = [size(cells,1), nnz(cells(:,5)==1), nnz(cells(:,5)==2)];
end
