function meta = unified_session_inputs(dataRoot, record)
% Read one manifest record and its XML/event files into shared detector inputs.
stem = fullfile(dataRoot,char(record.rat),char(record.session),char(record.session));
doc = xmlread([stem '.xml']);
acq = doc.getElementsByTagName('acquisitionSystem').item(0);
fp = doc.getElementsByTagName('fieldPotentials').item(0);
nch = str2double(char(acq.getElementsByTagName('nChannels').item(0).getTextContent));
fs = str2double(char(fp.getElementsByTagName('lfpSamplingRate').item(0).getTextContent));
assert(isfinite(nch)&&nch>=2&&nch==fix(nch));
assert(fs==1250,'Channel scoring is calibrated for 1250 Hz: %s',stem);
lfp = dir([stem '.lfp']);
assert(isscalar(lfp)&&lfp.bytes>0&&mod(lfp.bytes,2*nch)==0,'Invalid LFP length: %s',stem);
meta = struct('stem',stem,'fs',fs,'nch',nch,'sampleCount',lfp.bytes/(2*nch));
fid = fopen([stem '.cat.evt'],'r');
assert(fid>=0,'Missing recording intervals: %s',stem);
closeFile = onCleanup(@()fclose(fid));
v = textscan(fid,'%f %s %s %s');
times = v{1}/1000;
assert(~isempty(times)&&mod(numel(times),2)==0&&issorted(times));
start = 1:2:numel(times);
assert(all(strcmpi(v{2}(start),'beginning'))&&all(strcmpi(v{2}(start+1),'end')) ...
    &&all(strcmpi(v{4}(start),v{4}(start+1))),'Unpaired recording intervals: %s',stem);
start = start(endsWith(lower(string(v{4}(start))),'sleep'));
meta.epochs = [times(start),times(start+1)];
assert(~isempty(meta.epochs)&&all(diff(meta.epochs,1,2)>0)&&min(meta.epochs(:,1))>=0 ...
    &&all(round(meta.epochs(:,1)*fs)+round(diff(meta.epochs,1,2)*fs)<=meta.sampleCount), ...
    'Sleep intervals exceed LFP bounds: %s',stem);

meta.regions = {'HPC'};
meta.shanks = {parse_shanks(record.hpc_shanks)};
if ~strcmp(record.bla_shanks,'unavailable')
    meta.regions{2} = 'BLA';
    meta.shanks{2} = parse_shanks(record.bla_shanks);
    assert(isempty(intersect(meta.shanks{:})),'HPC/BLA shanks overlap: %s',stem);
end
groups = doc.getElementsByTagName('anatomicalDescription').item(0).getElementsByTagName('channelGroups').item(0).getElementsByTagName('group');
for region = 1:numel(meta.regions)
    channels = []; shanks = [];
    for shank = meta.shanks{region}
        assert(shank<=groups.getLength,'Shank outside XML groups: %s',stem);
        nodes = groups.item(shank-1).getElementsByTagName('channel');
        for i = 0:nodes.getLength-1
            node = nodes.item(i);
            if strcmp(char(node.getAttribute('skip')),'1'), continue; end
            channel = str2double(char(node.getTextContent));
            assert(isfinite(channel)&&channel>=0&&channel<nch&&channel==fix(channel));
            channels(end+1) = channel; %#ok<AGROW>
            shanks(end+1) = shank; %#ok<AGROW>
        end
    end
    assert(numel(channels)>=2&&numel(unique(channels))==numel(channels),'Invalid region contacts: %s',stem);
    meta.channels{region} = channels;
    meta.contactShanks{region} = shanks;
end
end

function shanks = parse_shanks(value)
% Convert one semicolon-delimited manifest field to ordered XML group indices.
shanks = str2double(split(string(value),';'))';
assert(all(isfinite(shanks)&shanks>=1&shanks==fix(shanks))&&numel(unique(shanks))==numel(shanks), ...
    'Invalid configured shanks');
end
