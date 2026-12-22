function [data, inputs, lfp] = load_series_sessions(cfg)
% Load the common session clock, original event assignments, and annotated unit spikes.
manifest = readtable(cfg.manifest,'TextType','string','Delimiter',',');
if any(strlength(cfg.sessions)>0)
    assert(all(ismember(cfg.sessions,manifest.session)),'Unknown session');
    manifest = manifest(ismember(manifest.session,cfg.sessions),:);
end
assert(height(manifest)>0 && numel(unique(manifest.session))==height(manifest));
typeFile = fullfile(cfg.archive,'AllRats-FinalType.mat');
indexFile = fullfile(cfg.archive,'sessionindexing.mat');
types = load(typeFile,'finalType');
index = load(indexFile,'ratsessionindex','xmlpath');
matchedSource = fullfile(cfg.matched,'provenance.json');
baseline = jsondecode(fileread(matchedSource));
assert(strcmp(baseline.config.events,cfg.events),'Matched run uses different detections');
paths = regexprep(string(index.xmlpath),'[/\\]+$','');
inputs = {cfg.manifest;matchedSource;typeFile;indexFile};
data = struct([]);
lfp = table();
for j = 1:height(manifest)
    row = manifest(j,:);
    name = row.session;
    rat = row.rat;
    stem = fullfile(cfg.data,rat,name,name);
    xmlFile = stem+".xml";
    x = xmlread(xmlFile);
    a = x.getElementsByTagName('acquisitionSystem').item(0);
    spikeFs = number(a,'samplingRate');
    nch = number(a,'nChannels');
    fs = number(x.getElementsByTagName('fieldPotentials').item(0),'lfpSamplingRate');
    key = find(index.ratsessionindex(:,1)==str2double(extractAfter(rat,3)) & endsWith(paths,name));
    assert(isscalar(key),'Ambiguous archive session %s',name);
    target = index.ratsessionindex(key,:);
    cells = types.finalType(types.finalType(:,1)==target(1) & types.finalType(:,2)==target(2) & ...
        ismember(types.finalType(:,3),str2double(split(row.hpc_shanks,';'))) & ...
        ismember(types.finalType(:,5),[1 2]),:);
    assert(~isempty(cells),'No annotated HPC units in %s',name);
    [trains, spikeFiles] = load_bla_hpc_units(stem,cells,spikeFs);
    pooled = sort(vertcat(trains{:}));
    pyr = cells(:,5)==1;
    assert(any(pyr),'No pyramidal units in %s',name);
    pyrSpikes = sort(vertcat(trains{pyr}));
    det = fullfile(cfg.events,name);
    b = fullfile(det,'BLA_epoch_events.csv');
    h = fullfile(det,'HPC_epoch_events.csv');
    bp = fullfile(det,'BLA_parameters.json');
    hp = fullfile(det,'HPC_parameters.json');
    bc = fullfile(det,'BLA_channel_selection.csv');
    bmeta = jsondecode(fileread(bp));
    hmeta = jsondecode(fileread(hp));
    assert(fs==bmeta.sample_rate && fs==hmeta.sample_rate);
    source = fullfile(cfg.matched,'sessions',name);
    cl = fullfile(source,'clean_nrem.csv');
    pa = fullfile(source,'event_pairs.csv');
    pairs = readtable(pa);
    pairs = pairs(isfinite(pairs.pseudo_s),:);
    bla = sortrows(readtable(b),'peak_s');
    hpc = sortrows(readtable(h),'peak_s');
    % match_bla_events stores the nearest LFP sample, including fractional epoch offsets.
    anchor = round(bla.peak_s(pairs.bla_event_row)*fs)/fs;
    assert(all(abs(anchor-pairs.bla_s)<1e-8));
    cat = stem+".cat.evt";
    lfpFile = stem+".lfp";
    info = dir(lfpFile);
    assert(isscalar(info) && mod(info.bytes,2*nch)==0,'Invalid interleaved LFP');
    channels = readtable(bc);
    ref = channels.channel0(channels.shank==bmeta.channel_shank & ...
        channels.channel0~=bmeta.channel0 & logical(channels.quality_eligible));
    if isempty(ref)
        ref = NaN;
    else
        [~,i] = min(abs(ref-bmeta.channel0));
        ref = ref(i);
    end
    loaded = struct('name',name,'rat',rat,'stem',stem,'cat',cat,'lfp',lfpFile, ...
        'lfpSamples',info.bytes/(2*nch),'fs',fs,'nch',nch,'blaChannel',bmeta.channel0, ...
        'hpcChannel',hmeta.channel0,'blaRef',ref,'bla',bla,'hpc',hpc,'pairs',pairs, ...
        'clean',readtable(cl),'cells',cells,'trains',{trains},'pooled',pooled, ...
        'pyr',pyrSpikes,'pyrCount',nnz(pyr),'epochs',hmeta.intervals,'ix',j);
    if j == 1, data = loaded; else, data(j) = loaded; end
    inputs = [inputs;cellstr([xmlFile;b;h;bp;hp;bc;cl;pa;cat]);spikeFiles];
    lfp = [lfp;table(name,lfpFile,info.bytes,string(info.date), ...
        'VariableNames',{'session','path','bytes','mtime'})];
    fprintf('Loaded %s | %d units, %d pairs\n',name,size(cells,1),height(pairs));
end
end

function n = number(node,tag)
% Read a numeric acquisition field from XML.
n = str2double(char(node.getElementsByTagName(tag).item(0).getTextContent()));
assert(isfinite(n) && n>0);
end
