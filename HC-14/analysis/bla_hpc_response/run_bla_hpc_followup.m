function run_bla_hpc_followup()
% Run follow-up unit, spike GLM and BLA event-feature analyses on the saved cohort.
cfg = config_bla_hpc_followup();
here = fileparts(mfilename('fullpath'));
ripple = fullfile(cfg.root,'analysis','ripple_detection');
addpath(ripple,fullfile(here,'shared'),fullfile(here,'unit_modulation'), ...
    fullfile(here,'spike_glm'),fullfile(here,'bla_event_features'));
source = fullfile(cfg.matched,'provenance.json');
sourceConfig = jsondecode(fileread(source));
assert(strcmp(sourceConfig.config.events,cfg.events),'Matched run uses different detections');
m = readtable(cfg.manifest,'Delimiter',',','TextType','string');
if any(strlength(cfg.sessions)>0)
    assert(all(ismember(cfg.sessions,m.session)),'Unknown requested session');
    m = m(ismember(m.session,cfg.sessions),:);
end
assert(height(m)>0 && numel(unique(m.session))==height(m),'Invalid session manifest');
typeFile = fullfile(cfg.archive,'AllRats-FinalType.mat');
indexFile = fullfile(cfg.archive,'sessionindexing.mat');
types = load(typeFile,'finalType');
index = load(indexFile,'ratsessionindex','xmlpath');
spectra = readtable(cfg.spectrum,'TextType','string');
spectra = spectra(spectra.region=="BLA",:);
inputs = {cfg.manifest;source;typeFile;indexFile;cfg.spectrum};
mkdir(cfg.output);
diary(fullfile(cfg.output,'run.log'));
logCleanup = onCleanup(@() diary('off'));
units = table();
folds = table();
kernels = table();
events = table();
features = table();
for i = 1:height(m)
    row = m(i,:);
    name = row.session;
    rat = row.rat;
    stem = fullfile(cfg.data,rat,name,name);
    xmlFile = stem + ".xml";
    doc = xmlread(xmlFile);
    acq = doc.getElementsByTagName('acquisitionSystem').item(0);
    spikeFs = str2double(char(acq.getElementsByTagName('samplingRate').item(0).getTextContent()));
    assert(isfinite(spikeFs) && spikeFs>0);
    ratNumber = str2double(extractAfter(rat,3));
    key = find(index.ratsessionindex(:,1)==ratNumber & ...
        endsWith(regexprep(string(index.xmlpath),'[/\\]+$',''),name));
    assert(isscalar(key),'Ambiguous author session: %s',name);
    sID = index.ratsessionindex(key,2);
    current = types.finalType(types.finalType(:,1)==ratNumber & ...
        types.finalType(:,2)==sID & ismember(types.finalType(:,5),[1 2]),:);
    hCells = current(ismember(current(:,3),str2double(split(row.hpc_shanks,';'))),:);
    bCells = current(ismember(current(:,3),str2double(split(row.bla_shanks,';'))),:);
    assert(~isempty(hCells),'No classified HPC units: %s',name);
    [hSpikes,hFiles] = load_bla_hpc_units(stem,hCells,spikeFs);
    [bSpikes,bFiles] = load_bla_hpc_units(stem,bCells,spikeFs);
    pooled = sort(vertcat(hSpikes{:}));
    auditDir = fullfile(cfg.matched,'sessions',name);
    pairFile = fullfile(auditDir,'event_pairs.csv');
    cleanFile = fullfile(auditDir,'clean_nrem.csv');
    pairs = readtable(pairFile);
    pairs = pairs(isfinite(pairs.pseudo_s),:);
    clean = readtable(cleanFile);
    eventDir = fullfile(cfg.events,name);
    bFile = fullfile(eventDir,'BLA_epoch_events.csv');
    hFile = fullfile(eventDir,'HPC_epoch_events.csv');
    hParam = fullfile(eventDir,'HPC_parameters.json');
    bla = sortrows(readtable(bFile),'peak_s');
    hpc = sortrows(readtable(hFile),'peak_s');
    meta = jsondecode(fileread(hParam));
    [u, response] = measure_unit_modulation(pairs,hCells,hSpikes,cfg.response_s);
    [e, a] = measure_bla_event_features(pairs,bla,spectra(spectra.session==name,:),bSpikes,response,cfg);
    [f, k] = fit_bla_spike_glm(clean,bla.peak_s,hpc.peak_s,pooled,meta.intervals,cfg);
    units = [units; identify(u,name,rat)];
    folds = [folds; identify(f,name,rat)];
    kernels = [kernels; identify(k,name,rat)];
    events = [events; identify(e,name,rat)];
    features = [features; identify(a,name,rat)];
    inputs = [inputs; cellstr([xmlFile;pairFile;cleanFile;bFile;hFile;hParam]);hFiles;bFiles];
    fprintf('%s: %d HPC units, %d BLA units, %d matched events, %d held-out fits\n', ...
        name,size(hCells,1),size(bCells,1),height(pairs),height(f));
end
save_bla_hpc_followup(units,folds,kernels,events,features,cfg.output);
code = dir(fullfile(here,'**','*.m'));
paths = fullfile({code.folder}',{code.name}');
paths = [paths; {fullfile(ripple,'analysis_provenance.m');fullfile(ripple,'file_sha256.m')}];
analysis_provenance(cfg.output,cfg,inputs,paths, ...
    'Matched comparisons are descriptive. The nested GLM uses clean NREM, SWR timing, spike history and detection epoch. No continuous slow-wave covariate is used.');
end

function out = identify(in, session, rat)
% Add session and animal identifiers to method output rows.
out = [table(repmat(session,height(in),1),repmat(rat,height(in),1), ...
    'VariableNames',{'session','rat'}),in];
end
