function [s, paths, info] = cox_input(row, cfg)
% Read the two detection definitions, LFP metadata and joint clean NREM intervals.
s.name = row.session;
s.rat = row.rat;
s.mapping = row.mapping_note;
stem = fullfile(cfg.data, row.rat, s.name, s.name);
s.lfp = stem + ".lfp";
xml = stem + ".xml";
doc = xmlread(xml);
s.fs = xml_number(doc, 'lfpSamplingRate');
s.nch = xml_number(doc, 'nChannels');
lfp = dir(s.lfp);
assert(isscalar(lfp) && mod(lfp.bytes,2*s.nch)==0, 'Invalid LFP for %s',s.name);
s.lfpSamples = lfp.bytes/(2*s.nch);
stageFile = fullfile(cfg.root,row.states_file);
stage = readtable(stageFile);
nrem = stage(stage.buz_state==3,:);
nrem = merge_intervals_matlab([nrem.start_s nrem.end_s]);
paths = cellstr([xml;stageFile]);
masks = zeros(0,2);
for r = 1:2
    stem = fullfile(cfg.events,s.name,cfg.regions(r));
    files = stem + ["_parameters.json";"_epoch_events.csv";"_artifact_intervals.csv";"_channel_selection.csv"];
    p = jsondecode(fileread(files(1)));
    s.params(r) = p;
    e = sortrows(readtable(files(2)),'peak_s');
    m = readtable(files(3));
    masks = [masks; m.start_s m.stop_s];
    s.events{r} = e;
    assert(s.fs==p.sample_rate && p.channel0>=0 && p.channel0<s.nch);
    paths = [paths;cellstr(files)];
end
assert(isequal(s.params(1).intervals,s.params(2).intervals));
bad = merge_intervals_matlab(masks);
s.clean = zeros(0,2);
for ep = s.params(1).intervals'
    trial = [max(nrem(:,1),ep(1)), min(nrem(:,2),ep(2))];
    trial = trial(trial(:,1)<trial(:,2),:);
    for k = 1:size(trial,1)
        left = trial(k,1);
        right = min(trial(k,2),s.lfpSamples/s.fs);
        overlap = bad(bad(:,1)<right & bad(:,2)>left,:);
        for j = 1:size(overlap,1)
            if left < overlap(j,1)
                s.clean(end+1,:) = [left overlap(j,1)];
            end
            left = max(left,overlap(j,2));
        end
        if left < right
            s.clean(end+1,:) = [left right];
        end
    end
end
assert(~isempty(s.clean),'No jointly clean NREM for %s',s.name);
info = table(s.name,s.rat,s.lfp,lfp.bytes,string(lfp.date),s.fs,s.nch, ...
    s.params(1).channel0,s.params(2).channel0,row.mapping_note, ...
    'VariableNames',{'session','rat','lfp','bytes','modified','fs','n_channels', ...
    'bla_channel0','hpc_channel0','mapping_note'});
end

function value = xml_number(doc, field)
% Extract a scalar acquisition field from Neuroscope XML.
value = str2double(char(doc.getElementsByTagName(field).item(0).getTextContent()));
assert(isfinite(value) && value>0);
end
