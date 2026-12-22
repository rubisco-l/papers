function run_session18(stage,steps)
% Prepare the two detection batches and run the original methods in matched order.
if nargin<1, stage="all"; end
if nargin<2, steps=1:8; end
here = fileparts(fileparts(mfilename('fullpath')));
addpath(here);
root = fileparts(fileparts(here));
out = fullfile(root,'result','bla_hpc_response','session18_20261214_01');
manifest = fullfile(out,'sessions18.csv');
events = fullfile(out,'inputs');
if ~isfile(manifest) || ~isfolder(events)
    if ~isfolder(events), mkdir(events); end
    files = ["session_manifest.csv","session_manifest_20261211.csv"];
    batches = ["nrem_selection_detection_nine_20261203_01","buz_nrem_extension_20261211_02"];
    rows = table();
    for i=1:2
        t = readtable(fullfile(root,'analysis','ripple_detection',files(i)), ...
            'Delimiter',',','TextType','string');
        t = t(t.bla_shanks~="unavailable",:);
        for s=t.session'
            source = fullfile(root,'result','ripple_detection',batches(i),s);
            assert(isfile(fullfile(source,'BLA_epoch_events.csv')));
            link = fullfile(events,s);
            if ~isfolder(link)
                assert(system(sprintf('ln -s "%s" "%s"',source,link))==0);
            end
        end
        rows = [rows;t];
    end
    assert(height(rows)==18 && numel(unique(rows.session))==18);
    writetable(rows,manifest);
end
setenv('HC14_SESSION_MANIFEST',manifest);
setenv('HC14_SESSIONS','');
setenv('HC14_EVENTS_ROOT',events);
setenv('HC14_MATCHED_ROOT',fullfile(out,'matched'));
if ismember(stage,["all","matched"])
    setenv('HC14_OUTPUT_DIR',getenv('HC14_MATCHED_ROOT'));
    run_bla_hpc_response();
end
if ismember(stage,["all","series"])
    setenv('HC14_OUTPUT_DIR',fullfile(out,'series'));
    run_bla_hpc_series(steps);
end
end
