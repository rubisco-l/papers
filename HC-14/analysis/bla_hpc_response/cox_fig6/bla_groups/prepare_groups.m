function prepare_groups()
% Rebuild Cox clean signals from each raw LFP, checking saved clocks and peaks.
[cfg,m] = group_config();
if ~isfolder(cfg.cache), mkdir(cfg.cache); end
diary(fullfile(cfg.output,'prepare.log'));
finish = onCleanup(@() diary('off'));
lfps = table();
inputs = {cfg.manifest};
for j=1:height(m)
    cfg.events = char(m.event_root(j));
    [s,paths,info] = cox_input(m(j,:),cfg);
    fprintf('%s %d/%d %s\n',string(datetime('now')),j,height(m),s.name);
    ref = fullfile(cfg.reference,'events',s.name);
    clocks = fullfile(ref,["trial_grid.csv";"BLA_anchors.csv";"HPC_anchors.csv"]);
    inputs = [inputs;paths;cellstr(clocks)];
    lfps = [lfps;info];
    file = fullfile(cfg.cache,s.name+".mat");
    if isfile(file), continue; end
    dual = fullfile(cfg.reference,'circular_shift','_work',s.name+".mat");
    if isfile(dual)
        signal = load(dual,'c');
        c = signal.c;
    else
        c = cox_prepare(s,cfg);
    end
    grid = readtable(clocks(1));
    assert(isequal([c.first c.pos c.count],grid{:,:}));
    for r=1:2
        e = readtable(clocks(1+r));
        u = c.anchors{r};
        assert(isequaln(round(e.envelope_peak_s*s.fs),round(u.envelope_peak_s*s.fs)));
        assert(isequal(e.trial,u.trial) && isequal(round(e.peak_s*s.fs),round(u.peak_s*s.fs)));
        u.accepted = logical(e.accepted);
        u.clock_sample = e.clock_sample;
        c.anchors{r} = u;
    end
    c.raw_fs = s.fs;
    c.lfp(:,1) = [];
    save(file+".partial",'c','-v7.3','-nocompression');
    movefile(file+".partial",file);
    fprintf('PASS %s clock and both anchor files, %d BLA triggers\n',s.name,nnz(c.anchors{1}.accepted));
end
writetable(lfps,fullfile(cfg.output,'lfp_inputs.csv'));
cfg.events = unique(m.event_root);
files = dir(fullfile(cfg.here,'**','*.m'));
analysis_provenance(cfg.output,cfg,inputs,fullfile({files.folder}',{files.name}'), ...
    'Clean intervals, sampling grids and envelope peaks checked against the Cox batch.','input');
end
