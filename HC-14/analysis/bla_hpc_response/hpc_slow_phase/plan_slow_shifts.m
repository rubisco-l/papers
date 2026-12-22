function plan_slow_shifts()
% Validate both phase supports and the isolated ROI clock before loading waveforms.
[cfg,m] = slow_config();
folder = fullfile(cfg.output,'clocks');
if ~isfolder(folder), mkdir(folder); end
lfps = readtable(fullfile(cfg.reference,'lfp_inputs.csv'),'TextType','string');
diary(fullfile(cfg.output,'planning.log'));
finish = onCleanup(@() diary('off'));
T = table();
for j=1:height(m)
    s = m.session(j);
    ref = fullfile(cfg.control,'events',s);
    folderRef = fullfile(cfg.reference,'events',s);
    grid = readtable(fullfile(folderRef,'trial_grid.csv'));
    c = struct('first',grid.clock_first,'pos',grid.compressed_first, ...
        'count',grid.samples,'fs',cfg.analysis_fs,'raw_fs',lfps.fs(lfps.session==s));
    for r=1:2
        t = readtable(fullfile(folderRef,cfg.regions(r)+"_anchors.csv"));
        t.accepted = logical(t.accepted);
        c.anchors{r} = t;
    end
    ev = group_anchors(c,cfg);
    file = fullfile(ref,'surrogate_samples.mat');
    start = tic;
    while ~isfile(file)
        assert(toc(start)<900,'Missing Cox plan %s',s);
        pause(2);
    end
    a = load(file,'plans');
    base = a.plans{1};
    clear a
    assert(size(base.surrogate,2)==cfg.nshift);
    assert(isequal(double(base.actual),c.pos(ev.trial)+ev.clock_sample-c.first(ev.trial)));
    base = rmfield(base,'surrogate');
    for g=1:3
        guard = cfg.guard_s*c.fs*(g<3);
        b = slow_plan(c,ev,base,cfg,guard,g>1,cfg.seed+10*j+g);
        assert(all(b.surrogate>0,'all') && size(b.surrogate,2)==cfg.nshift);
        if g==3, assert(isequal(b.ids,find(ev.group=="isolated"))); end
        for e=unique(ev.epoch(b.ids))'
            assert(all(min(b.shifts(e,:),b.lengths(e)-b.shifts(e,:))>=cfg.min_shift_s*c.raw_fs));
        end
        plans{g} = rmfield(b,'surrogate');
        clear b
    end
    assert(isequal(plans{2}.ids,intersect(plans{1}.ids,plans{3}.ids)));
    save(fullfile(folder,s+".mat"),'plans','-v7');
    counts = cellfun(@(p) numel(p.ids),plans);
    T = [T;table(s,height(ev),counts(1),counts(2),counts(3),cfg.nshift, ...
        'VariableNames',{'session','all_tf','all_phase','isolated_phase','isolated_tf','draws'})];
    fprintf('PASS %s %d/%d all phase %d isolated phase %d isolated ROI %d shifts %d\n', ...
        s,j,height(m),counts,cfg.nshift);
end
writetable(T,fullfile(cfg.output,'planned_counts.csv'));
end
