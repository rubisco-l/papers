function precompute_slow()
% Compute the two event groups as soon as their input is ready. Only run_slow
% can accept results after recomputing the map comparisons with final Cox maps.
[cfg,m] = slow_config();
pending = fullfile(cfg.cache,'pending');
if ~isfolder(pending), mkdir(pending); end
cfg.defer_check = true;
lfps = readtable(fullfile(cfg.reference,'lfp_inputs.csv'),'TextType','string');
diary(fullfile(cfg.output,'precompute.log'));
finish = onCleanup(@() diary('off'));
for j=1:height(m)
    s=m.session(j);
    file = fullfile(pending,s+".mat");
    if isfile(file), continue; end
    src = fullfile(cfg.control,'_work',s+".mat");
    timer=tic;
    while ~isfile(src)
        assert(toc(timer)<1800,'Timed out waiting for %s',s);
        pause(3);
    end
    load(src,'c');
    for r=1:2
        ref = readtable(fullfile(cfg.reference,'events',s,cfg.regions(r)+"_anchors.csv"));
        assert(isequal(ref.trial,c.anchors{r}.trial));
        c.anchors{r}.accepted = logical(ref.accepted);
        c.anchors{r}.clock_sample = ref.clock_sample;
    end
    c.raw_fs = lfps.fs(lfps.session==s);
    c.lfp(:,1) = [];
    fprintf('%s %d/%d %s starting\n',string(datetime('now')),j,height(m),s);
    D = slow_session(c,s,j,cfg);
    assert(all(isfinite(D.vec),'all') && all(isfinite(D.tf),'all'));
    save(file+".partial",'D','-v7');
    movefile(file+".partial",file);
    fprintf('READY %s %d shifts, pending full map checks\n',s,cfg.nshift);
end
end
