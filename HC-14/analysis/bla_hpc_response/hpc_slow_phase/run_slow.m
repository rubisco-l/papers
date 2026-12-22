function run_slow()
% Consume each verified LFP checkpoint and save circular-shift results atomically.
[cfg,m] = slow_config();
if ~isfolder(cfg.results), mkdir(cfg.results); end
diary(fullfile(cfg.output,'analysis.log'));
finish = onCleanup(@() diary('off'));
for j=1:height(m)
    s = m.session(j);
    dest = fullfile(cfg.results,s+".mat");
    if isfile(dest), continue; end
    f = fullfile(cfg.cache,s+".mat");
    started = tic;
    while ~isfile(f)
        assert(toc(started)<900,'Missing prepared data: %s',s);
        pause(3);
    end
    load(f,'c');
    fprintf('%s %d/%d %s\n',string(datetime('now')),j,height(m),s);
    pending = fullfile(cfg.cache,'pending',s+".mat");
    if isfile(pending)
        load(pending,'D');
        assert(D.session==s && size(D.tf,3)==cfg.nshift+1 && size(D.vec,3)==cfg.nshift+1);
        D.err = check_slow_tf(D.tf,s,cfg);
    else
        D = slow_session(c,s,j,cfg);
    end
    save(dest+".partial",'D','-v7');
    movefile(dest+".partial",dest);
    fprintf('PASS %s phase %d/%d isolated %d/%d Cox error %.3g\n',s, ...
        numel(D.ids{1}),D.events,numel(D.ids{2}),D.isolated,max(D.err,[],'all'));
end
end
