function cox_methods(steps,cfg,m,waitForInputs,checkpointsOnly)
% Evaluate selected methods for manifest m, optionally waiting for LFP checkpoints.
out = cfg.output;
cache = fullfile(out,'_work');
for i=steps
    method = fullfile(out,cfg.methods(i));
    if ~isfolder(method), mkdir(method); end
    fprintf('Method %s started\n',cfg.methods(i));
    rows = table();
    for j=1:height(m)
        s = m.session(j);
        if ~isfield(cfg,'reuse') || ~ismember(s,cfg.reuse)
            if waitForInputs
                start = tic;
                while ~isfile(fullfile(cache,s+".mat"))
                    assert(toc(start)<900,'Input timeout for %s',s);
                    pause(3);
                end
            end
            data = load(fullfile(cache,s+".mat"),'c','plans');
            c = data.c;
        else
            clear data c
        end
        for r=1:2
            target = 3-r;
            direction = cfg.regions(r)+"_to_"+cfg.regions(target);
            file = fullfile(method,s+"_"+direction+".mat");
            if isfile(file)
                saved = load(file,'row');
                if i<5, assert(saved.row.surrogates==cfg.n_event_surrogates,'Stale event result'); end
                rows = [rows;saved.row];
                continue
            end
            plan = data.plans{r};
            if isfield(cfg,'reuse'), plan.use_native = true; end
            n = numel(plan.actual);
            reps = size(plan.surrogate,2);
            d = struct();
            if i<5 && n>0, assert(reps==cfg.n_event_surrogates,'Stale event plan'); end
            if i<5 && (n==0 || reps~=cfg.n_event_surrogates)
                metric = {NaN,NaN,NaN,NaN,NaN,0,0,NaN,"insufficient_event_or_surrogate_support"};
            else
                switch i
                    case 1
                        [d,metric] = cox_erp(c,plan,target,cfg);
                    case 2
                        erp = load(fullfile(out,cfg.methods(1),s+"_"+direction+".mat"),'d');
                        [d,metric] = cox_erp_spectrum(erp.d,cfg);
                    case {3,4}
                        waveDir = cache;
                        if isfield(cfg,'shared_cache'), waveDir = cfg.shared_cache; end
                        wave = cox_wavelets(waveDir,s,c,target,cfg);
                        if i==3
                            [d,metric] = cox_wavelet_power(wave,c,plan,cfg);
                        else
                            [d,metric] = cox_itpc(wave,c,plan,cfg);
                        end
                    case 5
                        a = cox_wavelets(cache,s,c,r,cfg);
                        b = cox_wavelets(cache,s,c,target,cfg);
                        [d,metric] = cox_dpac(a,b,c,cfg,cfg.seed+10*j+r);
                end
            end
            blocks = NaN;
            if i==5
                n = NaN;
                reps = cfg.n_pac_surrogates;
                blocks = d.blocks;
            end
            deduced = cell2table(metric,'VariableNames',{'effect','peak_stat','peak_time_s', ...
                'phase_hz','response_hz','threshold_points','reference_clusters','cluster_p','criterion'});
            row = [table(i,s,m.rat(j),direction,n,reps,plan.pool_n/c.fs/60,c.duration/60,blocks, ...
                'VariableNames',{'method','session','rat','direction','events','surrogates', ...
                'surrogate_pool_min','clean_min','blocks'}),deduced];
            cox_plot(d,row,method,cfg);
            partial = file+".partial";
            save(partial,'d','row','-v7');
            movefile(partial,file);
            rows = [rows;row];
            fprintf('  %s %s: %s | statistic %.4g\n',s,direction,row.criterion,row.peak_stat);
        end
    end
    assert(height(rows)==2*height(m) && height(unique(rows(:,{'session','direction'})))==height(rows));
    if nargin>=5 && checkpointsOnly, continue; end
    cox_write_summary(rows,method);
    fprintf('Method %s verified: %d session-direction results\n',cfg.methods(i),height(rows));
end
end
