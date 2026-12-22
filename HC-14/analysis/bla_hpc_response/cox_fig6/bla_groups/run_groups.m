function run_groups()
% Compute observed and count-balanced BLA-triggered HPC maps for all sessions.
[cfg,m] = group_config();
out = cfg.output;
for folder=["events","maps"]
    if ~isfolder(fullfile(out,folder)), mkdir(fullfile(out,folder)); end
end
diary(fullfile(out,'groups.log'));
finish = onCleanup(@() diary('off'));
for j=1:height(m)
    s = m.session(j);
    cache = fullfile(cfg.cache,s+".mat");
    dest = fullfile(out,'maps',s+".mat");
    if isfile(dest), continue; end
    started = tic;
    while ~isfile(cache)
        assert(toc(started)<600,'Awaiting prepare_groups for %s',s);
        pause(3);
    end
    src = load(cache,'c');
    c = src.c;
    events = group_anchors(c,cfg);
    events.session = repmat(s,height(events),1);
    events.rat = repmat(m.rat(j),height(events),1);
    [~,group] = ismember(events.group,cfg.groups);
    N = sum(group==(1:3),1);
    fprintf('%s %s: %d isolated, %d BLA first, %d HPC first, %d ties\n', ...
        string(datetime('now')),s,N,nnz(~group));
    assert(all(N>0),'Cannot estimate an empty group.');
    seed = cfg.seed+j;
    [d,events] = estimate(c,events,group,N,seed,cfg,s);
    d.flagged = m.sleep_qc_flag(j);
    d.rat = m.rat(j);
    d.session = s;
    writetable(events,fullfile(out,'events',s+".csv"));
    save(dest+".partial",'-struct','d','-v7');
    movefile(dest+".partial",dest);
    fprintf('PASS %s pooled ERP, power, ITPC vs Cox. Errors %.3g %.3g %.3g\n',s,d.errors);
end
end

function [d,ev] = estimate(c,ev,group,N,seed,cfg,s)
% Reuse the Cox filters and grids; keep identical event draws across readouts.
d.N = N;
d.seed = seed;
d.groups = cellstr(cfg.groups);
d.freq = cfg.freq;
d.n_equal = min(N);
d.ambiguous = nnz(group==0);
rng(seed,'twister');
W = cell(1,3);
n = height(ev);
d.draws = zeros(d.n_equal,cfg.draws,3,'uint32');
for g=1:3
    ix = find(group==g);
    for b=1:cfg.draws
        d.draws(:,b,g) = ix(randperm(N(g),d.n_equal));
    end
    W{g} = sparse(repelem((1:cfg.draws)',d.n_equal), ...
        double(reshape(d.draws(:,:,g),[],1)),1/d.n_equal,cfg.draws,n);
end
offset = ev.clock_sample-c.first(ev.trial);
at = c.pos(ev.trial)+offset;
stride = c.fs/cfg.tf_fs;
tfStart = [1;1+cumsum(ceil(c.count(1:end-1)/stride))];
tfAt = tfStart(ev.trial)+round(offset/stride);
half = cfg.half_s*c.fs;
lags = -half:half;
d.erp_ms = lags*1000/c.fs;
roi = abs(d.erp_ms)<=cfg.roi_ms;
erp = double(c.lfp(at+lags));
erp = erp-mean(erp,2);
ev.erp_mean = mean(erp(:,roi),2);
for g=1:3
    d.erp(g,:) = mean(erp(group==g,:),1);
    samples = W{g}*erp;
    d.erp_equal(g,:) = mean(samples,1);
    d.erp_rms(g) = mean(sqrt(mean(samples(:,roi).^2,2)));
end
d.errors(1) = compare_cox(mean(erp,1),s,1,cfg);
% Recreate the two-column layout expected by the shared wavelet reader.
c.lfp = [zeros(size(c.lfp),'like',c.lfp),c.lfp];
w = cox_wavelets(cfg.cache,s,c,2,cfg);
r = floor(cfg.half_s*cfg.tf_fs);
t = -r:r;
d.tf_ms = t*1000/cfg.tf_fs;
ev.power_low = zeros(n,1);
ev.power_high = zeros(n,1);
roi = abs(d.tf_ms)<=cfg.roi_ms;
low = d.freq>=cfg.bands(1,1) & d.freq<=cfg.bands(1,2);
high = d.freq>=cfg.bands(2,1) & d.freq<=cfg.bands(2,2)+1e-8;
for k=1:numel(d.freq)
    coef = complex(w.Data.z(:,1,k),w.Data.z(:,2,k));
    p = double(abs(coef)).^2;
    p = (p-mean(p))/std(p);
    power = p(tfAt+t);
    z = coef./max(abs(coef),realmin('single'));
    phase = double(z(tfAt+t));
    pooledPower(k,:) = mean(power,1);
    pooledITPC(k,:) = abs(mean(phase,1));
    if low(k), ev.power_low = ev.power_low+mean(power(:,roi),2)/nnz(low); end
    if high(k), ev.power_high = ev.power_high+mean(power(:,roi),2)/nnz(high); end
    for g=1:3
        use = group==g;
        d.power(g,k,:) = mean(power(use,:),1);
        v = abs(mean(phase(use,:),1));
        if N(g)<2, v(:) = NaN; end
        d.itpc(g,k,:) = v;
        d.ppc(g,k,:) = (N(g)*v.^2-1)/max(1,N(g)-1);
        d.power_equal(g,k,:) = mean(W{g}*power,1);
        if d.n_equal>=2
            d.itpc_equal(g,k,:) = mean(abs(W{g}*phase),1);
        else
            d.itpc_equal(g,k,:) = nan(1,numel(t));
        end
    end
end
d.errors(2) = compare_cox(pooledPower,s,3,cfg);
d.errors(3) = compare_cox(pooledITPC,s,4,cfg);
end

function err = compare_cox(x,s,method,cfg)
% Confirm all anchors, including ties, reproduce the original observed array.
file = fullfile(cfg.reference,cfg.methods(method),s+"_BLA_to_HPC.mat");
ref = load(file,'d');
err = max(abs(x-ref.d.real),[],'all');
assert(err<1e-6,'Cox regression failed for %s method %d: %g',s,method,err);
end
