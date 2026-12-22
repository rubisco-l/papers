function D = slow_session(c,s,j,cfg)
% Calculate event phase, shifted vectors, and Cox-window power/ITPC distributions.
ev = group_anchors(c,cfg);
a = load(fullfile(cfg.control,'events',s,'surrogate_samples.mat'),'plans');
base = a.plans{1};
clear a
assert(isequal(double(base.actual),c.pos(ev.trial)+ev.clock_sample-c.first(ev.trial)));
assert(size(base.surrogate,2)==cfg.nshift);
D = struct('session',s,'events',height(ev),'isolated',nnz(ev.group=="isolated"));
for g=1:2
    [P{g},S{g}] = slow_plan(c,ev,base,cfg,cfg.guard_s*c.fs,g==2,cfg.seed+10*j+g);
    D.ids{g} = P{g}.ids;
    D.offsets{g} = P{g}.shifts;
    D.lengths{g} = P{g}.lengths;
end
D.event_id = ev.event_id(D.ids{1});
D.peak_s = ev.envelope_peak_s(D.ids{1});
D.isolated_phase = ismember(D.ids{1},D.ids{2});
assert(all(ismember(D.ids{2},D.ids{1})));
for k=1:size(cfg.phase_bands,1)
    phase = slow_angles(c,cfg.phase_bands(k,:),cfg);
    D.degrees(:,k) = phase(P{1}.actual);
    for g=1:2
        p = P{g};
        % Keep complex working arrays bounded for high-count sessions.
        src = [p.actual p.surrogate];
        histTotal = zeros(1,numel(cfg.edges)-1);
        for start=1:256:size(src,2)
            cols = start:min(start+255,size(src,2));
            phi = phase(src(:,cols));
            assert(all(isfinite(phi),'all'));
            D.vec(g,k,cols) = mean(exp(1i*(pi/180)*phi),1);
            histTotal = histTotal+histcounts(phi(:,cols>1),cfg.edges);
        end
        clear src
        D.hist(g,k,:) = histcounts(phase(p.actual),cfg.edges);
        D.null_hist(g,k,:) = histTotal/cfg.nshift;
        weight = zeros(1,numel(cfg.edges)-1);
        for item=S{g}
            rate = histcounts(phase(item.sample),cfg.edges,'Normalization','probability');
            weight = weight+item.fraction*rate;
        end
        D.exposure(g,k,:) = weight;
        assert(abs(sum(weight)-1)<1e-9 && all(weight>0));
    end
end
clear P S phase phi p item
iso = slow_plan(c,ev,base,cfg,0,true,cfg.seed+10*j+3);
assert(isequal(iso.ids,find(ev.group=="isolated")));
D.iso_offsets = iso.shifts;
D.iso_lengths = iso.lengths;
clockFile = fullfile(cfg.output,'clocks',s+".mat");
if isfile(clockFile)
    check = load(clockFile,'plans');
    for g=1:2
        assert(isequal(D.ids{g},check.plans{g}.ids) && isequal(D.offsets{g},check.plans{g}.shifts));
    end
    assert(isequal(iso.ids,check.plans{3}.ids) && isequal(iso.shifts,check.plans{3}.shifts));
end
[D.tf,D.err] = slow_tf(c,s,base,iso,cfg);
end

function phi = slow_angles(c,band,cfg)
% Filter each continuous segment separately, with reflected boundaries.
[z,p,k] = butter(cfg.order,band/(c.fs/2),'bandpass');
[sos,g] = zp2sos(z,p,k);
guard = cfg.guard_s*c.fs;
pad = cfg.reflect_s*c.fs;
phi = nan(sum(c.count),1);
for j=find(c.count>2*guard)'
    n = c.count(j);
    pos = c.pos(j);
    rel = mod((-pad:n+pad-1)',2*(n-1));
    v = double(c.lfp(pos+min(rel,2*(n-1)-rel)));
    y = hilbert(filtfilt(sos,g,v));
    at = guard:n-guard-1;
    phi(pos+at) = mod(rad2deg(angle(y(pad+1+at))),360);
end
end

function [tf,err] = slow_tf(c,s,base,iso,cfg)
% Recompute exactly the Cox 2-8 Hz, +/-100 ms Morlet ROI on both supports.
fullCfg = cfg;
idx = cfg.freq>=cfg.roi(1) & cfg.freq<=cfg.roi(2);
cfg.freq = cfg.freq(idx);
cfg.fwhm = cfg.fwhm(idx);
cfg.regions = "HPC";
w = cox_wavelets(cfg.cache,s,c,1,cfg);
stride = c.fs/cfg.tf_fs;
weights = {cox_weights(base,c,stride),cox_weights(iso,c,stride)};
r = round(cfg.roi_ms*cfg.tf_fs/1000);
tf = zeros(2,2,cfg.nshift+1);
for f=1:numel(cfg.freq)
    z = complex(w.Data.z(:,1,f),w.Data.z(:,2,f));
    x = double(abs(z)).^2;
    x = (x-mean(x))/std(x);
    unit = z./max(abs(z),realmin('single'));
    for g=1:2
        power = cox_average(x,weights{g},-r:r);
        itpc = abs(cox_average(unit,weights{g},-r:r));
        value = [mean(power,2) mean(itpc,2)];
        tf(g,:,:) = tf(g,:,:)+reshape(value',1,2,[])/numel(cfg.freq);
    end
end
if isfield(cfg,'defer_check') && cfg.defer_check
    err = NaN;
else
    err = check_slow_tf(tf,s,fullCfg);
end
end
