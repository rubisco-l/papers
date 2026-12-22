function verify_cox_fig6(steps)
% Independently audit event windows and method checkpoints for the configured run.
if nargin==0, steps=1:5; end
cfg = config();
out = cfg.output;
eventDirs = dir(fullfile(out,'events','Rat*'));
sampleRows = table();
assert(~isempty(eventDirs));
if isfile(fullfile(out,'cohort.csv'))
    cohort = readtable(fullfile(out,'cohort.csv'),'TextType','string','Delimiter',',');
    assert(isequal(sort(cohort.session),sort(string({eventDirs.name})')));
end
for j=1:numel(eventDirs)
    item = eventDirs(j);
    session = string(item.name);
    folder = fullfile(item.folder,item.name);
    g = readtable(fullfile(folder,'trial_grid.csv'));
    cache = load(fullfile(folder,'surrogate_samples.mat'),'plans');
    for r=1:2
        a = readtable(fullfile(folder,cfg.regions(r)+"_anchors.csv"));
        p = cache.plans{r};
        assert(strcmp(p.null_rule,'accepted_trigger_windows'));
        band = logical(a.accepted);
        assert(all(a.envelope_peak_s(band)>=a.start_s(band)-1e-9 & ...
            a.envelope_peak_s(band)<=a.stop_s(band)+1e-9));
        assert(nnz(band)==size(p.surrogate,1));
        n = numel(p.surrogate);
        if n
            assert(size(p.surrogate,2)==cfg.n_event_surrogates);
            stride = cfg.analysis_fs/cfg.tf_fs;
            actual = a.clock_sample(band);
            originalTrial = a.trial(band);
            assert(isequal(double(p.actual),g.compressed_first(originalTrial)+actual-g.clock_first(originalTrial)));
            actualTF = g.clock_first(a.trial(band))+ ...
                round((actual-g.clock_first(a.trial(band)))/stride)*stride;
            for left=1:250000:n
                at = double(p.surrogate(left:min(n,left+249999)));
                at = at(:);
                trial = discretize(at,[g.compressed_first;Inf]);
                offset = at-g.compressed_first(trial);
                offsetTF = round(offset/stride)*stride;
                assert(all(min(offset,offsetTF)>=p.radius & ...
                    max(offset,offsetTF)+p.radius<g.samples(trial)));
                clear_of_real(offset+g.clock_first(trial),actual,2*p.radius);
                clear_of_real(offsetTF+g.clock_first(trial),actualTF,2*p.radius);
            end
        end
        sampleRows = [sampleRows;table(session,cfg.regions(r),nnz(band),n,p.pool_n, ...
            'VariableNames',{'session','trigger','events','checked_surrogate_draws','candidate_samples'})];
    end
end
writetable(sampleRows,fullfile(out,'verify_event_windows.csv'));
for step=steps
    method = fullfile(out,cfg.methods(step));
    t = readtable(fullfile(method,'by_session.csv'),'TextType','string');
    assert(height(t)==height(sampleRows) && all(t.method==step));
    for k=1:height(t)
        stem = fullfile(method,t.session(k)+"_"+t.direction(k));
        saved = load(stem+".mat",'d','row');
        d = saved.d;
        assert(isequal(saved.row.direction,t.direction(k)));
        if ~isfinite(t.peak_stat(k)), continue; end
        assert(isfile(stem+".png"));
        switch step
            case 1
                assert(size(d.traces,1)==1+cfg.n_event_surrogates);
                assert(max(abs(mean(d.traces,2)))<1e-8);
                assert(max(abs(d.ci-prctile(d.traces(2:end,:),cfg.erp_ci,1)),[],'all')<1e-8);
                path = fullfile(out,'_work',t.session(k)+".mat");
                if isfile(path)
                    check_erp(path,d,t.direction(k));
                end
            case 2
                assert(max(abs(diff(d.axis)-cfg.analysis_fs/cfg.spec_nfft))<1e-10);
                file = fullfile(out,cfg.methods(1),t.session(k)+"_"+t.direction(k)+".mat");
                erp = load(file,'d');
                expected = direct_psd(erp.d.real,cfg);
                assert(max(abs(d.real-expected))<1e-9*max(1,max(expected)));
            case {3,4}
                assert(numel(d.frequency_hz)==50 && numel(d.contour_levels)<=5);
                assert(all(diff(d.axis)>0) && all(isfinite(d.z),'all'));
                assert(max(abs(d.z-(d.real-d.null_mean)./d.null_sd),[],'all')<1e-8);
                assert(all(d.clusters.max_time_bin-d.clusters.min_time_bin>=9));
                assert(all(d.clusters.max_frequency_bin-d.clusters.min_frequency_bin>=1));
                if step==4, assert(all(d.real>=0 & d.real<=1+1e-6,'all')); end
                if step==3 && mod(k,2)==1, check_morlet(out,t.session(k),cfg); end
            case 5
                assert(isequal(size(d.shift_samples),[cfg.n_pac_surrogates d.blocks]));
                assert(all(d.shift_samples>=cfg.pac_shift_s(1)*cfg.tf_fs & ...
                    d.shift_samples<=cfg.pac_shift_s(2)*cfg.tf_fs,'all'));
                assert(numel(d.null_max_mass)==cfg.n_pac_permutations);
                assert(isequal(d.valid,cfg.freq(:)>2*cfg.freq(:)'));
                assert(all(d.p>0 & d.p<=1));
                for cluster=1:numel(d.p)
                    mass = sum(d.t(d.labels==cluster));
                    expected = (1+nnz(d.null_max_mass>=mass))/(1+cfg.n_pac_permutations);
                    assert(abs(d.p(cluster)-expected)<1e-10);
                end
                if mod(k,2)==1, check_dpac(out,t.session(k),d,cfg); end
        end
    end
    fprintf('PASS %s: %d session-direction checkpoints\n',cfg.methods(step),height(t));
end
fprintf('PASS %d independently checked surrogate draws\n',sum(sampleRows.checked_surrogate_draws));
end

function clear_of_real(query,actual,guard)
% Check distance to closest real window using sorted neighboring anchors.
actual = unique(actual);
if isempty(actual), return; end
p = discretize(query,[-Inf;actual;Inf]);
x = [-Inf;actual;Inf];
assert(all(min(query-x(p),x(p+1)-query)>guard),'A surrogate overlaps a real window.');
end


function check_erp(path,d,direction)
% Compare matrix-weighted averaging with direct extraction of real and null trials.
v = load(path,'c','plans');
r = 1+(direction=="HPC_to_BLA");
x = v.c.lfp(:,3-r);
p = v.plans{r};
lags = -p.radius:p.radius;
for k=[1 2]
    if k==1
        centers = double(p.actual);
    else
        centers = double(p.surrogate(:,1));
    end
    trials = double(x(centers+lags));
    direct = mean(trials-mean(trials,2),1);
    assert(max(abs(d.traces(k,:)-direct))<1e-8);
end
end

function psd = direct_psd(signal,cfg)
% Compute the single-sided Welch estimate with explicit tapered FFT segments.
fs = cfg.analysis_fs;
n = round(cfg.spec_window_s*fs);
hop = n-round(cfg.spec_overlap*n);
at = (1:n)'+(0:hop:numel(signal)-n);
w = hamming(n);
spectrum = fft(signal(at).*w,cfg.spec_nfft,1);
f = (0:cfg.spec_nfft/2)*fs/cfg.spec_nfft;
bins = find(f>0 & f<=cfg.freq(end));
psd = (2*mean(abs(spectrum(bins,:)).^2,2)/(fs*sum(w.^2)))';
end


function check_morlet(out,session,cfg)
% Compare the first HPC wavelet cache against a direct centered convolution.
file = fullfile(out,'_work',session+"_morlet_HPC.bin");
if ~isfile(file), return; end
v = load(fullfile(out,'_work',session+".mat"),'c');
c = v.c;
pad = cfg.pad_s*c.fs;
stride = c.fs/cfg.tf_fs;
trial = find(c.count>2*pad+stride,1);
[~,f] = min(abs(cfg.freq-20));
dt = (-pad:pad)'/c.fs;
w = exp(2i*pi*dt*cfg.freq(f)).*exp(-4*log(2)*dt.^2/cfg.fwhm(f)^2);
y = double(c.lfp(c.pos(trial)+(0:2*pad),2));
expected = sum(y.*flipud(w))/sum(abs(w));
offset = sum(ceil(c.count(1:trial-1)/stride))+1+pad/stride;
wave = map_cache(file,c,cfg);
measured = complex(wave.Data.z(offset,1,f),wave.Data.z(offset,2,f));
assert(abs(double(measured)-expected)<1e-4*max(1,abs(expected)));
end

function check_dpac(out,session,d,cfg)
% Recompute one observed and 100 surrogate dPAC values from Eq. 3 directly.
base = fullfile(out,'_work',session+"_morlet_");
if ~isfile(base+"BLA.bin"), return; end
v = load(fullfile(out,'_work',session+".mat"),'c');
pa = map_cache(base+"BLA.bin",v.c,cfg);
am = map_cache(base+"HPC.bin",v.c,cfg);
[~,f1] = min(abs(cfg.freq-8));
[~,f2] = min(abs(cfg.freq-80));
at = 1:cfg.pac_block_s*cfg.tf_fs;
p = complex(double(pa.Data.z(at,1,f1)),double(pa.Data.z(at,2,f1)));
p = exp(1i*angle(p));
a = abs(complex(double(am.Data.z(at,1,f2)),double(am.Data.z(at,2,f2))));
bias = mean(p);
truth = abs(mean(a.*(p-bias)));
shift = d.shift_samples(:,1);
null = arrayfun(@(s) abs(mean(a.*(circshift(p,s)-bias))),shift);
expected = (truth-mean(null))/std(null);
pairs = find(d.valid);
j = find(pairs==sub2ind(size(d.valid),f2,f1));
assert(abs(double(d.reps_z(j,1))-expected)<1e-3);
end

function wave = map_cache(file,c,cfg)
% Map the saved interleaved real and imaginary wavelet coefficient columns.
n = sum(ceil(c.count/(cfg.analysis_fs/cfg.tf_fs)));
wave = memmapfile(file,'Format',{'single',[n 2 numel(cfg.freq)],'z'});
end
