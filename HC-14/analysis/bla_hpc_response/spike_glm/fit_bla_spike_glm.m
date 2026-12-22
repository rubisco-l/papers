function [scores, kernels] = fit_bla_spike_glm(clean, bla, hpc, spikes, epochs, cfg)
% Fit nested Poisson count models on blocked NREM; return held-out scores and lag kernels.
% The forecast uses histories through bin start. Peri-event fits allow future event information.
dt = cfg.glm_bin_s;
margin = max(cfg.glm_history_s) + dt;
parts = cell(height(clean),1);
for s = 1:height(clean)
    first = ceil((clean.start_s(s)+margin)/dt);
    last = floor((clean.stop_s(s)-margin)/dt);
    t = (first:last)'*dt;
    local = mod(t,cfg.glm_block_s);
    parts{s} = t(local>=margin & local<=cfg.glm_block_s-margin);
end
start = vertcat(parts{:});
assert(numel(start)>100, 'Insufficient NREM bin exposure');
fold = mod(floor(start/cfg.glm_block_s),cfg.glm_folds)+1;
y = diff(count_through(spikes,[start start+dt]),1,2);
history = log1p(-diff(count_through(spikes,start-cfg.glm_history_s),1,2));
stateEpoch = start >= epochs(2:end,1)';
% Only event peaks inside these same clean intervals may contribute to a kernel.
bla = clean_peaks(bla,clean);
hpc = clean_peaks(hpc,clean);
scores = table();
kernels = table();
for mode = ["history_only","peri_event"]
    if mode == "history_only"
        limits = cfg.glm_forecast_s;
        reference = start;
    else
        limits = cfg.glm_association_s;
        reference = start+dt/2;
    end
    swrKernel = event_terms(hpc,reference,limits);
    blaKernel = event_terms(bla,reference,limits);
    reduced = [history stateEpoch swrKernel];
    full = [reduced blaKernel];
    for f = unique(fold)'
        test = fold == f;
        train = ~test;
        if nnz(train)==0 || sum(y(train))==0
            continue
        end
        base = poisson_fit(reduced(train,:),y(train),cfg.glm_ridge);
        alt = poisson_fit(full(train,:),y(train),cfg.glm_ridge);
        baseLL = poisson_score(reduced(test,:),y(test),base);
        fullLL = poisson_score(full(test,:),y(test),alt);
        scores = [scores; table(mode,f,nnz(test),sum(y(test)),baseLL,fullLL, ...
            'VariableNames',{'mode','fold','bins','spikes','base_ll','full_ll'})];
    end
    fit = poisson_fit(full,y,cfg.glm_ridge);
    for j = 1:numel(limits)-1
        coef = fit(1+size(reduced,2)+j);
        kernels = [kernels; table(mode,limits(j)*1000,limits(j+1)*1000,coef, ...
            'VariableNames',{'mode','lag_start_ms','lag_stop_ms','bla_log_rate_ratio'})];
    end
end
end

function peaks = clean_peaks(peaks, clean)
% Restrict sorted ripple peaks to the half-open audited clean NREM intervals.
if isempty(peaks)
    return
end
limits = reshape([clean.start_s clean.stop_s]',1,[]);
bin = discretize(peaks,limits);
peaks = peaks(mod(bin,2)==1 & peaks<clean.stop_s(end));
end

function x = event_terms(peaks, reference, limits)
% Count events at lags defined as response time minus event time.
x = -diff(count_through(peaks,reference-limits),1,2);
end

function coef = poisson_fit(x, y, ridge)
% Penalized Poisson log-link fit using damped Newton updates; intercept is unpenalized.
x = [ones(size(x,1),1) x];
coef = zeros(size(x,2),1);
coef(1) = log(mean(y)+eps);
penalty = diag([0 repmat(ridge,1,size(x,2)-1)]);
for k = 1:30
    eta = x*coef;
    mu = exp(eta);
    gradient = x'*(y-mu)-penalty*coef;
    step = (x'*(x.*mu)+penalty) \ gradient;
    old = sum(y.*eta-mu)-.5*coef'*penalty*coef;
    for j = 0:20
        update = step * 2^(-j);
        candidate = coef + update;
        pred = x*candidate;
        next = sum(y.*pred-exp(pred))-.5*candidate'*penalty*candidate;
        if next >= old-1e-8
            break
        end
    end
    assert(isfinite(next) && next >= old-1e-8,'Poisson fit failed line search');
    coef = candidate;
    if max(abs(update)) < 1e-6
        return
    end
end
end

function value = poisson_score(x,y,coef)
% Sum held-out log likelihood up to the factorial term shared by both models.
eta = coef(1)+x*coef(2:end);
value = sum(y.*eta-exp(eta));
end
