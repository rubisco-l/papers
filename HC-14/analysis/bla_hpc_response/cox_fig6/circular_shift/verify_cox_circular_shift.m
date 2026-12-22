function verify_cox_circular_shift()
% Check saved shifts against the original triggers, trial boundaries and epoch clock.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here),here,fullfile(fileparts(here),'shared'));
cfg = cox_shift_config();
dirs = dir(fullfile(cfg.output,'events','Rat*'));
assert(~isempty(dirs),'No shift event manifests found.');
qc = table();
totalDraws = 0;
for j=1:numel(dirs)
    session = string(dirs(j).name);
    folder = fullfile(dirs(j).folder,dirs(j).name);
    ref = fullfile(cfg.shift_reference,'events',session);
    g = readtable(fullfile(folder,'trial_grid.csv'));
    assert(isequal(g,readtable(fullfile(ref,'trial_grid.csv'))));
    source = load(fullfile(ref,'surrogate_samples.mat'),'plans');
    shift = load(fullfile(folder,'surrogate_samples.mat'),'plans');
    for region=1:2
        a = source.plans{region};
        b = shift.plans{region};
        assert(isequal(a.actual,b.actual));
        assert(isequal(size(b.surrogate),[numel(a.actual),cfg.n_event_surrogates]));
        [clock,trial] = eligible_clock(g,b,cfg);
        [actualAt,actualTrial] = to_clock(double(b.actual),g,clock,trial,b,cfg);
        n = numel(b.surrogate);
        for first=1:16:cfg.n_event_surrogates
            k = first:min(first+15,cfg.n_event_surrogates);
            [shiftAt,shiftTrial] = to_clock(double(b.surrogate(:,k)),g,clock,trial,b,cfg);
            epoch = b.trial_epoch(actualTrial);
            assert(all(b.trial_epoch(shiftTrial)==epoch,'all'),'Shift crossed an epoch boundary');
            L = b.epoch_eligible_samples(epoch);
            delta = b.shift_samples(epoch,k);
            assert(all(min(delta,L-delta)>=cfg.shift_min_s*cfg.analysis_fs,'all'));
            assert(all(mod(shiftAt-actualAt,L)==delta,'all'),'Offset varied within a trigger train');
        end
        totalDraws = totalDraws+n;
        qc = [qc;table(session,cfg.regions(region),numel(a.actual),size(b.surrogate,2),n, ...
            b.pool_n/cfg.analysis_fs/60,'VariableNames',{'session','trigger','real_events','repetitions', ...
            'draws_checked','eligible_nrem_min'})];
        fprintf('PASS %s %s: %d draws, %d triggers per repetition\n',session,cfg.regions(region),n,numel(a.actual));
    end
end
writetable(qc,fullfile(cfg.output,'verify_shift_events.csv'));
for j=1:numel(dirs)
    if isfile(fullfile(cfg.output,'_work',string(dirs(j).name)+".mat"))
        check_native(cfg,string(dirs(j).name));
        break
    end
end
fprintf('PASS %d shifted anchors checked against windows, counts, epoch and offset\n',totalDraws);
end

function [clock,trial] = eligible_clock(g,p,cfg)
% Rebuild epoch-local compressed positions from saved trial lengths and boundaries.
stride = cfg.analysis_fs/cfg.tf_fs;
lo = p.first_eligible_offset;
last = g.samples-1-p.radius;
endTF = floor(last/stride)*stride+ceil(stride/2)-1;
lengths = max(0,min(last,endTF)-lo+1);
assert(isequal(lengths,p.trial_eligible_samples));
clock = zeros(height(g),1);
trial = find(lengths>0);
for e=unique(p.trial_epoch)'
    use = find(p.trial_epoch==e & lengths>0);
    if isempty(use)
        assert(p.epoch_eligible_samples(e)==0);
        continue
    end
    clock(use) = [0;cumsum(lengths(use(1:end-1)))];
    assert(sum(lengths(use))==p.epoch_eligible_samples(e));
end
end

function [clock,ix] = to_clock(samples,g,pos,support,p,cfg)
% Check real/shifted coordinates on both sampling grids and locate their epoch clock.
ix = discretize(samples,[g.compressed_first;Inf]);
ix = reshape(ix,size(samples));
offset = samples-reshape(g.compressed_first(ix),size(ix));
stride = cfg.analysis_fs/cfg.tf_fs;
offsetTF = round(offset/stride)*stride;
last = reshape(g.samples(ix),size(ix))-1;
assert(all(ismember(ix,support),'all'));
assert(all(min(offset,offsetTF)>=p.radius & max(offset,offsetTF)+p.radius<=last,'all'));
clock = reshape(pos(ix),size(ix))+offset-p.first_eligible_offset;
end


function check_native(cfg,session)
% Compare the optional mean kernel with the ordinary MATLAB sparse result.
work = fullfile(cfg.output,'_work',session+".mat");
if exist('cox_average_windows_mex','file')~=3 || ~isfile(work), return; end
v = load(work,'plans','c');
p = v.plans{2};
p.surrogate = p.surrogate(:,1:5);
plain = rmfield(p,'shift_samples');
x = v.c.lfp(:,1);
lags = -p.radius:p.radius;
native = cox_average(x,cox_weights(p,v.c,1),lags);
baseline = cox_average(x,cox_weights(plain,v.c,1),lags);
assert(max(abs(native-baseline),[],'all')<1e-8);
doubleMean = cox_average(double(x),cox_weights(p,v.c,1),lags);
assert(max(abs(doubleMean-baseline),[],'all')<1e-8);
stride = cfg.analysis_fs/cfg.tf_fs;
mockPhase = exp(1i*single(x(1:stride:end)));
assert(numel(mockPhase)<=sum(ceil(v.c.count/stride)));
mockPhase(end+1:sum(ceil(v.c.count/stride)),1) = single(1);
radius = floor(cfg.half_s*cfg.tf_fs);
lags = -radius:radius;
native = cox_average(mockPhase,cox_weights(p,v.c,stride),lags);
baseline = cox_average(mockPhase,cox_weights(plain,v.c,stride),lags);
assert(max(abs(native-baseline),[],'all')<1e-10);
fprintf('PASS native and sparse MATLAB window means agree on real and complex inputs\n');
end
