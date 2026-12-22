function session_tests()
% Compare legacy and expanded session effects with exact two-sided signed ranks.
base = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
base = fullfile(base,'result','bla_hpc_response');
out = fullfile(base,'session18_20261214_01');
legacy = collect(fullfile(base,'matched_nine_20261208_03'),fullfile(base,'series_nine_20261209_01'));
expanded = collect(fullfile(out,'matched'),fullfile(out,'series'));
keys = {'analysis','group','metric','session'};
[found,ix] = ismember(legacy(:,keys),expanded(:,keys));
assert(all(found) && numel(unique(ix))==height(legacy));
d = expanded.effect(ix)-legacy.effect;
assert(all(abs(d)<1e-8 | (isnan(expanded.effect(ix)) & isnan(legacy.effect))), ...
    'Original effects changed. Check the input order and random seeds.');
assert(numel(unique(expanded.session))==18);
writetable(expanded,fullfile(out,'effects_by_session.csv'));
stats = table();
rats = table();
for cohort=[9 18 17]
    if cohort==9, data=legacy; else, data=expanded; end
    if cohort==17
        data = data(data.session~="Rat08-20130712",:);
    end
    ids = unique(data(:,keys(1:3)),'stable');
    rows = table();
    for j=1:height(ids)
        k = ids(j,:);
        r = data(data.analysis==k.analysis & data.group==k.group & data.metric==k.metric,:);
        assert(height(r)==cohort && numel(unique(r.session))==cohort);
        x = r.effect(isfinite(r.effect));
        x(abs(x)<1e-12) = 0;
        [w,p] = exact_rank(x);
        rows = [rows;[k table(cohort,numel(x),nnz(x<0),nnz(x==0),nnz(x>0), ...
            median(x),w,p,'VariableNames',{'cohort','usable','negative','zero','positive','median','Wplus','p'})]];
        for rat=unique(r.rat)'
            y = r.effect(r.rat==rat & isfinite(r.effect));
            rats = [rats;[k table(cohort,rat,numel(y),mean(y),median(y), ...
                'VariableNames',{'cohort','rat','usable','mean','median'})]];
        end
    end
    family = rows.analysis~=12 & isfinite(rows.p);
    assert(nnz(family)==51);
    [rows.bh51,rows.holm51] = adjust(rows.p,family);
    [rows.bh_all,rows.holm_all] = adjust(rows.p,isfinite(rows.p));
    fprintf('%d sessions: %d tests, %d nominal, %d BH, %d Holm\n',cohort, ...
        nnz(isfinite(rows.p)),nnz(rows.p<.05),nnz(rows.bh_all<.05),nnz(rows.holm_all<.05));
    stats = [stats;rows];
end
writetable(stats,fullfile(out,'wilcoxon.csv'));
writetable(rats,fullfile(out,'effects_by_rat.csv'));
fprintf('PASS matched legacy rows %d, maximum difference %.4g\n',height(legacy),max(abs(d),[],'omitnan'));
end

function data = collect(matched,series)
% Extract only genuine contrasts, excluding QC, marginal PPC and rotation P.
t = readtable(fullfile(matched,'session_summary.csv'),'TextType','string');
data = table();
fields = ["spike_difference_hz_per_unit","spike_pre50_difference_hz_per_unit", ...
    "spike_post50_difference_hz_per_unit","pyr_difference_hz_per_unit","int_difference_hz_per_unit", ...
    "lfp_low_db","lfp_ripple_db","outer_ccg_before_difference_hz","outer_ccg_after_difference_hz"];
numbers = [2 2 2 2 2 3 3 4 4];
names = {'analysis','group','metric','session','rat','effect'};
for j=1:numel(fields)
    data = [data;table(repmat(numbers(j),height(t),1),t.group,repmat(fields(j),height(t),1), ...
        t.level,t.rat,t.(fields(j)),'VariableNames',names)];
end
for j=1:8
    paths = dir(fullfile(series,sprintf('%02d_*',j),'sessions.csv'));
    assert(isscalar(paths));
    r = readtable(fullfile(paths.folder,paths.name),'TextType','string');
    r = r(~ismember(r.metric,["negative_segment_fraction","actual_ppc","pseudo_ppc","session_rotation_p"]),:);
    data = [data;table(repmat(j+4,height(r),1),repmat("overall",height(r),1), ...
        r.metric,r.session,r.rat,r.estimate,'VariableNames',names)];
end
end

function [w,p] = exact_rank(x)
% Double midranks and enumerate all sign assignments, dropping numerical zeros.
x = x(x~=0);
w = NaN;
p = NaN;
if numel(x)<2, return; end
[~,order] = sort(abs(x));
x = x(order);
r = zeros(size(x));
first = 1;
while first<=numel(x)
    last = find(abs(x)<=abs(x(first))+1e-12,1,'last');
    r(first:last) = first+last;
    first = last+1;
end
w = sum(r(x>0))/2;
sums = 0;
for k=1:numel(r)
    sums = [sums;sums+r(k)];
end
p = mean(abs(2*sums-sum(r))>=abs(4*w-sum(r)));
end

function [bh,holm] = adjust(p,valid)
% Correct a specified family in sorted order, then restore its original order.
bh = nan(size(p));
holm = bh;
ix = find(valid);
[raw,idx] = sort(p(ix));
m = numel(raw);
bh(ix(idx)) = min(1,flipud(cummin(flipud(raw.*m./(1:m)'))));
holm(ix(idx)) = min(1,cummax(raw.*(m:-1:1)'));
end
