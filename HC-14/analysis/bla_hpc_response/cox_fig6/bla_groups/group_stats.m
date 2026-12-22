function group_stats()
% Summarize all maps; run paired tests with rats and sessions as separate units.
[cfg,m] = group_config();
out = cfg.output;
cfg.events = unique(m.event_root);
diary(fullfile(out,'statistics.log'));
finish = onCleanup(@() diary('off'));
metrics = ["erp_rms","power_low","power_high","itpc_low","itpc_high"];
extra = ["ppc_low","ppc_high","high_post_pre"];
counts = table();
results = table();
sources = {cfg.manifest;fullfile(out,'input.json');fullfile(out,'input_sha256.csv')};
for j=1:height(m)
    s = m.session(j);
    mapfile = fullfile(out,'maps',s+".mat");
    eventfile = fullfile(out,'events',s+".csv");
    sources = [sources;{char(mapfile);char(eventfile)}];
    for i=[1 3 4]
        sources{end+1,1} = char(fullfile(cfg.reference,cfg.methods(i),s+"_BLA_to_HPC.mat"));
    end
    d = load(mapfile);
    e = readtable(eventfile,'TextType','string','Delimiter',',');
    assert(d.session==s && all(d.N==sum(e.group==cfg.groups,1)));
    assert(all(d.errors<1e-6) && sum(d.N)+d.ambiguous==height(e));
    use = d.n_equal>=cfg.min_trials;
    rec = table(s,m.rat(j),height(e),d.N(1),d.N(2),d.N(3),d.ambiguous,d.n_equal,use, ...
        d.flagged,nnz(e.neighbors>1),nnz(e.group~=e.trough_group),max(d.errors), ...
        'VariableNames',{'session','rat','total','isolated','BLA_first','HPC_first', ...
        'ambiguous','n_equal','primary','flagged','multiple_hpc','trough_disagreements','max_error'});
    counts = [counts;rec];
    near = abs(d.tf_ms)<=cfg.roi_ms;
    left = d.tf_ms>=-cfg.gate_ms & d.tf_ms<0;
    right = d.tf_ms>0 & d.tf_ms<=cfg.gate_ms;
    for g=1:3
        row = rec(:,{'session','rat','n_equal','primary','flagged'});
        row.group = cfg.groups(g);
        row.events = d.N(g);
        row.lag_ms = median(e.lag_ms(e.group==cfg.groups(g)),'omitnan');
        row.erp_mean_all = mean(d.erp(g,abs(d.erp_ms)<=cfg.roi_ms));
        row.erp_rms = d.erp_rms(g);
        row.erp_rms_all = sqrt(mean(d.erp(g,abs(d.erp_ms)<=cfg.roi_ms).^2));
        for b=1:2
            band = d.freq>=cfg.bands(b,1) & d.freq<=cfg.bands(b,2)+1e-8;
            tags = ["low","high"];
            tag = tags(b);
            row.("power_"+tag) = mean(d.power_equal(g,band,near),'all');
            row.("power_all_"+tag) = mean(d.power(g,band,near),'all');
            row.("itpc_"+tag) = mean(d.itpc_equal(g,band,near),'all');
            row.("itpc_all_"+tag) = mean(d.itpc(g,band,near),'all');
            row.("ppc_"+tag) = mean(d.ppc(g,band,near),'all');
        end
        % The high band is the final band in the loop above.
        row.high_post_pre = mean(d.power_equal(g,band,right),'all')-mean(d.power_equal(g,band,left),'all');
        row.high_pre = mean(d.power_equal(g,band,left),'all');
        row.high_post = mean(d.power_equal(g,band,right),'all');
        results = [results;row];
    end
end
writetable(counts,fullfile(out,'counts.csv'));
writetable(results,fullfile(out,'session_metrics.csv'));
omni = table(); pairs = table(); summaries = table();
for which=["primary","unflagged","min2","min5","min20","all"]
    keep = counts.primary;
    families = ["main","secondary"];
    if which=="all"
        keep = true(height(counts),1);
        families = "all_trials";
    end
    if which=="unflagged", keep = keep & ~counts.flagged; end
    if startsWith(which,"min"), keep = counts.n_equal>=str2double(extractAfter(which,3)); end
    rat = counts.rat(keep);
    rats = unique(rat);
    if isempty(rat), continue; end
    for family=families
        cols = metrics;
        if family=="secondary", cols = extra; end
        if family=="all_trials"
            cols = ["erp_mean_all","power_all_low","power_all_high"];
        end
        x = zeros(nnz(keep),3,numel(cols));
        for g=1:3
            tab = results(results.group==cfg.groups(g),:);
            x(:,g,:) = tab{keep,cellstr(cols)};
        end
        assert(all(isfinite(x),'all'));
        y = nan(numel(rats),3,numel(cols));
        for k=1:numel(rats)
            y(k,:,:) = mean(x(rat==rats(k),:,:),1);
        end
        for unit=["rat","session"]
            a = y;
            if unit=="session", a = x; end
            [ot,pt] = paired_tests(a,cols,cfg.groups,unit,which,family);
            omni = [omni;ot];
            pairs = [pairs;pt];
        end
        for k=1:numel(cols)
            for g=1:3
                for label=[rats',"equal_rats","all_sessions"]
                    if label=="equal_rats"
                        v = y(:,g,k);
                    elseif label=="all_sessions"
                        v = x(:,g,k);
                    else
                        v = x(rat==label,g,k);
                    end
                    rec = table(which,label,cols(k),cfg.groups(g),numel(v),mean(v),median(v), ...
                        std(v),'VariableNames',{'subset','unit','metric','group','n','average','median','sd'});
                    summaries = [summaries;rec];
                end
            end
        end
    end
end
writetable(summaries,fullfile(out,'summaries.csv'));
writetable(omni,fullfile(out,'omnibus.csv'));
writetable(pairs,fullfile(out,'pairwise.csv'));
cfg.main_metrics = metrics;
cfg.secondary_metrics = extra;
files = dir(fullfile(cfg.here,'bla_groups','*.m'));
analysis_provenance(out,cfg,sources,fullfile({files.folder}',{files.name}'), ...
    'Exact within-unit Friedman and sign-flip tests. Holm by family, subset and unit.','stats');
fprintf('PASS %d session triplets, %d primary, %d eligible events, %d ties\n', ...
    height(counts),nnz(counts.primary),sum(counts.total),sum(counts.ambiguous));
disp(omni(omni.subset=="primary",:));
end

function [ot,pt] = paired_tests(a,cols,labels,unit,subset,family)
% Within each unit, test three groups and all paired differences (first minus second).
n = size(a,1);
ot = table(); pt = table();
combos = [2 1;3 1;2 3];
assert(n<=20,'Exact sign enumeration limited to 20 units.');
signs = 2*double(dec2bin(0:2^n-1,n)-'0')-1;
for j=1:numel(cols)
    metric = cols(j);
    v = a(:,:,j);
    [Q,p] = exact_friedman(v);
    ot = [ot;table(subset,unit,family,metric,n,Q,p)];
    for k=1:3
        ids = combos(k,:);
        delta = v(:,ids(1))-v(:,ids(2));
        perm = abs(signs*delta);
        p = mean(perm>=abs(sum(delta))-1e-12);
        first = labels(ids(1)); second = labels(ids(2));
        mean_diff = mean(delta); median_diff = median(delta);
        positive = nnz(delta>0); negative = nnz(delta<0);
        pt = [pt;table(subset,unit,family,metric,first,second,n,mean_diff,median_diff,positive,negative,p)];
    end
end
ot.holm = holm(ot.p);
pt.holm = holm(pt.p);
end

function [Q,p] = exact_friedman(v)
% Convolve the six within-block rank permutations; the third rank sum is implicit.
n = size(v,1);
ranks = zeros(n,3);
dist = 1;
for k=1:n
    ranks(k,:) = 2*(tiedrank(v(k,:))-2);
    perm = perms(ranks(k,:));
    kernel = accumarray(perm(:,1:2)+3,1,[5 5]);
    dist = conv2(dist,kernel);
end
obs = sum(sum(ranks,1).^2);
den = sum(ranks.^2,'all');
if den==0, Q=0; p=1; return; end
Q = 2*obs/den;
[u,w] = ndgrid(-2*n:2*n);
p = sum(dist(u.^2+w.^2+(u+w).^2>=obs))/sum(dist,'all');
end

function adjusted = holm(p)
% Return monotone Holm step-down probabilities in the original order.
[sorted,ord] = sort(p);
adjusted = zeros(size(p));
adjusted(ord) = min(1,cummax(sorted.*(numel(p):-1:1)'));
end
