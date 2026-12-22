function run_pooled_peak_cooccurrence(output,dataRoot)
arguments
    output (1,1) string
    dataRoot (1,1) string = ""
end
% Whole-NREM analysis of the original and supplemental dual-region sessions.
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(fileparts(here)));
base = fullfile(root,'result','ripple_detection');
batches = ["nrem_selection_detection_nine_20261203_01","buz_nrem_extension_20261211_02";
           "fma_nrem_selection_nine_20261203_01","fma_nrem_extension_20261211_02"];
windows = [50 100 150]; margin = .75; minShift = 30; nShifts = 1000; seed = 20261212;
assert(~isfolder(output) && ~isfile(output));
periods = "All";
if strlength(dataRoot)>0
    assert(isfolder(dataRoot));
    periods = ["Pre","Post"];
end
nPeriods = numel(periods);
mkdir(output);
for method = 1:2
    labels = ["Buzcode","FMAToolbox"];
    out = fullfile(output,labels(method)); mkdir(out);
    rng(seed,'twister');
    sessions = table(); pairs = table(); epochTable = table();
    nullCounts = zeros(nShifts,3,3,nPeriods);
    nullDen = zeros(nPeriods,2); nullObserved = zeros(3,3,nPeriods);
    inputs = {}; used = strings(0,1); excluded = strings(0,1);
    for batch = batches(method,:)
        source = fullfile(base,batch,'detection_provenance.json');
        cfg = jsondecode(fileread(source)); cfg = cfg.config;
        inputs{end+1} = char(source);
        for si = 1:numel(cfg.sessions)
            session = string(cfg.sessions{si});
            folder = fullfile(base,batch,session);
            eventFiles = fullfile(folder,["HPC_epoch_events.csv","BLA_epoch_events.csv"]);
            if ~isfile(eventFiles(2))
                excluded(end+1) = session; continue
            end
            assert(~ismember(session,used)); used(end+1) = session;
            paramFiles = fullfile(folder,["HPC_parameters.json","BLA_parameters.json"]);
            maskFiles = fullfile(folder,["HPC_artifact_intervals.csv","BLA_artifact_intervals.csv"]);
            stateFile = cfg.state_files{si};
            inputs = [inputs cellstr([eventFiles paramFiles maskFiles string(stateFile)])];
            hp = jsondecode(fileread(paramFiles(1)));
            bp = jsondecode(fileread(paramFiles(2)));
            assert(isequal(hp.intervals,bp.intervals));
            epochPeriod = ones(size(hp.intervals,1),1);
            if nPeriods==2
                cat = fullfile(dataRoot,extractBefore(session,"-"),session,session+".cat.evt");
                [epochPeriod,run] = main_run_periods(cat,hp.intervals);
                inputs{end+1} = char(cat);
                epochTable = [epochTable; table(repmat(session,numel(epochPeriod),1), ...
                    (1:numel(epochPeriod))',periods(epochPeriod)',hp.intervals(:,1), ...
                    hp.intervals(:,2),repmat(run(1),numel(epochPeriod),1), ...
                    repmat(run(2),numel(epochPeriod),1),'VariableNames', ...
                    {'session','epoch','period','start_s','end_s','run_start_s','run_end_s'})];
            end
            masks = zeros(0,2);
            for file = maskFiles
                t = readtable(file);
                masks = [masks; t.start_s t.stop_s];
            end
            masks = merge_intervals_matlab(masks);
            st = readtable(stateFile);
            h = readtable(eventFiles(1)); b = readtable(eventFiles(2));
            den = zeros(nPeriods,2); count = zeros(3,3,nPeriods); omitted = zeros(nPeriods,2);
            sessionNull = zeros(nShifts,3,3,nPeriods); sessionMatched = zeros(3,3,nPeriods);
            for ep = 1:size(hp.intervals,1)
                period = epochPeriod(ep);
                seg = clean_segments(st,hp.intervals(ep,:),masks,margin);
                cum = [0;cumsum(diff(seg,1,2))];
                [ht,hc,hi] = eligible(h,ep,seg,cum);
                [bt,bc,bi] = eligible(b,ep,seg,cum);
                epochDen = [numel(ht),numel(bt)]; den(period,:) = den(period,:) + epochDen;
                % Both regions share the epoch's acquisition grid.
                fs = hp.sample_rate;
                assert(fs==bp.sample_rate);
                origin = hp.intervals(ep,1);
                hGrid = (h.peak_s(hi)-origin)*fs;
                bGrid = (b.peak_s(bi)-origin)*fs;
                assert(all(abs(hGrid-round(hGrid))<1e-6) && all(abs(bGrid-round(bGrid))<1e-6));
                [actual,hpair,bpair] = count_hits(round(hGrid),round(bGrid),floor(windows*fs/1000));
                count(:,:,period) = count(:,:,period) + actual;
                if ~isempty(hpair)
                    lag = 1000*(round(bGrid(bpair))-round(hGrid(hpair)))/fs;
                    assert(all(abs(lag)<=max(windows)+1e-7));
                    pairs = [pairs; table(repmat(session,numel(lag),1),repmat(ep,numel(lag),1), ...
                        hi(hpair),bi(bpair),lag,repmat(periods(period),numel(lag),1), ...
                        'VariableNames',{'session','epoch','hpc_id','bla_id','lag_ms','period'})];
                end
                if cum(end) <= 2*minShift && all(epochDen>0)
                    omitted(period,:) = omitted(period,:) + epochDen; continue
                end
                sessionMatched(:,:,period) = sessionMatched(:,:,period) + actual;
                if any(epochDen==0), continue, end
                offsets = minShift + rand(nShifts,1)*(cum(end)-2*minShift);
                for iter = 1:nShifts
                    moved = mod(bc+offsets(iter),cum(end));
                    part = discretize(moved,[cum(1:end-1);Inf]);
                    shifted = sort(moved+2*(part-1));
                    hits = count_hits(ht,shifted,windows/1000);
                    sessionNull(iter,:,:,period) = sessionNull(iter,:,:,period) + reshape(hits,1,3,3);
                end
            end
            nullCounts = nullCounts + sessionNull;
            nullObserved = nullObserved + sessionMatched;
            nullDen = nullDen + den-omitted;
            for period = 1:nPeriods
                rows = table(repmat(session,3,1),repmat(batch,3,1),windows', ...
                    repmat(periods(period),3,1),repmat(den(period,1),3,1), ...
                    repmat(den(period,2),3,1),count(:,1,period),count(:,2,period), ...
                    count(:,3,period),repmat(omitted(period,1),3,1),repmat(omitted(period,2),3,1), ...
                    'VariableNames',{'session','batch','half_window_ms','period','hpc_eligible', ...
                    'bla_eligible','hpc_with_bla','bla_with_hpc','all_pairs', ...
                    'hpc_omitted_from_null','bla_omitted_from_null'});
                rows.hpc_pct = 100*rows.hpc_with_bla./rows.hpc_eligible;
                rows.bla_pct = 100*rows.bla_with_hpc./rows.bla_eligible;
                rows = add_null_stats(rows,sessionNull(:,:,:,period),sessionMatched(:,:,period),den(period,:)-omitted(period,:));
                sessions = [sessions; rows];
            end
            fprintf('%s %s complete\n',labels(method),session);
        end
    end
    assert(numel(used)==18 && numel(excluded)==3);
    totals = table(); draws = table();
    columns = "w"+string(repmat(windows,1,3))+"_"+repelem(["hpc","bla","pairs"],3);
    pairs.hpc_first = pairs.lag_ms>1e-9;
    pairs.bla_first = pairs.lag_ms< -1e-9;
    for period = 1:nPeriods
        q = sessions(sessions.period==periods(period),:);
        t = groupsummary(q,'half_window_ms','sum',{'hpc_eligible','bla_eligible','hpc_with_bla','bla_with_hpc','all_pairs'});
        t.period = repmat(periods(period),height(t),1);
        t.hpc_pct = 100*t.sum_hpc_with_bla./t.sum_hpc_eligible;
        t.bla_pct = 100*t.sum_bla_with_hpc./t.sum_bla_eligible;
        t = add_null_stats(t,nullCounts(:,:,:,period),nullObserved(:,:,period),nullDen(period,:));
        for w = 1:numel(windows)
            assert(nnz(pairs.period==periods(period) & abs(pairs.lag_ms)<=windows(w)+1e-7)==t.sum_all_pairs(w));
        end
        totals = [totals; t];
        distribution = array2table(reshape(nullCounts(:,:,:,period),nShifts,[]),'VariableNames',columns);
        if nPeriods>1
            distribution.period = repmat(periods(period),nShifts,1);
            distribution.iteration = (1:nShifts)';
        end
        draws = [draws; distribution];
    end
    writetable(sessions,fullfile(out,'session_summary.csv'));
    writetable(totals,fullfile(out,'totals.csv'));
    writetable(pairs,fullfile(out,'pairs.csv'));
    writetable(draws,fullfile(out,'shift_counts.csv'));
    if nPeriods>1, writetable(epochTable,fullfile(out,'epoch_periods.csv')); end
    settings = struct('method',labels(method),'windows_ms',windows,'n_shifts',nShifts,'seed',seed, ...
        'periods',periods,'data_root',dataRoot,'clean_margin_s',margin,'minimum_shift_s',minShift,'sessions',used,'excluded_missing_bla',excluded);
    analysis_provenance(char(out),settings,inputs,{[mfilename('fullpath') '.m'], ...
        which('merge_intervals_matlab'),which('analysis_provenance'),which('file_sha256')}, ...
        'Whole NREM, fixed eligible peaks, same continuous clean segment, BLA circular shifts per sleep epoch. Reported p values are upper-tail and unadjusted.');
end
end

function t = add_null_stats(t,counts,matched,den)
metrics = ["hpc_pct","bla_pct","all_pairs"];
scales = [100./den 1];
for k = 1:3
    v = counts(:,:,k);
    key = metrics(k);
    t.(key+"_matched_observed") = matched(:,k)*scales(k);
    t.(key+"_shift_mean") = mean(v,1)'*scales(k);
    t.(key+"_shift_low") = quantile(v,.025,1)'*scales(k);
    t.(key+"_shift_high") = quantile(v,.975,1)'*scales(k);
    p = (1+sum(v>=matched(:,k)',1))'/(1+size(v,1));
    if (k<=2 && den(k)==0) || (k==3 && any(den==0)), p(:)=NaN; end
    t.(key+"_p_upper") = p;
end
t.null_hpc_eligible = repmat(den(1),height(t),1);
t.null_bla_eligible = repmat(den(2),height(t),1);
end

function [period,run] = main_run_periods(file,epochs)
fid = fopen(file); assert(fid>=0,"Missing epoch labels: %s",file);
cleanup = onCleanup(@()fclose(fid));
v = textscan(fid,'%f %[^\n]');
time = v{1}/1000; names = lower(string(v{2}));
assert(mod(numel(time),2)==0);
assert(all(startsWith(names(1:2:end),"beginning")) && all(startsWith(names(2:2:end),"end")));
a = time(1:2:end); b = time(2:2:end);
name = strtrim(names(1:2:end));
tol = 1e-5;
candidate = find(endsWith(name,"-run") & a>=min(epochs(:,2))-tol & b<=max(epochs(:,1))+tol);
assert(isscalar(candidate),"Expected one run separating sleep epochs in %s",file);
run = [a(candidate) b(candidate)];
period = zeros(size(epochs,1),1);
for e = 1:size(epochs,1)
    ix = find(abs(a-epochs(e,1))<tol & abs(b-epochs(e,2))<tol);
    assert(isscalar(ix) && endsWith(name(ix),"sleep"),"Unmatched sleep epoch: %s",file);
    if epochs(e,2)<=run(1)+tol
        assert(~endsWith(name(ix),"postsleep")); period(e)=1;
    elseif epochs(e,1)>=run(2)-tol
        assert(~endsWith(name(ix),"presleep")); period(e)=2;
    else
        error("Sleep epoch overlaps main run: %s",file);
    end
end
assert(all(ismember([1 2],period)));
end

function seg = clean_segments(st,epoch,masks,margin)
q = st.buz_state==3 & st.start_s<epoch(2) & st.end_s>epoch(1);
seg = merge_intervals_matlab([max(st.start_s(q),epoch(1)) min(st.end_s(q),epoch(2))]);
for m = masks'
    hit = seg(:,1)<m(2) & seg(:,2)>m(1);
    cut = seg(hit,:);
    seg = [seg(~hit,:);cut(:,1) min(cut(:,2),m(1));max(cut(:,1),m(2)) cut(:,2)];
    seg = seg(diff(seg,1,2)>0,:);
end
seg = sortrows(seg(diff(seg,1,2)>2*margin,:));
seg = seg+[margin -margin];
end

function [separated,compressed,ids] = eligible(events,ep,seg,cum)
separated = zeros(0,1); compressed = separated; ids = separated;
if isempty(seg), return, end
ids = find(events.epoch==ep);
t = events.peak_s(ids);
part = discretize(t,[seg(:,1);Inf]);
ok = ~isnan(part); part(~ok)=1;
ok = ok & t<=seg(part,2)+1e-12;
part = part(ok); ids = ids(ok);
compressed = cum(part)+t(ok)-seg(part,1);
% A synthetic two-second gap prevents matches across clean segments.
[separated,order] = sort(compressed+2*(part-1));
compressed = compressed(order); ids = ids(order);
end

function [counts,hi,bi] = count_hits(h,b,windows)
counts=zeros(numel(windows),3); hi=[]; bi=[];
if isempty(h)||isempty(b), return, end
for w=1:numel(windows)
    tol=windows(w);
    [lo,upper] = bounds(h,b,tol);
    [reverseLo,reverseUpper] = bounds(b,h,tol);
    counts(w,:) = [nnz(upper>lo),nnz(reverseUpper>reverseLo),sum(upper-lo)];
end
if nargout>1
    hi=repelem(find(upper>lo),upper(upper>lo)-lo(upper>lo));
    range=arrayfun(@(a,z)(a+1:z)',lo(upper>lo),upper(upper>lo),'UniformOutput',false);
    bi=vertcat(range{:}); hi=hi(:);
end
end

function [lo,hi] = bounds(query,sorted,w)
[u,~,group] = unique(sorted,'sorted');
prefix = [0;cumsum(accumarray(group,1))];
edges = [-Inf;u;Inf];
lo=prefix(discretize(query-w-1e-12,edges,'IncludedEdge','right'));
hi=prefix(discretize(query+w+1e-12,edges));
end
