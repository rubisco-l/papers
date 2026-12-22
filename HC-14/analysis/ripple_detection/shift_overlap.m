function shift_overlap()
% State/epoch-restricted circular shift. Uses MT19937; RNG stream differs from
% historical NumPy PCG64, so exact permutation rows cannot be reproduced.
% Both event types must fit in a single continuous unmasked state segment.
cfg=matlab_analysis_config();assert(~isempty(cfg.output)&&~isfolder(cfg.output)&&isfolder(cfg.data_root));mkdir(cfg.output);diary(fullfile(cfg.output,'run.log'));cleanup=onCleanup(@()diary('off'));rng(cfg.rng_seed,'twister');records=table();details=table();nullRows=table();inputs={cfg.overlap_manifest};
for si=1:numel(cfg.coripple_sessions)
 s=cfg.coripple_sessions{si};d=fullfile(cfg.coripple_run,s);inputs=[inputs;{cfg.overlap_state_files{si};fullfile(cfg.data_root,s(1:5),s,[s '.cat.evt']);fullfile(d,'HPC_parameters.json');fullfile(d,'BLA_parameters.json');fullfile(d,'HPC_artifact_intervals.csv');fullfile(d,'BLA_artifact_intervals.csv')}];st=readtable(cfg.overlap_state_files{si});hp=jsondecode(fileread(fullfile(d,'HPC_parameters.json')));bp=jsondecode(fileread(fullfile(d,'BLA_parameters.json')));assert(isequal(hp.intervals,bp.intervals));epochs=hp.intervals;periods=period_labels(fullfile(cfg.data_root,s(1:5),s,[s '.cat.evt']),epochs);mh=readtable(fullfile(d,'HPC_artifact_intervals.csv'));mb=readtable(fullfile(d,'BLA_artifact_intervals.csv'));masks=merge_intervals_matlab([[mh.start_s mh.stop_s];[mb.start_s mb.stop_s]]);
 for bi=1:numel(cfg.overlap_baselines)
  base=cfg.overlap_baselines{bi};inputs=[inputs;{fullfile(d,['HPC_' base '_events.csv']);fullfile(d,['BLA_' base '_events.csv'])}];H=readtable(fullfile(d,['HPC_' base '_events.csv']));B=readtable(fullfile(d,['BLA_' base '_events.csv']));parts=cell(size(epochs,1),2);
  for ep=1:size(epochs,1)
   for stidx=1:2
    state=[3 5];state=state(stidx);segs=state_segments(st,epochs(ep,:),state,masks);[h,cum]=compress_events(H,ep,segs);[b,cum2]=compress_events(B,ep,segs);assert(isequal(cum,cum2));T=cum(end);obs=count_pairs(h,b,.025);valid=T>2*cfg.min_shift_s;null=zeros(cfg.n_shifts,1);retained=zeros(cfg.n_shifts,1);
    if valid
     offsets=cfg.min_shift_s+rand(cfg.n_shifts,1)*(T-2*cfg.min_shift_s);for i=1:cfg.n_shifts,bs=shift_events(b,cum,offsets(i));retained(i)=size(bs,1);null(i)=count_pairs(h,bs,.025);end
    end
    parts{ep,stidx}=struct('T',T,'observed',obs,'h',size(h,1),'b',size(b,1),'valid',valid,'null',null,'retained',retained);mu=NaN;if valid,mu=mean(retained);end;details=[details;table(string(s),string(base),ep,string(periods{ep}),state,T,size(h,1),size(b,1),obs,size(segs,1),valid,mu,'VariableNames',{'session','baseline','epoch','period','state','clean_seconds','hpc','bla','observed','segments','null_valid','shifted_bla_mean'})];
   end
  end
  for period={'pre','post'}
   for stage={'NREM','REM','sleep'}
    ix=1:2;if strcmp(stage{1},'NREM'),ix=1;elseif strcmp(stage{1},'REM'),ix=2;end;subset={};for ep=1:size(epochs,1),if strcmp(periods{ep},period{1}),for stidx=ix,subset{end+1}=parts{ep,stidx};end,end,end;assert(~isempty(subset));duration=sum(cellfun(@(x)x.T,subset));h=sum(cellfun(@(x)x.h,subset));b=sum(cellfun(@(x)x.b,subset));obs=sum(cellfun(@(x)x.observed,subset));valid=all(cellfun(@(x)x.valid,subset));null=zeros(cfg.n_shifts,1);ret=0;for k=1:numel(subset),null=null+subset{k}.null;if valid,ret=ret+mean(subset{k}.retained);end,end
    mu=NaN;p95=NaN;prob=NaN;if valid,mu=mean(null);p95=linear_quantile(null,.95);prob=(1+sum(null>=obs))/(1+cfg.n_shifts);end;rate=NaN;hf=NaN;bf=NaN;if duration>0,rate=obs*3600/duration;end;if h>0,hf=obs/h;end;if b>0,bf=obs/b;end;if ~valid,ret=NaN;end
    row=table(string(s),string(base),string(period{1}),string(stage{1}),duration/3600,h,b,obs,rate,hf,bf,mu,p95,prob,ret,'VariableNames',{'session','baseline','period','stage','clean_hours','hpc_events','bla_events','observed_pairs','pairs_per_hour','hpc_fraction','bla_fraction','null_mean','null_p95','p_one_sided','null_mean_bla_retained'});records=[records;row];
    if valid,N=cfg.n_shifts;z=table(repmat(string(s),N,1),repmat(string(base),N,1),repmat(string(period{1}),N,1),repmat(string(stage{1}),N,1),(1:N)',null,'VariableNames',{'session','baseline','period','stage','iteration','pairs'});nullRows=[nullRows;z];end
   end
  end
 end
 fprintf('%s complete\n',s);
end
writetable(records,fullfile(cfg.output,'summary.csv'));writetable(details,fullfile(cfg.output,'domain_details.csv'));writetable(nullRows,fullfile(cfg.output,'null_counts.csv'));here=fileparts(mfilename('fullpath'));code={fullfile(here,'shift_overlap.m');fullfile(here,'match_overlap.m');fullfile(here,'merge_intervals_matlab.m');fullfile(here,'matlab_analysis_config.m');fullfile(here,'analysis_provenance.m');fullfile(here,'file_sha256.m')};analysis_provenance(cfg.output,cfg,inputs,code,'MATLAB twister / MT19937 differs from NumPy PCG64; compressed-state stationarity, seam loss, unvalidated states and BLA; no causal inference');
end
function segs=state_segments(st,epoch,state,masks)
q=st(st.buz_state==state & st.end_s>epoch(1)&st.start_s<epoch(2),:);a=max(q.start_s,epoch(1));b=min(q.end_s,epoch(2));good=merge_intervals_matlab([a b]);segs=zeros(0,2);for i=1:size(good,1),pos=good(i,1);stop=good(i,2);for j=1:size(masks,1),l=masks(j,1);r=masks(j,2);if r<=pos,continue,end;if l>=stop,break,end;if l>pos,segs(end+1,:)=[pos min(l,stop)];end;pos=max(pos,r);if pos>=stop,break,end,end;if pos<stop,segs(end+1,:)=[pos stop];end,end
end
function [out,cum]=compress_events(E,ep,segs)
E=E(E.epoch==ep,:);cum=[0;cumsum(diff(segs,1,2))];out=zeros(0,3);if isempty(segs),return,end;idx=discretize(E.start_s,[segs(:,1);Inf]);valid=~isnan(idx);idx(~valid)=1;valid=valid&E.stop_s<=segs(idx,2)+1e-9;out=[cum(idx(valid))+E.start_s(valid)-segs(idx(valid),1),cum(idx(valid))+E.stop_s(valid)-segs(idx(valid),1),idx(valid)];out=sortrows(out,1);
end
function n=count_pairs(h,b,threshold)
n=0;for seg=intersect(unique(h(:,3)),unique(b(:,3)))',hh=h(h(:,3)==seg,1:2);bb=b(b(:,3)==seg,1:2);p=match_overlap(hh,bb,threshold);n=n+size(p,1);end
end
function ret=shift_events(b,cum,offset)
ret=zeros(0,3);if isempty(b),return,end;total=cum(end);start=mod(b(:,1)+offset,total);stop=start+b(:,2)-b(:,1);idx=discretize(start,[cum(1:end-1);Inf]);valid=~isnan(idx);idx(~valid)=1;valid=valid & stop<=total+1e-9 & stop<=cum(idx+1)+1e-9;ret=sortrows([start(valid),stop(valid),idx(valid)],1);
end
function periods=period_labels(file,epochs)
f=fopen(file);assert(f>=0);c=onCleanup(@()fclose(f));v=textscan(f,'%f %[^\n]');t=v{1}/1000;names=lower(string(v{2}));assert(mod(numel(t),2)==0);assert(all(contains(names(1:2:end),'beginning'))&&all(contains(names(2:2:end),'end')));labels=names(1:2:end);l=t(1:2:end);r=t(2:2:end);main=contains(labels,'-run')&~contains(labels,'-prerun')&~contains(labels,'-postrun');for i=find(main)',main(i)=any(epochs(:,2)<=l(i)+1e-5)&&any(epochs(:,1)>=r(i)-1e-5);end;run=find(main);assert(numel(run)==1);periods=cell(size(epochs,1),1);for i=1:size(epochs,1),k=find(abs(l-epochs(i,1))<1e-5 & abs(r-epochs(i,2))<1e-5);assert(numel(k)==1&&contains(labels(k),'sleep'));if epochs(i,2)<=l(run)+1e-5,periods{i}='pre';elseif epochs(i,1)>=r(run)-1e-5,periods{i}='post';else,error('Sleep overlaps run');end;assert(~(contains(labels(k),'presleep')&&~strcmp(periods{i},'pre'))&&~(contains(labels(k),'postsleep')&&~strcmp(periods{i},'post')));end
end

function v=linear_quantile(x,p)
% NumPy percentile default linear interpolation (type 7).
x=sort(x(:));h=1+(numel(x)-1)*p;i=floor(h);j=ceil(h);v=x(i)+(h-i)*(x(j)-x(i));
end
