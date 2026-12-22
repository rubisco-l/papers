function run_peak_cooccurrence()
% Peaks in the same clean NREM segment; directional fraction, not one-to-one.
% Circularly shift BLA peaks on compressed eligible time; sample counts fixed.
cfg=config();mkdir(cfg.output);diary(fullfile(cfg.output,'run.log'));cleanup=onCleanup(@()diary('off'));rng(cfg.seed,'twister');m=readtable(cfg.manifest,'Delimiter',',','TextType','string');inputs={cfg.manifest};summary=table();detail=table();nulltable=table();events=table();
for si=1:height(m)
 s=char(m.session(si));d=fullfile(cfg.input_run,s);sp=char(m.states_file(si));if ~startsWith(sp,filesep),sp=fullfile(cfg.root,sp);end;st=readtable(sp);hp=fullfile(d,'HPC_parameters.json');bp=fullfile(d,'BLA_parameters.json');hpar=jsondecode(fileread(hp));bpar=jsondecode(fileread(bp));assert(isequal(hpar.intervals,bpar.intervals));epochs=hpar.intervals;cat=fullfile(cfg.data_root,s(1:5),s,[s '.cat.evt']);period=period_labels(cat,epochs);
 hm=fullfile(d,'HPC_artifact_intervals.csv');bm=fullfile(d,'BLA_artifact_intervals.csv');mh=readtable(hm);mb=readtable(bm);masks=merge_intervals_matlab([[mh.start_s mh.stop_s];[mb.start_s mb.stop_s]]);hf=fullfile(d,'HPC_epoch_events.csv');bf=fullfile(d,'BLA_epoch_events.csv');H=readtable(hf);B=readtable(bf);H.id=(1:height(H))';B.id=(1:height(B))';inputs=[inputs;{sp;hp;bp;cat;hm;bm;hf;bf}];parts=cell(size(epochs,1),1);
 for ep=1:size(epochs,1)
  seg=state_segments(st,epochs(ep,:),masks,cfg.clean_margin_s);[h,hi,cum]=peaks(H,ep,seg);[b,bi,cum2]=peaks(B,ep,seg);assert(isequal(cum,cum2));T=cum(end);obsH=near(h(:,1),b(:,1),cfg.window_ms/1000);obsB=near(b(:,1),h(:,1),cfg.window_ms/1000);nh=sum(obsH,1);nb=sum(obsB,1);valid=T>2*cfg.minimum_shift_s;nullH=zeros(cfg.n_shifts,3);nullB=zeros(cfg.n_shifts,3);
  if valid
   offsets=cfg.minimum_shift_s+rand(cfg.n_shifts,1)*(T-2*cfg.minimum_shift_s);
   for k=1:cfg.n_shifts
    bs=mod(b(:,2)+offsets(k),T);idx=discretize(bs,[cum(1:end-1);Inf]);shifted=sort(bs+2*(idx-1));nullH(k,:)=sum(near(h(:,1),shifted,cfg.window_ms/1000),1);nullB(k,:)=sum(near(shifted,h(:,1),cfg.window_ms/1000),1);
   end
  end
  parts{ep}=struct('h',size(h,1),'b',size(b,1),'nh',nh,'nb',nb,'nullH',nullH,'nullB',nullB,'valid',valid);detail=[detail;table(string(s),ep,string(period{ep}),T,size(seg,1),size(h,1),size(b,1),valid,'VariableNames',{'session','epoch','period','eligible_seconds','eligible_segments','hpc','bla','null_valid'})];
  for ri=1:2
   if ri==1,id=hi;flags=obsH;region="HPC";else,id=bi;flags=obsB;region="BLA";end
   z=table(repmat(string(s),numel(id),1),repmat(ep,numel(id),1),repmat(string(period{ep}),numel(id),1),repmat(region,numel(id),1),id,flags(:,1),flags(:,2),flags(:,3),'VariableNames',{'session','epoch','period','region','event_id','near_50ms','near_250ms','near_750ms'});events=[events;z];
  end
 end
 for per=["pre" "post"]
  ids=find(string(period)==per);assert(~isempty(ids));q=parts(ids);valid=all(cellfun(@(x)x.valid,q));
  for ri=1:2
   if ri==1,region="HPC";den=sum(cellfun(@(x)x.h,q));name='nh';nullname='nullH';else,region="BLA";den=sum(cellfun(@(x)x.b,q));name='nb';nullname='nullB';end
   for wi=1:3
    n=0;z=zeros(cfg.n_shifts,1);for j=1:numel(q),x=q{j};n=n+x.(name)(wi);z=z+x.(nullname)(:,wi);end
    prop=NaN;mean0=NaN;upper=NaN;p=NaN;if den>0,prop=n/den;if valid,mean0=mean(z)/den;upper=quantile(z/den,.95);p=(1+sum(z>=n))/(1+cfg.n_shifts);end,end
    summary=[summary;table(string(s),m.rat(si),per,region,cfg.window_ms(wi),den,n,prop,mean0,upper,p,'VariableNames',{'session','rat','period','denominator_region','half_window_ms','eligible_events','cooccurring_events','observed_fraction','shift_mean_fraction','shift_p95_fraction','shift_p_one_sided'})];
    if valid&&den>0,K=cfg.n_shifts;nulltable=[nulltable;table(repmat(string(s),K,1),repmat(per,K,1),repmat(region,K,1),repmat(cfg.window_ms(wi),K,1),(1:K)',z,repmat(den,K,1),'VariableNames',{'session','period','denominator_region','half_window_ms','iteration','cooccurring_events','eligible_events'})];end
   end
  end
 end
 fprintf('%s complete\n',s);
end
writetable(summary,fullfile(cfg.output,'summary.csv'));writetable(detail,fullfile(cfg.output,'epoch_details.csv'));writetable(events,fullfile(cfg.output,'event_flags.csv'));writetable(nulltable,fullfile(cfg.output,'null_counts.csv'));here=fileparts(mfilename('fullpath'));parent=fileparts(here);code={fullfile(here,'run_peak_cooccurrence.m');fullfile(here,'config.m');fullfile(parent,'merge_intervals_matlab.m');fullfile(parent,'analysis_provenance.m');fullfile(parent,'file_sha256.m')};analysis_provenance(cfg.output,cfg,inputs,code,'BLA peaks circularly shifted on compressed valid NREM time; ±0.75 s clean same-state margin; peak means filtered negative trough, not Cox envelope maximum; no one-to-one restriction.');
end
function flag=near(a,b,w)
flag=false(numel(a),numel(w));if isempty(a)||isempty(b),return,end;b=sort(b(:));edges=[-Inf;(b(1:end-1)+b(2:end))/2;Inf];idx=discretize(a,edges);d=abs(a-b(idx));for i=1:numel(w),flag(:,i)=d<=w(i)+1e-12;end
end
function seg=state_segments(st,epoch,masks,margin)
q=st(st.buz_state==3&st.end_s>epoch(1)&st.start_s<epoch(2),:);good=merge_intervals_matlab([max(q.start_s,epoch(1)) min(q.end_s,epoch(2))]);seg=zeros(0,2);for i=1:size(good,1),pos=good(i,1);stop=good(i,2);for j=1:size(masks,1),l=masks(j,1);r=masks(j,2);if r<=pos,continue,end;if l>=stop,break,end;if l>pos,seg(end+1,:)=[pos min(l,stop)];end;pos=max(pos,r);if pos>=stop,break,end,end;if pos<stop,seg(end+1,:)=[pos stop];end,end;seg=seg(diff(seg,1,2)>2*margin,:);seg=[seg(:,1)+margin seg(:,2)-margin];
end
function [out,ids,cum]=peaks(E,ep,segs)
E=E(E.epoch==ep,:);cum=[0;cumsum(diff(segs,1,2))];out=zeros(0,2);ids=zeros(0,1);if isempty(segs),return,end;idx=discretize(E.peak_s,[segs(:,1);Inf]);valid=~isnan(idx);idx(~valid)=1;valid=valid&E.peak_s<=segs(idx,2)+1e-12;v=cum(idx(valid))+E.peak_s(valid)-segs(idx(valid),1);out=[v+2*(idx(valid)-1),v];ids=E.id(valid);[out,order]=sortrows(out,1);ids=ids(order);
end
function periods=period_labels(file,epochs)
f=fopen(file);assert(f>=0);c=onCleanup(@()fclose(f));v=textscan(f,'%f %[^\n]');t=v{1}/1000;names=lower(string(v{2}));assert(mod(numel(t),2)==0);labels=names(1:2:end);l=t(1:2:end);r=t(2:2:end);main=contains(labels,'-run')&~contains(labels,'-prerun')&~contains(labels,'-postrun');for i=find(main)',main(i)=any(epochs(:,2)<=l(i)+1e-5)&&any(epochs(:,1)>=r(i)-1e-5);end;run=find(main);assert(numel(run)==1);periods=cell(size(epochs,1),1);for i=1:size(epochs,1),k=find(abs(l-epochs(i,1))<1e-5 & abs(r-epochs(i,2))<1e-5);assert(numel(k)==1&&contains(labels(k),'sleep'));if epochs(i,2)<=l(run)+1e-5,periods{i}='pre';elseif epochs(i,1)>=r(run)-1e-5,periods{i}='post';else,error('Sleep overlaps run');end;assert(~(contains(labels(k),'presleep')&&~strcmp(periods{i},'pre'))&&~(contains(labels(k),'postsleep')&&~strcmp(periods{i},'post')));end
end
