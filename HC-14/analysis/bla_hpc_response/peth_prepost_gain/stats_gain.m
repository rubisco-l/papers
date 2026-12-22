function stats_gain
addpath('analysis/bla_hpc_response/peth_prepost_29sessions')
cfg=config_gain;
out=[cfg.out '/']; src=[cfg.src '/'];
T=readtable([src 'task.csv'],'TextType','string');
if ~isempty(cfg.sessions), T=T(ismember(T.session,cfg.sessions),:); end
assert(height(T)>0)
writelines(jsonencode(cfg,'PrettyPrint',true),[out 'config.json'])
old=readtable([src 'sessions.csv'],'TextType','string');
types=["pyramidal","interneuron"]; labels=["A","B","C"];
C=table(); S=table(); R=table(); P=table();
g=exp(-.5*((-8:8)/cfg.sigmaBins).^2); g=g/sum(g);
curves=cell(height(T),1);
for i=1:height(T)
 s=T.session(i); d=load(out+s+".mat"); assert(d.err<1e-8)
 curves{i}=nan([size(d.raw) 3]);
 raw=d.raw; raw(isnan(raw))=0;
 smooth=convn(raw,g,'same')./convn(double(isfinite(d.raw)),g,'same');
 for j=1:3
  r=squeeze(d.rates(:,j,:)); ok=min(r,[],2)>0;
  gain=smooth./reshape(r,[],1,2); gain(~ok,:,:)=NaN;
  curves{i}(:,:,:,j)=gain;
  cnt=nan(size(r)); sec=cnt;
  if j<3
   cnt=squeeze(d.counts(:,j,:)); sec=repmat(d.seconds(j,:),height(r),1);
  end
  for w=cfg.windows
   v=squeeze(mean(gain(:,abs(d.lag)<w/1000,:),2));
   C=[C;table(repmat(s,height(v),1),d.cells(:,3),d.cells(:,4),types(d.cells(:,5))', ...
    repmat(labels(j),height(v),1),repmat(w,height(v),1),sec(:,1),sec(:,2),cnt(:,1),cnt(:,2),r(:,1),r(:,2),v(:,1),v(:,2),v(:,2)-v(:,1), ...
    'VariableNames',{'session','shank','cluster','type','baseline','ms','secPre','secPost','spikesPre','spikesPost','hzPre','hzPost','pre','post','delta'})];
   for u=1:2
    h=d.cells(:,5)==u; a=old(old.session==s & old.cell_type==types(u) & old.control=="A",:);
    assert(height(a)==1 && sum(h)==T{i,7+u})
    for floorHz=cfg.floors
     if floorHz>0 && (j~=2 || w~=50), continue; end
     use=h & ok & min(r,[],2)>=floorHz;
     if ~any(use), continue; end
     x=mean(v(use,:),1);
     S=[S;table(s,T.rat(i),T.qc(i),min(T.pre_pairs(i),T.post_pairs(i))>=cfg.minPairs,types(u),labels(j),w,floorHz,sum(use),x(1),x(2),x(2)-x(1),median(v(use,2)-v(use,1)),a.change,...
      'VariableNames',{'session','rat','qc','primary','type','baseline','ms','floorHz','units','pre','post','delta','medianCellDelta','oldDeltaHz50'})];
     if j==2 && w==50 && floorHz==0
      y=squeeze(mean(gain(use,:,:),1,'omitnan'));
      P=[P;table(repmat(s,400,1),repmat(types(u),400,1),d.lag'*1000,y(:,1),y(:,2),d.exposure(1,:)',d.exposure(2,:)',...
       'VariableNames',{'session','type','lag_ms','pre','post','eventsPre','eventsPost'})];
     end
    end
   end
  end
 end
end
lag=d.lag; sessions=T.session;
save([out 'unit_gain.mat'],'curves','lag','sessions','labels','-v7')
writetable(C,[out 'cells.csv']); writetable(S,[out 'sessions.csv']); writetable(P,[out 'curves.csv'])
for cohort=["primary","primaryQC","all","allQC","Rat08","Rat10","Rat11","omit08","omit10","omit11"]
 mask=S.primary;
 if startsWith(cohort,"all"), mask(:)=true; end
 if endsWith(cohort,"QC"), mask=mask & S.qc==1; end
 if startsWith(cohort,"Rat"), mask=mask & S.rat==cohort; end
 if startsWith(cohort,"omit"), mask=mask & ~endsWith(S.rat,extractAfter(cohort,4)); end
 if ~any(mask), continue; end
 [idx,K]=findgroups(S(mask,{'baseline','ms','floorHz','type'})); A=S(mask,:);
 for k=1:height(K)
  a=A(idx==k,:); b=K(k,:);
  if cohort~="primary" && ~(b.baseline=="B" && b.ms==50 && b.floorHz==0), continue; end
  c=C(ismember(C.session,a.session)&C.type==b.type&C.baseline==b.baseline&C.ms==b.ms&min(C.hzPre,C.hzPost)>=b.floorHz&isfinite(C.delta),:);
  assert(height(c)==sum(a.units))
  R=[R; b table(cohort,height(a),height(c),median(a.pre),median(a.post),median(a.delta),mean(a.delta),sum(a.delta<0),rank29(a.delta),mean(c.delta),median(c.delta),signrank(c.delta),...
   'VariableNames',{'cohort','sessions','units','pre','post','delta','meanDelta','down','p','cellMean','cellMedian','cellP'})];
 end
end
R.holm=nan(height(R),1);
groups=findgroups(R(:,{'cohort','baseline','ms','floorHz'}));
for i=1:max(groups)
 j=groups==i;
 R.holm(j)=min(1,max(R.p(j),2*min(R.p(j))));
end
writetable(R,[out 'summary.csv'])
end
