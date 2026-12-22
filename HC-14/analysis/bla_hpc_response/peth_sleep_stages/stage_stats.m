function stage_stats
% Combine stage-specific nulls by recorded counts. Keep units paired across periods.
addpath('analysis/bla_hpc_response/peth_prepost_29sessions')
base="result/bla_hpc_response"; out=fullfile(base,'peth_sleep_stages');
src=fullfile(base,'peth_prepost_29sessions');
T=readtable(fullfile(src,'task.csv'),'TextType','string'); D=load(fullfile(src,'draws.mat'));
dirs=["01_total_sleep","02_nrem","03_rem","04_stage_interaction","05_summary"];
stages=["Total","NREM","REM","Interaction","Fixed"];
types=["pyramidal","interneuron"];
C=table(); S=table(); R=table(); K=table();
g=exp(-.5*((-8:8)/2).^2); g=g/sum(g);
nr=[T.pre_pairs T.post_pairs]; re=zeros(29,2);
Y=zeros(29,10,2,2,2,5); N=zeros(29,10000,2,2,5); G=nan(29,10,2,2,5); units=zeros(29,2,5);
Y(:,:,:,:,:,2)=D.Y(:,:,[1 3],:,:); N(:,:,:,:,2)=reshape(D.N(:,:,1,:,:),29,10000,2,2);
for i=1:29
 s=T.session(i); d=load(fullfile(out,dirs(3),'cache',s+".mat"));
 f=load(fullfile(base,'peth_prepost_gain',s+".mat"));
 assert(isequal(d.cells(:,3:5),f.cells(:,3:5)))
 re(i,:)=d.n; Y(i,:,:,:,:,3)=reshape(d.Y,1,10,2,2,2); N(i,:,:,:,3)=reshape(d.N,1,10000,2,2);
 for j=1:size(d.audit,1)
  K=[K;table(s,d.audit(j,1),d.audit(j,2),d.audit(j,3),d.audit(j,4),d.audit(j,5),...
  'VariableNames',{'session','epoch','phase','events','seconds','included'})];
 end
 a=convn(f.raw(:,188:213,:),g,'valid')./reshape(f.rates(:,2,:),[],1,2);
 b=convn(d.raw,g,'valid')./reshape(d.rates,[],1,2);
 a(~isfinite(a))=NaN;b(~isfinite(b))=NaN;
 for k=1:5
  switch k
   case 1,w=re(i,:)./(nr(i,:)+re(i,:));
   case 2,w=[0 0];
   case 3,w=[1 1];
   case 4,w=[1 1];
   case 5,w=repmat(sum(re(i,:))/sum(nr(i,:)+re(i,:)),1,2);
  end
  v=zeros(size(a));
  for z=1:2
   if k==4, v(:,:,z)=b(:,:,z)-a(:,:,z);
   elseif w(z)==0,v(:,:,z)=a(:,:,z);
   elseif w(z)==1,v(:,:,z)=b(:,:,z);
   else,v(:,:,z)=(1-w(z))*a(:,:,z)+w(z)*b(:,:,z);end
   if k==1||k==5
    Y(i,:,:,z,:,k)=(1-w(z))*Y(i,:,:,z,:,2)+w(z)*Y(i,:,:,z,:,3);
    N(i,:,z,:,k)=(1-w(z))*N(i,:,z,:,2)+w(z)*N(i,:,z,:,3);
   elseif k==4
    Y(i,:,:,z,:,k)=Y(i,:,:,z,:,3)-Y(i,:,:,z,:,2);
    N(i,:,z,:,k)=N(i,:,z,:,3)-N(i,:,z,:,2);
   end
  end
  for u=1:2
   ok=d.cells(:,5)==u & all(isfinite(v),[2 3]);
   units(i,u,k)=nnz(ok);
   if any(ok),G(i,:,:,u,k)=mean(v(ok,:,:),1);end
  end
 end
end
T.rem_pre=re(:,1); T.rem_post=re(:,2);
writetable(T,fullfile(out,dirs(5),'counts.csv'));writetable(K,fullfile(out,dirs(3),'epochs.csv'))
for k=1:5
 if k==1, cnt=nr+re;elseif k==2,cnt=nr;elseif k==3,cnt=re;else,cnt=min(nr,re);end
 for metric=["Hz","Gain"]
  for cohort=["primary","primaryQC","all","QC","common"]
   rows=table();
   for u=1:2
    y=squeeze(mean(Y(:,:,1,:,u,k),2)); z=squeeze(mean(Y(:,:,2,:,u,k),2));
    x=y-z; nu=T.pyr; if u==2,nu=T.int;end
    if metric=="Gain"
     x=squeeze(mean(G(:,:,:,u,k),2)); nu=units(:,u,k);
    end
    valid=min(cnt,[],2)>0&all(isfinite(x),2);
    if startsWith(cohort,"primary"),valid=valid&min(cnt,[],2)>=20;end
    if cohort=="common",valid=valid&min([nr re],[],2)>=20;end
    if endsWith(cohort,"QC"),valid=valid&T.qc==1;end
    if cohort=="all"
     x(min(cnt,[],2)==0,:)=NaN;
     S=[S;table(T.session,T.rat,repmat(stages(k),29,1),repmat(metric,29,1),repmat(types(u),29,1),nu,x(:,1),x(:,2),diff(x,1,2),valid&min(cnt,[],2)>=20,...
     'VariableNames',{'session','rat','stage','metric','type','units','pre','post','delta','primary'})];
    end
    v=x(valid,:); change=diff(v,1,2); n=nnz(valid); gp=NaN;
    if metric=="Hz" && n>0
     obs=mean(diff(y(valid,:),1,2)); null=mean(diff(N(valid,:,:,u,k),1,3),1);
     gp=min(1,2*(1+min(nnz(null<=obs+1e-12),nnz(null>=obs-1e-12)))/10001);
    end
    ref=double(metric=="Gain" && k~=4);
    rows=[rows;table(stages(k),cohort,metric,types(u),n,sum(nu(valid)),median(v(:,1)),median(v(:,2)),median(change),nnz(change<0),rank29(v(:,1)-ref),rank29(v(:,2)-ref),rank29(change),gp,...
    'VariableNames',{'stage','cohort','metric','type','n','units','pre','post','delta','down','pre_p','post_p','paired_p','shift_p'})];
    for r=unique(T.rat)'
     a=x(valid&T.rat==r,:);
     R=[R;table(stages(k),cohort,metric,types(u),r,height(a),mean(a(:,1)),mean(a(:,2)),mean(diff(a,1,2)),...
     'VariableNames',{'stage','cohort','metric','type','rat','n','pre','post','delta'})];
    end
   end
   [p,ix]=sort(rows.paired_p); rows.holm(ix)=min(1,cummax(p.*[2;1])); C=[C;rows];
  end
 end
end
for k=1:5
 folder=fullfile(out,dirs(k)); sel=stages(k);
 writetable(C(C.stage==sel,:),fullfile(folder,'statistics.csv'))
 writetable(R(R.stage==sel,:),fullfile(folder,'rats.csv'))
 writetable(S(S.stage==sel,:),fullfile(folder,'sessions.csv'))
end
writetable(C,fullfile(out,'summary.csv'));writetable(S,fullfile(out,'sessions.csv'));writetable(R,fullfile(out,'rats.csv'))
save(fullfile(out,'curves.mat'),'Y','N','G','nr','re','-v7')
end
