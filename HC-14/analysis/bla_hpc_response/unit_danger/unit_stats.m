function unit_stats
% Session-centered ranks and restricted label permutations.
addpath('analysis/bla_hpc_response/peth_prepost_29sessions')
rng(20261219,'twister')
root='result/bla_hpc_response/unit_danger';
U=readtable(fullfile(root,'02_zones','joined.csv'),'TextType','string','Delimiter',',');
R=table(); G=table(); L=table();
for type=["interneuron","pyramidal"]
 T=U(U.type==type,:);
 for outcome=["DSI","DSI2","puff_delta"]
  for ph=["post","pre","pooled","change"]
   x=T.post_z; baseline=T.post_null;
   if ph=="change"
    x=T.post_z-T.pre_z; baseline=(T.pre_null+T.post_null)/2;
   else
    x=T.(ph+"_z"); baseline=T.(ph+"_null");
   end
   y=T.(outcome);
   for test=["rank","adjusted","QC","down_NS"]
    if test~="rank" && ph~="post",continue;end
    ok=isfinite(x)&isfinite(y);
    if test=="QC",ok=ok&T.qc==1;end
    if test=="down_NS"
     ok=ok&T.post_class~="up"; x=double(T.post_class=="down");
    end

    [rho,p,n,ns,nr]=blocked(x(ok),y(ok),baseline(ok),T.session(ok),test=="adjusted");
    R=[R;table(type,outcome,ph,test,n,ns,nr,rho,p,'VariableNames',...
      {'type','outcome','phase','test','units','sessions','rats','rho','p'})];
   end
  end
 end
 for group=["down","NS","up","all"]
  a=T(T.post_class==group| (group=="all"&T.post_class~="excluded"),:);
  for outcome=["DSI","DSI2","puff_delta"]
   v=a.(outcome); good=isfinite(v);
   dv=v;
   if outcome=="DSI",dv=a.danger_FR-a.reverse_FR;elseif outcome=="DSI2",dv=a.danger2_FR-a.upstream_FR;end
   use=isfinite(dv); means=[];
   for ss=unique(a.session(use))'
    means(end+1,1)=mean(dv(use&a.session==ss));
   end
   p0=NaN; if nnz(abs(means)>1e-12)>=2,p0=rank29(means);end
   G=[G;table(type,group,outcome,nnz(good),numel(unique(a.session(good))),numel(unique(a.rat(good))),...
    median(v(good)),nnz(v(good)>0),numel(means),median(means),p0,'VariableNames',{'type','group','outcome','units','sessions','rats','median','positive','fr_sessions','median_FR_delta','FR_p'})];
   for s=unique(a.session(good))'
    z=v(good&a.session==s);
    L=[L;table(type,group,outcome,s,extractBefore(s,'-'),numel(z),mean(z),median(z),...
    'VariableNames',{'type','group','outcome','session','rat','units','average','median'})];
   end
  end
 end
end
R.q=nan(height(R),1);
for flag=[true false]
 ix=find((R.test=="rank"&R.phase=="post")==flag & isfinite(R.p));
 [v,j]=sort(R.p(ix)); m=numel(v);
 R.q(ix(j))=min(1,flipud(cummin(flipud(v.*m./(1:m)'))));
end
writetable(R,fullfile(root,'05_association','tests.csv'))
writetable(G,fullfile(root,'05_association','by_class.csv'))
writetable(L,fullfile(root,'05_association','by_session.csv'))
end
function [rho,p,n,ns,nr]=blocked(x,y,b,s,adjust)
B=10000; X=[];Y=[];Z=[];group=strings(0,1);rho=NaN;p=NaN;
for r=unique(s)'
 ix=s==r;
 if nnz(ix)<2 || range(x(ix))==0 || range(y(ix))==0, continue; end
 a=tiedrank(x(ix)); c=tiedrank(y(ix)); d=tiedrank(b(ix));
 X=[X;(a-mean(a))/numel(a)];Y=[Y;(c-mean(c))/numel(a)];Z=[Z;(d-mean(d))/numel(a)];group=[group;s(ix)];
end
n=numel(X); ns=numel(unique(group));nr=numel(unique(extractBefore(group,'-')));
if ns<2,return;end
if adjust && norm(Z)>0
 X=X-Z*(Z\X); Y=Y-Z*(Z\Y);
end
rho=X'*Y/(norm(X)*norm(Y));
null=zeros(1,B);
for r=unique(group)'
 ix=group==r; a=X(ix); c=Y(ix);
 [~,order]=sort(rand(numel(a),B),1);
 null=null+a'*c(order);
end
p=(1+nnz(abs(null)>=abs(X'*Y)-1e-12))/(B+1);
end
