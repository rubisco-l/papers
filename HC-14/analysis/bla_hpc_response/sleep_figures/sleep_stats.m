function sleep_stats
addpath('analysis/bla_hpc_response/peth_prepost_29sessions')
root='result/bla_hpc_response/sleep_figures';
U=table(); E=table();
F=dir(fullfile(root,'cache','*.mat'));assert(numel(F)==29)
for f=F'
 x=load(fullfile(f.folder,f.name));s=erase(string(f.name),'.mat');
 E=[E;table(s,x.n(1),x.n(2),x.n(3),x.n(4),'VariableNames',{'session','pre','post','pre_swr','post_swr'})];
 if any(x.n(:,1)<20),continue;end
 assert(x.n(2,2)>=20)
 c=x.cells; K=height(c);V=table(repmat(s,K,1), (1:K)',c(:,3),c(:,4),c(:,5),'VariableNames',{'session','row','shank','cluster','type'});
 for mode=1:2
  for b=1:2
   r=x.realC(:,b,mode)/(.1*x.n(b,mode)); h=x.nullC(:,:,b,mode)/(.1*x.n(b,mode));
   pre=["pre","post","swr_pre","swr_post"]; t=pre(b+2*(mode-1));
   z=(r-mean(h,2))./std(h,0,2);
   V.(t+"_hz")=r;V.(t+"_effect")=r-mean(h,2);V.(t+"_z")=z;V.(t+"_p")=tail(r,h);
   if mode==2 && x.n(b,mode)<20,for col=["_hz","_effect","_z","_p"],V.(t+col)(:)=nan;end;end
   if b==1,r0=r;h0=h;end
  end
  if mode==1
   V.change_effect=V.post_effect-V.pre_effect;
   V.change_p=tail(r-r0,h-h0);
  end
 end
 U=[U;V];
end
writetable(E,fullfile(root,'events.csv'))
assert(sum(E.pre+E.post)==48205 && height(U)==851)
for t=["pre","post","change","swr_pre","swr_post"]
 q=nan(height(U),1); g=q;
 for ty=1:2
  m=U.type==ty;
  if startsWith(t,"swr")&&ty==1
   for col=["_hz","_effect","_z","_p"],U.(t+col)(m)=nan;end
   continue
  end
  m=m & isfinite(U.(t+"_p"));p=U.(t+"_p")(m); [v,o]=sort(p); n=numel(p);
  a=flip(cummin(flip(v.*n./(1:n)'))); z=zeros(n,1);z(o)=min(1,a);q(m)=z;
  g(m)=sign(U.(t+"_effect")(m)).*(q(m)<.05);
  fprintf('%s type %d: down %d up %d n %d\n',t,ty,sum(g(m)<0),sum(g(m)>0),n)
 end
 U.(t+"_q")=q;U.(t+"_class")=g;
end
writetable(U,fullfile(root,'fig2','units.csv'))
V=U(U.type==2,:);writetable(V,fullfile(root,'hpc_swr','interneurons.csv'))
R=table();dist=1;observed=0;
for s=unique(V.session)'
 W=V(V.session==s,:);m=W.post_class<0;
 % Exact overlap null conditional on each session's two margins.
 a=sum(m);k=sum(W.swr_post_class>0);N=height(W);
 observed=observed+sum(m & W.swr_post_class>0);
 dist=conv(dist,hygepdf(0:a,N,k,a));
 R=[R;table(s,sum(m),sum(~m),mean(W.swr_post_effect(m)),mean(W.swr_post_effect(~m)),mean(W.swr_post_z(m)),mean(W.swr_post_z(~m)),mean(W.swr_post_effect),'VariableNames',{'session','down','other','down_hz','other_hz','down_z','other_z','all_hz'})];
end
writetable(R,fullfile(root,'hpc_swr','sessions.csv'))
expected=dist*(0:numel(dist)-1)';
p2=sum(dist(abs((0:numel(dist)-1)-expected)>=abs(observed-expected)-1e-10));
writetable(table(observed,expected,p2),fullfile(root,'hpc_swr','overlap.csv'))
X=[R.down_hz,R.down_hz-R.other_hz,R.all_hz,R.down_z-R.other_z];
names=["down_vs_shift","down_vs_others","all_vs_shift","down_vs_others_z"];
S=table();
for j=1:4
 v=X(:,j);v=v(isfinite(v));p=rank29(v);
 S=[S;table(names(j),numel(v),median(v),sum(v>0),p,'VariableNames',{'test','n','median','positive','p'})];
end
S.holm=nan(4,1);[v,o]=sort(S.p(1:2));S.holm(o)=min(1,cummax(v.*[2;1]));
disp(S);writetable(S,fullfile(root,'hpc_swr','statistics.csv'))
% Hold the original unit labels fixed when dropping stage-QC flags.
C=readtable('result/bla_hpc_response/peth_sleep_stages/05_summary/counts.csv','TextType','string');
ok=ismember(R.session,C.session(C.qc==1));
S=S(1:2,:);
for j=1:2
 v=X(ok,j);v=v(isfinite(v));
 S.n(j)=numel(v);S.median(j)=median(v);S.positive(j)=sum(v>0);S.p(j)=rank29(v);
end
[v,o]=sort(S.p);S.holm(o)=min(1,cummax(v.*[2;1]));
writetable(S,fullfile(root,'hpc_swr','qc.csv'))
end
function p=tail(r,h)
p=min(1,2*(1+min(sum(h<=r+1e-10,2),sum(h>=r-1e-10,2)))/(size(h,2)+1));
end
