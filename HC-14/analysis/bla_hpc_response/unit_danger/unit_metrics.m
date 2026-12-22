function unit_metrics
addpath('analysis/bla_hpc_response/shared')
root="result/bla_hpc_response/unit_danger";
T=readtable('result/bla_hpc_response/peth_prepost_29sessions/task.csv','TextType','string');
U=table(); maps=[]; peth=[]; zones=[]; occ=[];
for i=1:height(T)
 s=T.session(i); D=load(fullfile(root,'01_units',s+".mat"));
 n=size(D.cells,1); assert(n==T.pyr(i)+T.int(i))
 kind=repmat("pyramidal",n,1);kind(D.cells(:,5)==2)="interneuron";
 V=table(repmat(s,n,1),repmat(T.rat(i),n,1),D.cells(:,3),D.cells(:,4),kind,repmat(T.qc(i),n,1),...
 'VariableNames',{'session','rat','shank','cluster','type','qc'});
 V.id=V.session+"_"+V.shank+"_"+V.cluster;
 for phase=["pre","post","pooled"]
  b=1:2; if phase=="pre",b=1;elseif phase=="post",b=2;end
  count=sum(D.n(b)); real=sum(D.realCount(:,b),2); null=sum(D.nullCount(:,:,b),3);
  mu=mean(null,2); sd=std(null,0,2);
  z=(real-mu)./sd; p=min(1,2*(1+min(sum(null<=real,2),sum(null>=real,2)))/10001);
  bad=sd==0|count<20; z(bad)=NaN;p(bad)=NaN;
  pois=min(1,2*min(poisscdf(real,mu),poisscdf(real-1,mu,'upper')));
  pois(bad)=NaN; V.(phase+"_poisson_p")=pois;
  V.(phase+"_events")=repmat(count,n,1);
  V.(phase+"_FR")=real/(count*.1); V.(phase+"_null")=mu/(count*.1);
  V.(phase+"_z")=z; V.(phase+"_p")=p;
 end
 U=[U;V];
end
assert(numel(unique(U.id))==height(U))
for phase=["pre","post","pooled"]
 p=U.(phase+"_p"); q=nan(size(p));
 for k=unique(U.type)'
  ids=find(U.type==k & isfinite(p)); [v,j]=sort(p(ids)); m=numel(v);
  q(ids(j))=min(1,flipud(cummin(flipud(v.*m./(1:m)'))));
 end
 group=repmat("NS",height(U),1); group(~isfinite(q))="excluded";
 group(q<.05 & U.(phase+"_z")<0)="down";group(q<.05 & U.(phase+"_z")>0)="up";
 U.(phase+"_q")=q;U.(phase+"_class")=group;
end
writetable(U,fullfile(root,'01_units','units.csv'))
for i=1:height(T)
 s=T.session(i); D=load(fullfile(root,'01_units',s+".mat"),'runSpikes','runStart','runStop');
 H=load(fullfile(root,'02_zones',s+".mat")); n=numel(D.runSpikes);
 t=H.t; fs=H.fs; v=abs(H.signed); puff=H.puff;
 x=(H.x-H.zone.x)*H.zone.direction; dir=sign(H.signed)*H.zone.direction;
 valid=isfinite(x)&isfinite(v)&v>=8;
 % Exclude puff and one second afterwards from spatial comparisons.
 for k=puff', valid(t>=k-.5/fs & t<k+1)=false;end
 counts=series_unit_bins(D.runSpikes,[t-.5/fs t+.5/fs]);
 fr=sum(counts,1)'/(D.runStop-D.runStart);
 p=puff; if ~isempty(puff), p=puff([true;diff(puff)>6]); end; p=p(p>=D.runStart+1 & p<D.runStop-1);
 ev=nan(n,40);
 if numel(p)>=3
  for k=1:n
   ev(k,:)=mean(diff(count_through(D.runSpikes{k},p+(-1:.05:1)),1,2),1)/.05;
  end
 end
 peth=[peth;ev];
 r=nan(n,12); map=nan(n,80); dwell=zeros(1,80);
 if H.zone.valid
  danger=valid&dir>0&x>=-20&x<0;
  safe=valid&dir<0&x>=-20&x<0;
  upstream=valid&dir>0&x>=-60&x< -40;
  for j=1:2
   ctrl=safe;if j==2,ctrl=upstream;end
   % Exact overlap weights in 5 cm/s strata.
   speed=floor(v/5); sums=zeros(2,n); w=0;
   for z=unique(speed(danger))'
    a=danger&speed==z;b=ctrl&speed==z;
    m=min(nnz(a),nnz(b)); if m<2,continue;end
    sums=sums+m*[mean(counts(a,:),1);mean(counts(b,:),1)]; w=w+m;
   end
   ix=(j-1)*6;
   r(:,ix+(1:3))=repmat([nnz(danger) nnz(ctrl) w]/fs,n,1);
   if w/fs>=1
    rates=sums*fs/w;
    r(:,ix+(4:6))=[rates;(rates(1,:)-rates(2,:))./sum(rates,1)]';
   end
  end
  for j=1:2
   ix=discretize(x,-100:5:100);
   for k=1:40
    ok=valid&dir==3-2*j&ix==k; bin=(j-1)*40+k;
    dwell(bin)=nnz(ok)/fs;
    if dwell(bin)>=.25,map(:,bin)=mean(counts(ok,:),1)'*fs;end
   end
  end
 end
 occ=[occ;dwell];maps=[maps;map];zones=[zones;fr repmat(numel(p),n,1) r];
end
Z=array2table(zones,'VariableNames',{'run_FR','puffs','danger_s','reverse_s','shared_s','danger_FR','reverse_FR','DSI','danger2_s','upstream_s','shared2_s','danger2_FR','upstream_FR','DSI2'});
U=[U Z]; U.puff_delta=mean(peth(:,21:30),2)-mean(peth(:,11:20),2);
writetable(U,fullfile(root,'02_zones','joined.csv'))
writetable([U(:,{'id','puffs','puff_delta'}) array2table(peth)],fullfile(root,'03_puff','peth.csv'))
writetable([U(:,{'id'}) array2table(maps)],fullfile(root,'04_maps','maps.csv'))
writetable([T(:,1) array2table(occ)],fullfile(root,'04_maps','occupancy.csv'))
end
