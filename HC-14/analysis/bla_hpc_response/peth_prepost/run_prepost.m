function run_prepost
% Split original events and all 10,000 draws by the main behavioral run.
addpath('analysis/bla_hpc_response/shared')
base='result/bla_hpc_response';
src=fullfile(base,'session18_20261214_01');
plans=fullfile(base,'interneuron_peth_shuffle');
out=fullfile(base,'peth_prepost');
archive=getenv('HC14_ARCHIVE');
A=load(fullfile(archive,'AllRats-FinalType.mat'),'finalType');
I=load(fullfile(archive,'sessionindexing.mat'),'ratsessionindex','xmlpath');
T=readtable(fullfile(src,'series','03_task_prepost','task.csv'),'TextType','string');
M=readtable(fullfile(src,'sessions18.csv'),'TextType','string','Delimiter',',');
F=readtable(fullfile(src,'matched','lfp_inputs.csv'),'TextType','string');
labels=["pyramidal","interneuron"];
N=zeros(18,10000,2,2,2); Y=zeros(18,10,4,2,2);
edges=-.5:.01:.5; edges=edges(46:56);
sizes=[T.pre_pairs T.post_pairs];
for u=1:2
 folder=fullfile(base,labels(u)+"_peth_shuffle");
 ref{u}=load(fullfile(folder,'rates.mat'));
 old{u}=readtable(fullfile(folder,'baseline.csv'),'TextType','string');
 assert(isequal(T.session,old{u}.level))
end
for i=1:18
 s=T.session(i); rat=T.rat(i); D=load(fullfile(plans,s+".mat"));
 key=find(I.ratsessionindex(:,1)==str2double(extractAfter(rat,3)) & endsWith(regexprep(string(I.xmlpath),'[/\\]+$',''),s));
 assert(isscalar(key)); target=I.ratsessionindex(key,:);
 a=A.finalType; shanks=str2double(split(M.hpc_shanks(M.session==s),';'));
 cells=a(a(:,1)==target(1)&a(:,2)==target(2)&ismember(a(:,3),shanks)&ismember(a(:,5),[1 2]),:);
 trains=load_bla_hpc_units(fullfile(getenv('HC14_DATA_ROOT'),rat,s,s),cells,F.spike_fs(F.session==s));
 p=readtable(fullfile(src,'matched','sessions',s,'event_pairs.csv'));
 p=p(p.group==1&isfinite(p.pseudo_s),:);
 masks=[p.bla_s<T.run_start_s(i)&p.pseudo_s<T.run_start_s(i),p.bla_s>=T.run_stop_s(i)&p.pseudo_s>=T.run_stop_s(i)];
 assert(isequal(sum(masks),sizes(i,:)) && all(sum(masks,2)==1))
 for u=1:2
  hit=cells(:,5)==u; units=sum(hit); spikes{u}=sort(vertcat(trains{hit}));
  assert(units==old{u}{i,4})
  for b=1:2
   at=[p.bla_s p.pseudo_s];
   for j=1:2
    Y(i,:,j,b,u)=mean(diff(count_through(spikes{u},at(masks(:,b),j)+edges),1,2),1)/(.01*units);
   end
  end
 end
 check=cell(2,2);
 for z=D.plan
  L=numel(z.grid); m=z.mode; t=double(z.grid)/D.fs;
  if max(t)<T.run_start_s(i), b=1; else, assert(min(t)>=T.run_stop_s(i)); b=2; end
  check{b,m}=[check{b,m};t(z.pos(:))];
  freq=zeros(L,1);
  for k=1:500:10000
   ids=mod(z.pos-1+z.shift(k:k+499),L)+1;
   freq=freq+accumarray(ids(:),1,[L,1]);
  end
  for u=1:2
   denom=sum(cells(:,5)==u)*sizes(i,b);
   bins=count_through(spikes{u},t+edges(1)); first=bins;
   for k=1:10
    last=count_through(spikes{u},t+edges(k+1));
    Y(i,k,m+2,b,u)=Y(i,k,m+2,b,u)+freq'*(last-bins)/(.01*denom*10000);
    bins=last;
   end
   counts=bins-first;
   for k=1:500:10000
    j=k:k+499; ids=mod(z.pos-1+z.shift(j),L)+1;
    N(i,j,m,b,u)=N(i,j,m,b,u)+sum(reshape(counts(ids),size(ids)),1)/(.1*denom);
   end
  end
 end
 for b=1:2
  for m=1:2
   assert(max(abs(sort(check{b,m})-sort(p.bla_s(masks(:,b)))))<1e-8)
  end
 end
 w=reshape(sizes(i,:)/height(p),1,1,1,2);
 for u=1:2
  assert(max(abs(sum(Y(i,:,:,:,u).*w,4)-ref{u}.Y(i,:,:)),[],'all')<1e-8)
  assert(max(abs(sum(N(i,:,:,:,u).*w,4)-ref{u}.N(i,:,:)),[],'all')<1e-8)
 end
 fprintf('%s verified\n',s)
end
save(fullfile(out,'draws.mat'),'N','Y','-v7')
writetable(T,fullfile(out,'task.csv'))
end
