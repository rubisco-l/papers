function run_pyr
% Use the archived unit labels and original 10-ms bins. Integrate every shifted PETH.
addpath('analysis/bla_hpc_response/shared')
src='result/bla_hpc_response/session18_20261214_01';
plans='result/bla_hpc_response/interneuron_peth_shuffle';
out='result/bla_hpc_response/pyramidal_peth_shuffle';
addpath('analysis/bla_hpc_response/interneuron_peth_shuffle')
archive=getenv('HC14_ARCHIVE');
A=load(fullfile(archive,'AllRats-FinalType.mat'),'finalType');
I=load(fullfile(archive,'sessionindexing.mat'),'ratsessionindex','xmlpath');
T=readtable(fullfile(src,'matched','session_summary.csv'),'TextType','string');
T=T(T.group=="isolated",{'level','rat','matched','pyr_units','pyr_difference_hz_per_unit'});
old=readtable(fullfile(plans,'baseline.csv'),'TextType','string');
assert(isequal(T.level,old.level)&&isequal(T.matched,old.matched))
writetable(T,fullfile(out,'baseline.csv'))
M=readtable(fullfile(src,'sessions18.csv'),'TextType','string','Delimiter',',');
F=readtable(fullfile(src,'matched','lfp_inputs.csv'),'TextType','string');
N=zeros(18,10000,2); Y=zeros(18,10,4);
edges=-.5:.01:.5; edges=edges(46:56);
for i=1:18
 s=T.level(i); rat=T.rat(i); D=load(fullfile(plans,s+".mat"));
 key=find(I.ratsessionindex(:,1)==str2double(extractAfter(rat,3)) & endsWith(regexprep(string(I.xmlpath),'[/\\]+$',''),s));
 assert(isscalar(key)); target=I.ratsessionindex(key,:);
 a=A.finalType; shanks=str2double(split(M.hpc_shanks(M.session==s),';'));
 cells=a(a(:,1)==target(1)&a(:,2)==target(2)&ismember(a(:,3),shanks)&a(:,5)==1,:);
 units=size(cells,1); assert(units==T.pyr_units(i));
 trains=load_bla_hpc_units(fullfile(getenv('HC14_DATA_ROOT'),rat,s,s),cells,F.spike_fs(F.session==s));
 spikes=sort(vertcat(trains{:}));
 dir0=fullfile(src,'matched','sessions',s);
 ref=readtable(fullfile(dir0,'spike_swr_curves.csv'),'TextType','string');
 ref=ref(ref.group=="isolated"&abs(ref.lag_ms)<50,:);
 Y(i,:,1)=ref.pyr_actual_hz_per_unit'; Y(i,:,2)=ref.pyr_pseudo_hz_per_unit';
 p=readtable(fullfile(dir0,'event_pairs.csv')); p=p(p.group==1&isfinite(p.pseudo_s),:);
 denom=units*height(p);
 for j=1:2
  at=p.bla_s; if j==2, at=p.pseudo_s; end
  check=sum(diff(count_through(spikes,at+edges),1,2),1)/(.01*denom);
  assert(max(abs(check-Y(i,:,j)))<1e-8)
 end
 for z=D.plan
  L=numel(z.grid); m=z.mode; t=double(z.grid)/D.fs;
  bins=count_through(spikes,t+edges(1)); start=bins;
  freq=zeros(L,1);
  for b=1:500:10000
   j=b:b+499; ids=mod(z.pos-1+z.shift(j),L)+1;
   freq=freq+accumarray(ids(:),1,[L,1]);
  end
  assert(sum(freq)==numel(z.pos)*10000)
  for k=1:10
   last=count_through(spikes,t+edges(k+1));
   Y(i,k,m+2)=Y(i,k,m+2)+freq'*(last-bins)/(.01*denom*10000);
   bins=last;
  end
  counts=bins-start;
  for b=1:500:10000
   j=b:b+499; ids=mod(z.pos-1+z.shift(j),L)+1;
   N(i,j,m)=N(i,j,m)+sum(reshape(counts(ids),size(ids)),1)/(.1*denom);
  end
 end
 assert(max(abs(mean(N(i,:,:),2)-mean(Y(i,:,3:4),2)),[],'all')<1e-8)
 fprintf('%s verified\n',s)
end
save(fullfile(out,'rates.mat'),'N','Y','-v7')
pyr_report(out,T,Y,N)
end
