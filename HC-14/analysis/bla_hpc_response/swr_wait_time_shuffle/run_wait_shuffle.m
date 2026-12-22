function run_wait_shuffle
% Preserve original prospective triggers. Rotate each epoch on an eligible NREM grid.
base=fullfile('result','bla_hpc_response');
src=fullfile(base,'session18_20261214_01');
out=fullfile(base,'swr_wait_time_shuffle_20261216_01');
assert(~isfolder(out)); mkdir(out)
rng(20261216,'twister'); B=10000; ms=[50 100 200];
P=readtable(fullfile(src,'series','04_swr_wait_time','pair_times.csv'),'TextType','string');
names=unique(P.session,'stable'); assert(numel(names)==18 && height(P)==21128)
N=zeros(18,B,3); realP=zeros(18,3); matched=realP; count=zeros(18,1); shifts=cell(18,1);
for i=1:18
 s=names(i); d=fullfile(src,'inputs',s);
 meta=jsondecode(fileread(fullfile(d,'HPC_parameters.json')));
 fs=meta.sample_rate; m=.625+2/fs;
 h=readtable(fullfile(d,'HPC_epoch_events.csv'));
 c=readtable(fullfile(src,'matched','sessions',s,'clean_nrem.csv'));
 p=P(P.session==s,:); count(i)=height(p);
 realP(i,:)=mean(p.actual_next_s<=ms/1000+1e-10,1);
 matched(i,:)=mean(p.pseudo_next_s<=ms/1000+1e-10,1);
 observed=zeros(1,3); used=0;
 for e=1:size(meta.intervals,1)
  bounds=meta.intervals(e,:);
  t=p.actual_s(p.actual_s>=bounds(1) & p.actual_s<bounds(2));
  if isempty(t), continue; end
  ix=find(c.start_s>=bounds(1)-1e-8 & c.stop_s<=bounds(2)+1e-8);
  lo=ceil((c.start_s(ix)+m)*fs); hi=ceil((c.stop_s(ix)-m)*fs)-1;
  len=max(0,hi-lo+1); L=sum(len); assert(L>60*fs)
  hit=false(L,3); pos=zeros(size(t)); offset=0;
  for k=find(len>0)'
   % For each future peak h mark grid anchors in [h-T,h).
   j=ix(k); a=h.peak_s(h.peak_s>=c.start_s(j) & h.peak_s<c.stop_s(j));
   for w=1:3
    left=max(lo(k),ceil((a-ms(w)/1000-1e-10)*fs));
    right=min(hi(k),ceil(a*fs-1e-7)-1);
    for q=find(right>=left)'
     hit(offset+1-lo(k)+(left(q):right(q)),w)=true;
    end
   end
   x=round(t*fs); mask=x>=lo(k)&x<=hi(k);
   pos(mask)=offset+1+x(mask)-lo(k); offset=offset+len(k);
  end
  assert(all(pos>0)); used=used+numel(t);
  observed=observed+sum(hit(pos,:),1);
  sh=randi([30*fs,L-30*fs],1,B); shifts{i}(e,:)=sh;
  for b=1:200:B
   ids=b:b+199; idx=mod(pos-1+sh(ids),L)+1;
   for w=1:3
    N(i,ids,w)=N(i,ids,w)+sum(hit(idx+(w-1)*L),1);
   end
  end
 end
 assert(used==count(i) && all(observed==round(realP(i,:)*used)),char(s))
 N(i,:,:)=N(i,:,:)/used; fprintf('%s %d matched anchors verified\n',s,used)
end
save(fullfile(out,'draws.mat'),'N','realP','matched','count','shifts','ms','B','-v7')
writetable(table(names,count),fullfile(out,'manifest.csv'))
end
