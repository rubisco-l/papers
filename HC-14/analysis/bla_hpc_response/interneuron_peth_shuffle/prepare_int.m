function prepare_int
% Construct two epoch clocks using the same matched isolated BLA anchors.
src='result/bla_hpc_response/session18_20261214_01';
out='result/bla_hpc_response/interneuron_peth_shuffle';
if ~isfolder(out), mkdir(out); end
rng(20261216,'twister'); B=10000;
T=readtable(fullfile(src,'matched','session_summary.csv'),'TextType','string');
T=T(T.group=="isolated",:); audit=table();
for i=1:height(T)
 s=T.level(i); root=fullfile(src,'matched','sessions',s);
 p=readtable(fullfile(root,'event_pairs.csv'));
 p=p(p.group==1 & isfinite(p.pseudo_s),:);
 c=readtable(fullfile(root,'clean_nrem.csv'));
 h=readtable(fullfile(src,'inputs',s,'HPC_epoch_events.csv'));
 meta=jsondecode(fileread(fullfile(src,'inputs',s,'HPC_parameters.json')));
 fs=meta.sample_rate; margin=ceil(.625*fs)+1;
 assert(height(p)==T.matched(i))
 plan=struct([]); total=0;
 for e=1:size(meta.intervals,1)
  b=meta.intervals(e,:); at=round(p.bla_s(p.bla_s>=b(1)&p.bla_s<b(2))*fs);
  if isempty(at), continue; end
  total=total+numel(at);
  ix=find(c.start_s>=b(1)-1e-8 & c.stop_s<=b(2)+1e-8);
  blocks=cell(numel(ix),1);
  for j=1:numel(ix)
   k=ix(j); blocks{j}=uint32((ceil(c.start_s(k)*fs)+margin:ceil(c.stop_s(k)*fs)-1-margin)');
  end
  grid=vertcat(blocks{:});
  blocked=unique(round(h.peak_s*fs)+(-floor(.05*fs):floor(.05*fs)));
  iso=~ismember(grid,uint32(blocked));
  for mode=1:2
   g=grid; if mode==1, g=g(iso); end
   [ok,pos]=ismember(uint32(at),g); assert(all(ok),char(s))
   L=numel(g); assert(L>60*fs,'Short epoch %s %d',s,e)
   shift=randi([30*fs,L-30*fs],1,B);
   k=numel(plan)+1;
   plan(k).grid=g; plan(k).pos=pos; plan(k).shift=shift; plan(k).mode=mode;
   plan(k).epoch=e;
   audit=[audit;table(s,e,mode,numel(at),L/fs,min(min(shift,L-shift))/fs, ...
   'VariableNames',{'session','epoch','mode','events','seconds','min_shift_s'})];
  end
 end
 assert(total==height(p))
 save(fullfile(out,s+".mat"),'plan','fs','-v7')
end
writetable(audit,fullfile(out,'epochs.csv'))
writetable(T(:,{'level','rat','matched','int_units','int_difference_hz_per_unit'}),fullfile(out,'baseline.csv'))
for n=[18 17]
 x=T.int_difference_hz_per_unit(T.level~="Rat08-20130712"|n==18);
 fprintf('n=%d median=%g P=%g\n',n,median(x),int_rank(x))
end
end
