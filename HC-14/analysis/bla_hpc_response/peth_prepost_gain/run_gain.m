function run_gain
addpath('analysis/bla_hpc_response','analysis/bla_hpc_response/shared','analysis/ripple_detection')
cfg=config_gain; src=cfg.src; out=cfg.out;
if ~isfolder(out), mkdir(out); end
diary(fullfile(out,'run.log')); guard=onCleanup(@()diary('off'));
ref=load(fullfile(src,'draws.mat'),'Y');
archive=cfg.archive;
A=load(fullfile(archive,'AllRats-FinalType.mat'),'finalType');
I=load(fullfile(archive,'sessionindexing.mat'),'ratsessionindex','xmlpath');
F=readtable(cfg.index,'TextType','string','Delimiter',',','ReadVariableNames',true);
F=F(str2double(string(F.bla_missing))==0,:);
M=table();
for f=cfg.manifests
 lines=readlines(f,'EmptyLineRule','skip');
 for line=lines(2:end)'
  v=erase(split(line,","),'"');
  M=[M;table(v(1),v(2),v(3),v(5),'VariableNames',{'session','rat','hpc_shanks','states_file'})];
 end
end
[ok,loc]=ismember(M.session,F.session); assert(all(ok)&&numel(unique(loc))==29)
F=F(loc,:);
T=readtable(fullfile(src,'task.csv'),'TextType','string');
assert(isequal(T.session,M.session))
rng(cfg.seed,'twister')
for i=1:29
 s=T.session(i); rat=T.rat(i);
 if ~isempty(cfg.sessions)
  if ~ismember(s,cfg.sessions), continue; end
  if i>1
   prior=load(fullfile(src,T.session(i-1)+".mat"),'shiftState');
   rng(prior.shiftState);
  end
 end
 d=load(fullfile(src,s+".mat"),'p','shiftState'); p=d.p;
 fprintf('Reading %s\n',s)
 stem=fullfile(cfg.data,rat,s,s);
 det=fullfile(cfg.detection,F.source_batch(i),s);
 meta=jsondecode(fileread(fullfile(det,'HPC_parameters.json')));
 bp=jsondecode(fileread(fullfile(det,'BLA_parameters.json')));
 fs=meta.sample_rate; assert(isequal(bp.intervals,meta.intervals)&&fs==bp.sample_rate)
 h=sortrows(readtable(fullfile(det,'HPC_epoch_events.csv')),'peak_s');
 bla=sortrows(readtable(fullfile(det,'BLA_epoch_events.csv')),'peak_s');
 hm=readtable(fullfile(det,'HPC_artifact_intervals.csv')); bm=readtable(fullfile(det,'BLA_artifact_intervals.csv'));
 mask=merge_intervals_matlab([hm.start_s hm.stop_s;bm.start_s bm.stop_s]);
 clean=clean_nrem(readtable(M.states_file(i)),meta.intervals,mask);
 doc=xmlread(char(stem+".xml")); acq=doc.getElementsByTagName('acquisitionSystem').item(0);
 rate=str2double(char(acq.getElementsByTagName('samplingRate').item(0).getTextContent()));
 key=find(I.ratsessionindex(:,1)==str2double(extractAfter(rat,3)) & endsWith(regexprep(string(I.xmlpath),'[/\\]+$',''),s));
 assert(isscalar(key)); target=I.ratsessionindex(key,:);
 a=A.finalType; shanks=str2double(split(M.hpc_shanks(M.session==s),';'));
 cells=a(a(:,1)==target(1)&a(:,2)==target(2)&ismember(a(:,3),shanks)&ismember(a(:,5),[1 2]),:);
 trains=load_bla_hpc_units(stem,cells,rate);
 sizes=[T.pre_pairs(i) T.post_pairs(i)];
 c=array2table(clean,'VariableNames',{'start_s','stop_s'});
 B=cfg.draws; margin=ceil(.625*fs)+1;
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
  end
 end
 assert(total==height(p))

 assert(isequal(rng,d.shiftState))
 % Expected sampling frequency for original Shuffle A, for each sleep epoch.
 grids=cell(2,1); weights=grids;
 for z=plan
  if z.mode~=1, continue; end
  t=double(z.grid)/fs; L=numel(t); b=1+(min(t)>=T.run_stop_s(i));
  assert(b==2 || max(t)<T.run_start_s(i))
  freq=zeros(L,1);
  for k=1:500:B
   ids=mod(z.pos-1+z.shift(k:k+499),L)+1;
   freq=freq+accumarray(ids(:),1,[L,1]);
  end
  grids{b}=[grids{b};t(:)]; weights{b}=[weights{b};freq];
 end
 edges=(-200:200)/100; lag=edges(1:end-1)+.005;
 raw=nan(height(cells),400,2); exposure=zeros(2,400);
 seconds=nan(2,2); counts=nan(height(cells),2,2); rates=nan(height(cells),3,2);
 err=0;
 for b=1:2
  if b==1, sel=p.bla_s<T.run_start_s(i); intervals=clean(clean(:,2)<=T.run_start_s(i),:);
  else, sel=p.bla_s>=T.run_stop_s(i); intervals=clean(clean(:,1)>=T.run_stop_s(i),:); end
  at=p.bla_s(sel); assert(numel(at)==sizes(b))
  bounds=clean(p.segment(sel),:);
  valid=at+edges(1:end-1)>=bounds(:,1) & at+edges(2:end)<=bounds(:,2);
  exposure(b,:)=sum(valid); assert(all(exposure(b,151:250)==sizes(b)))
  exclude=[bla.start_s-cfg.buffer bla.stop_s+cfg.buffer];
  for j=1:2
   if j==2, exclude=[exclude;h.start_s-cfg.buffer h.stop_s+cfg.buffer]; end
   % Sweep edges of clean intervals and the union of buffered ripples.
   ex=merge_intervals_matlab(exclude);
   [v,o]=sort([intervals(:);ex(:)]);
   signs=ones(size(intervals,1),1)*[1 -1];
   neg=ones(size(ex,1),1)*[-1 1];
   w=[signs(:);neg(:)]; keep=cumsum(w(o))==1;
   span=[v(1:end-1) v(2:end)]; span=span(keep(1:end-1)&diff(v)>0,:);
   seconds(j,b)=sum(diff(span,1,2)); assert(seconds(j,b)>0)
   for u=1:numel(trains)
    counts(u,j,b)=sum(diff(count_through(trains{u},span),1,2));
   end
   rates(:,j,b)=counts(:,j,b)/seconds(j,b);
  end
  t=grids{b}; assert(sum(weights{b})==B*sizes(b))
  for u=1:numel(trains)
   sp=trains{u};
   raw(u,:,b)=sum(diff(count_through(sp,at+edges),1,2).*valid)./(.01*exposure(b,:));
   rates(u,3,b)=weights{b}'*diff(count_through(sp,t+[-.05 .05]),1,2)/(.1*B*sizes(b));
  end
  for j=1:2
   hit=cells(:,5)==j;
   err=max([err,abs(mean(raw(hit,196:205,b),1)-ref.Y(i,:,1,b,j)), ...
      abs(mean(rates(hit,3,b))-mean(ref.Y(i,:,3,b,j)))]);
  end
 end
 fprintf('%s units %d error %.3g\n',s,numel(trains),err)
 assert(err<1e-8)
 save(fullfile(out,s+".mat"),'cells','raw','rates','seconds','counts','lag','exposure','err')
end
end
function out = clean_nrem(states, epochs, mask)
% Keep NREM within detection epochs and split at either region's artifact intervals.
s = merge_intervals_matlab([states.start_s(states.buz_state==3), ...
    states.end_s(states.buz_state==3)]);
out = zeros(0,2);
for e = 1:size(epochs,1)
    a = [max(s(:,1),epochs(e,1)), min(s(:,2),epochs(e,2))];
    a = a(a(:,2)>a(:,1),:);
    for i = 1:size(a,1)
        left = a(i,1);
        right = a(i,2);
        overlaps = mask(mask(:,2)>left & mask(:,1)<right,:);
        for j = 1:size(overlaps,1)
            if overlaps(j,1) > left
                out(end+1,:) = [left min(right,overlaps(j,1))];
            end
            left = max(left,overlaps(j,2));
        end
        if left < right
            out(end+1,:) = [left right];
        end
    end
end
assert(~isempty(out));
end
