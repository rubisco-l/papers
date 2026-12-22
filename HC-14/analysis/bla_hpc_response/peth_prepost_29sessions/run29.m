function run29
addpath('analysis/bla_hpc_response','analysis/bla_hpc_response/shared','analysis/ripple_detection')
base='result/bla_hpc_response';
out=fullfile(base,'peth_prepost_29sessions');
archive=getenv('HC14_ARCHIVE');
A=load(fullfile(archive,'AllRats-FinalType.mat'),'finalType');
I=load(fullfile(archive,'sessionindexing.mat'),'ratsessionindex','xmlpath');
F=readtable('result/ripple_detection/combined_32_20261218_01/buzcode/epoch_nrem_summary.csv','TextType','string','Delimiter',',','ReadVariableNames',true);
F=F(str2double(string(F.bla_missing))==0,:);
M=table();
for f=[fullfile(string(base),"session18_20261214_01","sessions18.csv"),"analysis/ripple_detection/session_manifest_20261218.csv"]
 lines=readlines(f,'EmptyLineRule','skip');
 for line=lines(2:end)'
  v=erase(split(line,","),'"');
  M=[M;table(v(1),v(2),v(3),v(5),'VariableNames',{'session','rat','hpc_shanks','states_file'})];
 end
end
[ok,loc]=ismember(M.session,F.session); assert(all(ok)&&numel(unique(loc))==29)
F=F(loc,:); T=M(:,1:2); T.qc=F.qc_pass; T.run_start_s=zeros(29,1); T.run_stop_s=T.run_start_s;
T.pre_pairs=T.run_start_s; T.post_pairs=T.run_start_s; T.pyr=T.run_start_s; T.int=T.run_start_s;
setenv('HC14_OUTPUT_DIR',out); cfg=config_bla_hpc_response(true);
rng(cfg.seed,'twister'); pairState=rng; rng(20261216,'twister'); shiftState=rng;
N=zeros(29,10000,2,2,2); Y=zeros(29,10,4,2,2);
edges=-.5:.01:.5; edges=edges(46:56);
for i=1:29
 s=T.session(i); rat=T.rat(i); checkpoint=fullfile(out,s+".mat");
 if isfile(checkpoint)
  d=load(checkpoint); T(i,:)=d.row; N(i,:,:,:,:)=d.nn; Y(i,:,:,:,:)=d.yy;
  pairState=d.pairState; shiftState=d.shiftState; continue
 end
 fprintf('Reading %s\n',s)
 stem=fullfile(cfg.data,rat,s,s);
 det=fullfile('result/ripple_detection',F.source_batch(i),s);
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
 rng(pairState); [p,c]=match_bla_events(bla,h,sort(vertcat(trains{:})),clean,fs,cfg); pairState=rng;
 p=p(p.group==1&isfinite(p.pseudo_s),:);
 T.run_start_s(i)=meta.intervals(1,2); T.run_stop_s(i)=meta.intervals(end,1);
 cat=splitlines(string(fileread(stem+".cat.evt"))); cat=cat(strlength(strtrim(cat))>0);
 times=sscanfTimes(cat);
 run=find(endsWith(strtrim(cat),'-run') & contains(cat,'beginning') & times>=T.run_start_s(i)-1e-6 & times<T.run_stop_s(i));
 assert(~isempty(run)&&all(diff(run)==2),char(s))
 assert(all(abs(times(run(2:end))-times(run(1:end-1)+1))<1e-6))
 T.run_start_s(i)=times(run(1)); T.run_stop_s(i)=times(run(end)+1);
 T.pre_pairs(i)=nnz(p.bla_s<T.run_start_s(i)); T.post_pairs(i)=nnz(p.bla_s>=T.run_stop_s(i));
 sizes=[T.pre_pairs T.post_pairs]; T.pyr(i)=nnz(cells(:,5)==1); T.int(i)=nnz(cells(:,5)==2);
 fprintf('%s pairs %d/%d units %d/%d\n',s,sizes(i,:),T.pyr(i),T.int(i))
 rng(shiftState); B=10000; margin=ceil(.625*fs)+1; audit=table();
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
 shiftState=rng; D.plan=plan; D.fs=fs;
 masks=[p.bla_s<T.run_start_s(i)&p.pseudo_s<T.run_start_s(i),p.bla_s>=T.run_stop_s(i)&p.pseudo_s>=T.run_stop_s(i)];
 assert(isequal(sum(masks),sizes(i,:)) && all(sum(masks,2)==1))
 for u=1:2
  hit=cells(:,5)==u; units=sum(hit); spikes{u}=sort(vertcat(trains{hit}));
  assert(units>0)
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

 nn=N(i,:,:,:,:); yy=Y(i,:,:,:,:); row=T(i,:);
 save(checkpoint,'nn','yy','row','audit','pairState','shiftState','p','-v7')
 fprintf('%s complete\n',s)
end
save(fullfile(out,'draws.mat'),'N','Y','-v7')
writetable(T,fullfile(out,'task.csv'))
end
function t=sscanfTimes(cat)
t=arrayfun(@(v) sscanf(char(v),'%f',1),cat)/1000;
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
