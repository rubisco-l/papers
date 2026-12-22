function extract_rem
addpath('analysis/bla_hpc_response','analysis/bla_hpc_response/shared','analysis/ripple_detection')
base='result/bla_hpc_response';
out=fullfile(base,'peth_sleep_stages','03_rem','cache');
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

T=readtable(fullfile(base,'peth_prepost_29sessions','task.csv'),'TextType','string');
assert(isequal(T.session,M.session))
for i=1:29
 s=T.session(i); rat=T.rat(i); checkpoint=fullfile(out,s+".mat");
 if isfile(checkpoint),continue;end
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
 rng(80100+i); [p,c]=match_bla_events(bla,h,sort(vertcat(trains{:})),clean,fs,cfg);
 p=p(p.group==1&isfinite(p.pseudo_s),:);

 rng(99100+i); B=10000; margin=ceil(.625*fs)+1;
 N=zeros(B,2,2); Y=zeros(10,2,2,2); edges=-.5:.01:.5;edges=edges(46:56);
 eligible=false(height(p),1); audit=[]; shifts={};
 for u=1:2
  sp{u}=sort(vertcat(trains{cells(:,5)==u}));
 end
 for e=1:size(meta.intervals,1)
  b=meta.intervals(e,:); at=round(p.bla_s(p.bla_s>=b(1)&p.bla_s<b(2))*fs);
  if isempty(at), continue; end

  ix=find(c.start_s>=b(1)-1e-8 & c.stop_s<=b(2)+1e-8);
  blocks=cell(numel(ix),1);
  for j=1:numel(ix)
   k=ix(j); blocks{j}=uint32((ceil(c.start_s(k)*fs)+margin:ceil(c.stop_s(k)*fs)-1-margin)');
  end
  grid=vertcat(blocks{:});
  blocked=unique(round(h.peak_s*fs)+(-floor(.05*fs):floor(.05*fs)));
  iso=~ismember(grid,uint32(blocked));

  g=grid(iso); [ok,pos]=ismember(uint32(at),g); assert(all(ok))
  L=numel(g); phase=1+(b(1)>=T.run_stop_s(i)-1e-6);
  audit=[audit;e phase numel(at) L/fs L>60*fs];
  if L<=60*fs,continue;end
  eligible=eligible|(p.bla_s>=b(1)&p.bla_s<b(2));
  shift=randi([30*fs,L-30*fs],1,B); shifts{e}=shift;
  freq=zeros(L,1); t=double(g)/fs;
  for k=1:500:B
   ids=mod(pos-1+shift(k:k+499),L)+1;
   freq=freq+accumarray(ids(:),1,[L 1]);
  end
  for u=1:2
   units=sum(cells(:,5)==u);
   bins=count_through(sp{u},t+edges(1)); first=bins;
   for k=1:10
    last=count_through(sp{u},t+edges(k+1));
    Y(k,2,phase,u)=Y(k,2,phase,u)+freq'*(last-bins)/(.01*units*B);
    bins=last;
   end
   cnt=bins-first;
   for k=1:500:B
    j=k:k+499; ids=mod(pos-1+shift(j),L)+1;
    N(j,phase,u)=N(j,phase,u)+sum(reshape(cnt(ids),size(ids)),1)'/(.1*units);
   end
  end
 end
 p=p(eligible,:); n=[nnz(p.bla_s<T.run_start_s(i)) nnz(p.bla_s>=T.run_stop_s(i))];
 assert(sum(n)==height(p))
 raw=zeros(height(cells),26,2); rates=nan(height(cells),2); seconds=zeros(1,2);
 for b=1:2
  if b==1, sel=p.bla_s<T.run_start_s(i); intervals=clean(clean(:,2)<=T.run_start_s(i)+1e-6,:);
  else,sel=p.bla_s>=T.run_stop_s(i); intervals=clean(clean(:,1)>=T.run_stop_s(i)-1e-6,:);end
  if n(b)==0,continue;end
  at=p.bla_s(sel);
  ex=merge_intervals_matlab([bla.start_s-.1 bla.stop_s+.1;h.start_s-.1 h.stop_s+.1]);
  [v,o]=sort([intervals(:);ex(:)]);
  signs=ones(size(intervals,1),1)*[1 -1]; neg=ones(size(ex,1),1)*[-1 1];
  w=[signs(:);neg(:)]; keep=cumsum(w(o))==1;
  span=[v(1:end-1) v(2:end)]; span=span(keep(1:end-1)&diff(v)>0,:);
  seconds(b)=sum(diff(span,1,2)); assert(seconds(b)>0)
  for k=1:numel(trains)
   rates(k,b)=sum(diff(count_through(trains{k},span),1,2))/seconds(b);
   raw(k,:,b)=mean(diff(count_through(trains{k},at+(-13:13)/100),1,2),1)/.01;
  end
  for u=1:2
   Y(:,1,b,u)=mean(diff(count_through(sp{u},at+edges),1,2),1)'/(.01*sum(cells(:,5)==u));
   Y(:,2,b,u)=Y(:,2,b,u)/n(b); N(:,b,u)=N(:,b,u)/n(b);
   assert(abs(mean(N(:,b,u))-mean(Y(:,2,b,u)))<1e-8)
  end
 end
 save(checkpoint,'Y','N','n','raw','rates','seconds','cells','audit','shifts','p','-v7')
 fprintf('%s REM %d/%d verified\n',s,n)
end
end
function out = clean_nrem(states, epochs, mask)
% Keep REM within detection epochs and split at either region's artifact intervals.
s = merge_intervals_matlab([states.start_s(states.buz_state==5), ...
    states.end_s(states.buz_state==5)]);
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

end
