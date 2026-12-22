function run_swr29
setenv('HC14_DATA_ROOT','/Volumes/datasave1/hc-14')
setenv('HC14_ARCHIVE',fullfile(getenv('HC14_DATA_ROOT'),'AllRats-Variables'))
addpath('analysis/bla_hpc_response/swr_ccg','analysis/bla_hpc_response/swr_wait_time')
addpath('analysis/bla_hpc_response','analysis/bla_hpc_response/shared','analysis/ripple_detection')
base='result/bla_hpc_response';
out=fullfile(base,'swr_29sessions');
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
if ~isfolder(out), mkdir(out); end
setenv('HC14_OUTPUT_DIR',out); cfg=config_bla_hpc_response(true); cfg.wait_bins_s=[.05 .1 .2];
rng(cfg.seed,'twister'); pairState=rng; P=table(); C=table();
for i=1:29
 s=T.session(i); rat=T.rat(i);
 fprintf('Reading %s\n',s)
 cache=fullfile(out,s+".mat"); if isfile(cache), load(cache,"q","c","ccg","pairState"); else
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
 events=p; name=s;
edges = -cfg.window_s:cfg.bin_s:cfg.window_s;
time = -cfg.window_s:cfg.bin_s:cfg.window_s;
matched = isfinite(events.pseudo_s);
anchors = [events.bla_s(matched); events.pseudo_s(matched)];
groups = repmat(events.group(matched),2,1);
roles = [ones(nnz(matched),1); 2*ones(nnz(matched),1)];

ccg = bla_hpc_swr_ccg(h.peak_s, anchors, groups, roles, edges, cfg.bin_s);
 z=struct('clean',c,'fs',fs,'bla',bla,'hpc',h,'pooled',sort(vertcat(trains{:})));
 [~,detail]=swr_wait_analysis(z,cfg);
 q=detail.pair_times; q.session=repmat(s,height(q),1);
 save(cache,"q","c","ccg","pairState"); end
 P=[P;q]; for g=1:3
 C=[C;table(repmat(s,100,1),repmat(cfg.group_names(g),100,1),(-495:10:495)',ccg(:,g,1),ccg(:,g,2),'VariableNames',{'session','group','lag_ms','real_hz','control_hz'})]; end
 cleanTabs{i}=c;
end
writetable(P,fullfile(out,'pairs.csv')); writetable(C,fullfile(out,'ccg.csv'));
writetable(F,fullfile(out,'inputs.csv'));
rng(20261216,'twister'); B=10000; ms=[50 100 200];
names=M.session;
N=zeros(29,B,3); realP=zeros(29,3); matched=realP; count=zeros(29,1); shifts=cell(29,1);
for i=1:29
 s=names(i); d=fullfile('result/ripple_detection',F.source_batch(i),s);
 meta=jsondecode(fileread(fullfile(d,'HPC_parameters.json')));
 fs=meta.sample_rate; m=.625+2/fs;
 h=readtable(fullfile(d,'HPC_epoch_events.csv'));
 c=cleanTabs{i};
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
