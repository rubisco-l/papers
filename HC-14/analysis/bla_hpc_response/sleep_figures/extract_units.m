function extract_units
addpath('analysis/bla_hpc_response','analysis/bla_hpc_response/shared','analysis/ripple_detection')
base='result/bla_hpc_response';
out=fullfile(base,'sleep_figures','cache');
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
 doc=xmlread(char(stem+".xml")); acq=doc.getElementsByTagName('acquisitionSystem').item(0);
 rate=str2double(char(acq.getElementsByTagName('samplingRate').item(0).getTextContent()));
 key=find(I.ratsessionindex(:,1)==str2double(extractAfter(rat,3)) & endsWith(regexprep(string(I.xmlpath),'[/\\]+$',''),s));
 assert(isscalar(key)); target=I.ratsessionindex(key,:);
 a=A.finalType; shanks=str2double(split(M.hpc_shanks(M.session==s),';'));
 cells=a(a(:,1)==target(1)&a(:,2)==target(2)&ismember(a(:,3),shanks)&ismember(a(:,5),[1 2]),:);
 trains=load_bla_hpc_units(stem,cells,rate);
 D=load(fullfile(base,'unit_danger','01_units',s+".mat"));
 R=load(fullfile(base,'peth_sleep_stages','03_rem','cache',s+".mat"));
 Q=load(fullfile(base,'peth_prepost_29sessions',s+".mat"));
 assert(isequal(D.cells,cells,R.cells))
 if i==1,rng(20261216,'twister');else
 prev=load(fullfile(base,'peth_prepost_29sessions',T.session(i-1)+".mat"),'shiftState');rng(prev.shiftState);end
 B=10000; U=height(cells); margin=ceil(.625*fs)+1;
 realC=zeros(U,2,2); nullC=zeros(U,B,2,2); n=zeros(2,2);
 nullC(:,:,:,1)=D.nullCount;
 curves=zeros(U,50,41,2); raster=cell(U,2); ints=find(cells(:,5)==2);
 edges=-.5:.01:.5; edges=edges(26:76);
 for stage=[3 5]
  clean=clean_nrem(readtable(M.states_file(i)),meta.intervals,mask,stage);
  if stage==3,p=Q.p;else,p=R.p;end
  for e=1:size(meta.intervals,1)
   a=meta.intervals(e,:); b=1+(a(1)>=T.run_stop_s(i)-1e-6);
   at=p.bla_s(p.bla_s>=a(1)&p.bla_s<a(2));
   grid=[];
   for j=find(clean(:,1)>=a(1)-1e-8 & clean(:,2)<=a(2)+1e-8)'
    grid=[grid;(ceil(clean(j,1)*fs)+margin:ceil(clean(j,2)*fs)-1-margin)'];
   end
   if isempty(grid),assert(isempty(at));continue;end
   for mode=1:2
    if mode==1
     if isempty(at),continue;end
     blocked=unique(round(h.peak_s*fs)+(-floor(.05*fs):floor(.05*fs)));
     g=grid(~ismember(grid,blocked)); L=numel(g);
     [ok,pos]=ismember(round(at*fs),g);assert(all(ok))
     if stage==3
      sh=randi([30*fs,L-30*fs],1,B); randi([30*fs,numel(grid)-30*fs],1,B);
     else,sh=R.shifts{e};end
     sel=1:U;
    else
     g=grid;L=numel(g);if L<=60*fs,continue;end
     [ok,pos]=ismember(round(h.peak_s*fs),g);pos=pos(ok);at=h.peak_s(ok);
     if isempty(at),continue;end
     state=rng;rng(300000+i*10000+stage*1000+e);sh=randi([30*fs,L-30*fs],1,B);rng(state)
     sel=ints';
    end
    n(b,mode)=n(b,mode)+numel(at); t=g/fs;
    if mode==1
     centers=[at reshape(t(mod(pos-1+sh(1:40),L)+1),[],40)];
    end
    for k=sel
     v=trains{k};v=v(v>=a(1)&v<=a(2));
     realC(k,b,mode)=realC(k,b,mode)+sum(diff(count_through(v,at+edges([21 31])),1,2));
     if mode==1
      histo=diff(count_through(v,centers(:)+edges),1,2);
      curves(k,:,:,b)=curves(k,:,:,b)+permute(sum(reshape(histo,numel(at),41,50),1),[1 3 2]);
      if cells(k,5)==2
       [r,c,w]=find(histo(1:numel(at),:));
       raster{k,b}=[raster{k,b};r(:)+n(b,1)-numel(at),c(:),w(:)];
      end
     end
    end
    if mode==1 && stage==3,continue;end
    cnt=zeros(L,numel(sel),'uint16');
    for j=1:numel(sel)
     v=trains{sel(j)};v=v(v>=a(1)&v<=a(2));
     cnt(:,j)=diff(count_through(v,t+edges([21 31])),1,2);
    end
    for j=1:500:B
     jj=j:j+499; idx=mod(pos-1+sh(jj),L)+1;
     for z=1:numel(sel)
      k=sel(z);nullC(k,jj,b,mode)=nullC(k,jj,b,mode)+sum(reshape(cnt(idx+(z-1)*L),size(idx)),1);
     end
    end
   end
  end
  if stage==3,assert(isequal(realC(:,:,1),D.realCount));assert(isequal(rng,Q.shiftState));end
 end
 assert(isequal(n(:,1)',D.n+R.n))
 for b=1:2
  for u=1:2
   sel=cells(:,5)==u;
   if R.n(b)>0
    assert(max(abs(sum(nullC(sel,:,b,1)-D.nullCount(sel,:,b),1)/(.1*sum(sel)*R.n(b))-R.N(:,b,u)'))<1e-7)
   end
  end
 end
 save(checkpoint,'cells','n','curves','raster','realC','nullC','-v7')
 fprintf('verified %s\n',s)
end
end
function out = clean_nrem(states, epochs, mask, stage)
% Keep one stage within detection epochs and split at either region's artifact intervals.
s = merge_intervals_matlab([states.start_s(states.buz_state==stage), ...
    states.end_s(states.buz_state==stage)]);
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
