function run_reciprocal()
% Reciprocal event-locked cell firing; inputs/outputs and caveats in README.
cfg=reciprocal_config();addpath(fullfile(cfg.root,'analysis','ripple_detection'));
assert(~isfolder(cfg.output),'Output exists');mkdir(cfg.output);diary(fullfile(cfg.output,'run.log'));diaryCleanup=onCleanup(@()diary('off'));
if isfolder(cfg.archive)
 authorDir=cfg.archive;
 authorInputs={fullfile(authorDir,'AllRats-FinalType.mat'),fullfile(authorDir,'sessionindexing.mat')};
else
 tmp=tempname;mkdir(tmp);cleanup=onCleanup(@()rmdir(tmp,'s'));
 assert(~contains(cfg.archive,'''')&&~contains(tmp,'''') );cmd=sprintf('tar -xzf ''%s'' -C ''%s'' AllRats-Variables/AllRats-FinalType.mat AllRats-Variables/sessionindexing.mat',cfg.archive,tmp);[rc,msg]=system(cmd);assert(rc==0,'%s',msg);
 authorDir=fullfile(tmp,'AllRats-Variables');authorInputs={cfg.archive};
end
f=load(fullfile(authorDir,'AllRats-FinalType.mat'));si=load(fullfile(authorDir,'sessionindexing.mat'));types=f.finalType;
m=load_manifest(cfg.manifest,cfg.events);
inputs=[authorInputs,{cfg.manifest}];
if ~isempty(cfg.extra_manifest)
 extra=load_manifest(cfg.extra_manifest,cfg.extra_events);
 extra=extra(extra.bla_shanks~="unavailable" & extra.hpc_shanks~="unavailable",:);
 m=[m;extra];inputs{end+1}=cfg.extra_manifest;
end
assert(numel(unique(m.session))==height(m),'Duplicate sessions');
cellrows={};sessionrows={};curves={};
for ii=1:height(m)
 name=char(m.session(ii));eventroot=char(m.events_root(ii));ratname=char(m.rat(ii));rat=str2double(ratname(4:end));stem=fullfile(cfg.data,ratname,name,name); state=char(m.states_file(ii));if ~startsWith(state,filesep),state=fullfile(cfg.root,state);end
 idx=find(si.ratsessionindex(:,1)==rat & endsWith(regexprep(string(si.xmlpath),'[/\\]+$',''),name));assert(numel(idx)==1,'Archive session missing or ambiguous %s',name);sess=si.ratsessionindex(idx,2);
 catfile=[stem '.cat.evt'];fid=fopen(catfile);assert(fid>=0);c=textscan(fid,'%f %s %s %s');fclose(fid);assert(mod(numel(c{1}),2)==0);sleep=[];
 for i=1:2:numel(c{1}),assert(strcmp(c{2}{i},'beginning')&&strcmp(c{2}{i+1},'end')&&strcmp(c{4}{i},c{4}{i+1}));if endsWith(c{4}{i},'sleep'),sleep(end+1,:)=[c{1}(i),c{1}(i+1)]/1000;end,end
 sleep=merge_intervals_matlab(sleep);if ~strcmp(cfg.scope,'recording'),st=readtable(state);statecode=3;if strcmp(cfg.scope,'rem'),statecode=5;elseif strcmp(cfg.scope,'sleep'),statecode=[3 5];end;selected=ismember(st.buz_state,statecode);state_intervals=merge_intervals_matlab([st.start_s(selected),st.end_s(selected)]);eligible=intersection(state_intervals,sleep);else,eligible=sleep;end;xmlfile=[stem '.xml'];doc=xmlread(xmlfile);acq=doc.getElementsByTagName('acquisitionSystem').item(0);fs=str2double(char(acq.getElementsByTagName('samplingRate').item(0).getTextContent()));assert(fs>0);
 masks=[];for reg={'BLA','HPC'},mp=fullfile(eventroot,name,[reg{1} '_artifact_intervals.csv']);mt=readtable(mp);masks=[masks;[mt.start_s mt.stop_s]];inputs{end+1}=mp;end
 clean=subtract(eligible,merge_intervals_matlab(masks));assert(~isempty(clean));inputs=[inputs,{catfile,xmlfile}];if ~strcmp(cfg.scope,'recording'),inputs{end+1}=state;end
 for ai=1:2
  if ai==1,anchor='BLA';target='HPC';shanks=str2double(split(m.hpc_shanks(ii),';'));else,anchor='HPC';target='BLA';shanks=str2double(split(m.bla_shanks(ii),';'));end
  ep=fullfile(eventroot,name,[anchor '_' cfg.event_baseline '_events.csv']);et=readtable(ep);inputs{end+1}=ep;ev=[et.start_s et.peak_s et.stop_s];
  idx1=interval_idx(ev(:,1),clean);idx2=interval_idx(ev(:,3)-1e-9,clean);ev=ev(idx1>0 & idx1==idx2,:);rip=merge_intervals_matlab(ev(:,[1 3]));baseline=subtract(clean,merge_intervals_matlab([ev(:,1)-cfg.buffer_s ev(:,3)+cfg.buffer_s]));tb=sum(diff(baseline,1,2));tr=sum(diff(rip,1,2));assert(tb>0&&tr>0);
  peak=ev(:,2);p1=interval_idx(peak-cfg.window_s,clean);p2=interval_idx(peak+cfg.window_s-1e-9,clean);peak=peak(p1>0&p1==p2);
  cells=types(types(:,1)==rat & types(:,2)==sess & ismember(types(:,3),shanks) & ismember(types(:,5),[1 2]),:);assert(~isempty(cells),'No classified cells in %s %s',name,target);
  sessionrows(end+1,:)={name,rat,sess,anchor,target,size(ev,1),numel(peak),sum(diff(clean,1,2)),tb,tr,size(cells,1)};
  for sh=unique(cells(:,3))'
   rf=sprintf('%s.res.%d',stem,sh);cf=sprintf('%s.clu.%d',stem,sh);inputs=[inputs,{rf,cf}];res=readmatrix(rf,'FileType','text')/fs;clu=readmatrix(cf,'FileType','text');clu=clu(2:end);assert(numel(res)==numel(clu)&&all(diff(res)>=0));
   cc=cells(cells(:,3)==sh,:);for ci=1:size(cc,1)
    cluster=cc(ci,4);sp=res(clu==cluster);nb=sum(interval_idx(sp,baseline)>0);nr=sum(interval_idx(sp,rip)>0);mu=nb/tb*tr;pi=NaN;pd=NaN;label='untestable';
    if nb>0 && nr>0,pi=gammainc(mu,nr,'lower');pd=gammainc(mu,nr+1,'upper');label='none';if pi<cfg.pvalue,label='up';elseif pd<cfg.pvalue,label='down';end,end
    cellrows(end+1,:)={rat,name,sess,anchor,target,sh,cluster,cc(ci,5),nb,nr,nb/tb,nr/tr,pi,pd,label};
    if ~strcmp(label,'none')&&~strcmp(label,'untestable')&&~isempty(peak)
      edges=-cfg.window_s:cfg.bin_s:cfg.window_s;h=zeros(1,numel(edges)-1);
      for z=1:numel(peak),lo=lowerbound(sp,peak(z)-cfg.window_s);hi=lowerbound(sp,peak(z)+cfg.window_s)-1;if hi>=lo,h=h+histcounts(sp(lo:hi)-peak(z),edges);end,end
      v=h/(numel(peak)*cfg.bin_s)/(nb/tb);if max(v)>min(v),v=(v-min(v))/(max(v)-min(v));curves(end+1,:)={anchor,cc(ci,5),label,v,name,sh,cluster};end
    end
   end
  end
  fprintf('%s %s %d events %d cells\n',name,anchor,size(ev,1),size(cells,1));
 end
end
ct=cell2table(cellrows,'VariableNames',{'rat','session','session_index','anchor','target','shank','cluster','cell_type','baseline_spikes','event_spikes','baseline_hz','event_hz','p_increase','p_decrease','classification'});st=cell2table(sessionrows,'VariableNames',{'session','rat','session_index','anchor','target','events','peth_events','clean_eligible_seconds','baseline_seconds','event_seconds','cells'});writetable(ct,fullfile(cfg.output,'cells.csv'));writetable(st,fullfile(cfg.output,'sessions.csv'));
plotrows={};fig=figure('Visible','off','Color','w','Position',[0 0 1600 850]);tiledlayout(2,4,'TileSpacing','compact');for ai=1:2,if ai==1,anchor='BLA';target='HPC';else,anchor='HPC';target='BLA';end;for j=1:4,typ=1+(j>2);if mod(j,2),label='up';else,label='down';end;sel=strcmp(curves(:,1),anchor)&cell2mat(curves(:,2))==typ&strcmp(curves(:,3),label);v=curves(sel,4);nexttile;if ~isempty(v),mat=vertcat(v{:});[~,order]=max(mat,[],2);[~,order]=sort(order);indices=find(sel);for z=1:numel(order),entry=curves(indices(order(z)),:);plotrows(end+1,:)={anchor,typ,label,z,entry{5},entry{6},entry{7}};end;imagesc(linspace(-.495,.495,size(mat,2)),1:size(mat,1),mat(order,:));colormap(turbo);clim([0 1]);end;xline(0,'w-');title(sprintf('%s to %s, type %d %s (n=%d)',anchor,target,typ,label,numel(v)));xlabel('Time from event trough (s)');ylabel('Cells');ax=gca;ax.XColor='k';ax.YColor='k';ax.Title.Color='k';ax.XLabel.Color='k';ax.YLabel.Color='k';end,end;exportgraphics(fig,fullfile(cfg.output,'reciprocal_heatmaps.png'),'Resolution',180);close(fig);if ~isempty(plotrows),writetable(cell2table(plotrows,'VariableNames',{'anchor','cell_type','classification','plot_row','session','shank','cluster'}),fullfile(cfg.output,'heatmap_rows.csv'));end
notes={['Analysis scope: ' cfg.scope '; sleep=REM+NREM, recording includes possible Wake'],'Union of BLA and HPC artifact masks; events and plotting windows must be fully within one clean interval','BLA 100-300 Hz events are exploratory and not validated local ripples','Inclusive Poisson tails approximate unavailable author poissonTest; no across-cell correction; same data used for selection and plot','Per-cell min-max over displayed 1 s; 10 ms bins; no smoothing','Rat11 BLA mappings depend on metadata alignment; archive session index was independently matched by name','Rat08-20130712 sleep-state QC did not pass; interpret cautiously'};
analysis_provenance(cfg.output,cfg,unique(inputs),{[mfilename('fullpath') '.m'],fullfile(fileparts(mfilename('fullpath')),'reciprocal_config.m'),fullfile(cfg.root,'analysis','ripple_detection','merge_intervals_matlab.m'),fullfile(cfg.root,'analysis','ripple_detection','analysis_provenance.m'),fullfile(cfg.root,'analysis','ripple_detection','file_sha256.m')},notes);
fprintf('Completed: %s\n',cfg.output);
end
function m=load_manifest(path,events_root)
% Read a session mapping and attach its detection directory.
opt=detectImportOptions(path,'Delimiter',',');
opt=setvartype(opt,opt.VariableNames,'string');
m=readtable(path,opt);
m.events_root=repmat(string(events_root),height(m),1);
end
function out=intersection(a,b)
out=zeros(0,2);for i=1:size(a,1),for j=1:size(b,1),x=max(a(i,1),b(j,1));y=min(a(i,2),b(j,2));if y>x,out(end+1,:)=[x y];end,end,end;out=merge_intervals_matlab(out);
end
function out=subtract(a,b)
out=zeros(0,2);j=1;for i=1:size(a,1),x=a(i,1);y=a(i,2);while j<=size(b,1)&&b(j,2)<=x,j=j+1;end;k=j;while k<=size(b,1)&&b(k,1)<y,if b(k,1)>x,out(end+1,:)=[x min(y,b(k,1))];end;x=max(x,b(k,2));if x>=y,break,end;k=k+1;end;if x<y,out(end+1,:)=[x y];end,end
end
function idx=interval_idx(t,a)
if isempty(a),idx=zeros(size(t));return,end;edges=reshape(a',1,[]);[~,~,bin]=histcounts(t,edges);ok=bin>0&mod(bin,2)==1;idx=zeros(size(t));idx(ok)=(bin(ok)+1)/2;idx(t>=a(end,2))=0;
end
function n=lowerbound(x,v)
l=1;r=numel(x)+1;while l<r,m=floor((l+r)/2);if x(m)<v,l=m+1;else,r=m;end,end;n=l;
end
