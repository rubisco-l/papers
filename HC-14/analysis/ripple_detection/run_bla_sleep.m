function run_bla_sleep()
% Exploratory BLA configurable-band event detection, adapting the HPC detector.
% Inputs: author BLA shank mappings, LFP and existing HPC artifact intervals.
% Output: regional event tables and provenance, without changing raw data.
cfg=bla_sleep_config();assert(~isfolder(cfg.output));mkdir(cfg.output);diary(fullfile(cfg.output,'matlab.log'));c=onCleanup(@()diary('off'));
addpath(genpath(cfg.buz));addpath(fullfile(cfg.root,'analysis','fig4c','compat'));addpath(fullfile(cfg.root,'analysis','fig2c_batch','compat'));
for i=1:numel(cfg.sessions)
 s=cfg.sessions{i};rat=s(1:5);idx=mod(i-1,3)+1;out=fullfile(cfg.output,s);mkdir(out);
 if strcmp(rat,'Rat08'),m=readtable(fullfile(cfg.root,'analysis','fig2c_batch','rat08_bla_shanks.csv'));shanks=m.shank(m.session==idx);else,m=load(fullfile(cfg.info,'Rat10-Info','Structures','BLA.mat'));shanks=m.BLA(m.BLA(:,1)==idx,2);end
 shank=min(shanks);m=load(fullfile(cfg.info,[rat '-Info'],'ShankChannels.mat'));ch=double(m.shankchannels(m.shankchannels(:,1)==shank,2));assert(isscalar(ch));
 if i==1,hpc=cfg.hpc_first;else,hpc=fullfile(cfg.hpc_batch,s);end
 p=jsondecode(fileread(fullfile(hpc,'detector_parameters.json')));masks=readtable(fullfile(hpc,'artifact_intervals.csv'));stem=fullfile(cfg.data,rat,s,s);xml=xmlread([stem '.xml']);acq=xml.getElementsByTagName('acquisitionSystem').item(0);nch=str2double(char(acq.getElementsByTagName('nChannels').item(0).getTextContent));fs=p.fs;assert(fs==1250);
 ev=table();diag=struct([]);
 for ep=1:size(p.intervals,1)
  interval=p.intervals(ep,:);start=round(interval(1)*fs);n=round(diff(interval)*fs);fprintf('%s channel %d epoch %d, %d samples\n',s,ch,ep,n);
  f=fopen([stem '.lfp'],'r','ieee-le');assert(f>=0);assert(fseek(f,2*(start*nch+ch),'bof')==0);x=double(fread(f,n,'*int16',2*(nch-1)));fclose(f);assert(numel(x)==n);
  a=[masks.start_s(masks.epoch==ep),masks.stop_s(masks.epoch==ep)];clean=[];v=interval(1);for j=1:size(a,1),if a(j,1)>v,clean(end+1,:)=[v a(j,1)];end;v=max(v,a(j,2));end;if v<interval(2),clean(end+1,:)=[v interval(2)];end
  if strcmp(cfg.baseline_mode,'sleep'),states=readtable(fullfile(cfg.states,s,'states_1s.csv'));sleep=merge_sleep(states,interval);clean=intersect_intervals(clean,sleep);assert(~isempty(clean),'No sleep samples for baseline');end
  t=(0:n-1)'/fs+interval(1);[r,d]=bz_FindRipples_cleanmask(x,t,'thresholds',[1 4],'durations',[30 130],'minDuration',20,'frequency',fs,'passband',cfg.passband,'EMGThresh',0,'saveMat',false,'show','off','restrict',clean);
  reject=false(numel(r.peaks),1);for j=1:numel(r.peaks),reject(j)=any(r.timestamps(j,1)<a(:,2)&r.timestamps(j,2)>a(:,1));end
  z=table(repmat(ep,sum(~reject),1),r.timestamps(~reject,1),r.peaks(~reject),r.timestamps(~reject,2),r.peakNormedPower(~reject),'VariableNames',{'epoch','start_s','peak_s','stop_s','peak_normed_power'});ev=[ev;z];d.epoch=ep;d.rejected_artifact_overlap=sum(reject);if isempty(diag),diag=d;else,diag(end+1)=d;end;clear x t
 end
 writetable(ev,fullfile(out,'bla_events.csv'));q=struct('session',s,'bla_shank',double(shank),'bla_channel0',ch,'bla_candidate_shanks',double(shanks(:)'),'channel_rule','representative channel of lowest numbered author-mapped BLA shank; no waveform-based optimization','hpc_source',hpc,'artifact_mask','same HPC-derived common-jump mask, BLA-specific artifacts not validated','passband_hz',cfg.passband,'thresholds_sd',[1 4],'merge_gap_ms',30,'duration_ms',[20 130],'noise_channel','none','baseline_mode',cfg.baseline_mode,'intervals',p.intervals,'diagnostics',diag);f=fopen(fullfile(out,'parameters.json'),'w');fwrite(f,jsonencode(q,PrettyPrint=true));fclose(f);
end
end

function merged=merge_sleep(states,epoch)
% Merge consecutive automatically scored REM/NREM bins within this epoch.
sel=ismember(states.buz_state,[3 5]) & states.end_s>epoch(1) & states.start_s<epoch(2);
a=max(states.start_s(sel),epoch(1));b=min(states.end_s(sel),epoch(2));merged=zeros(0,2);
for j=1:numel(a),if ~isempty(merged) && a(j)<=merged(end,2)+1e-9,merged(end,2)=max(merged(end,2),b(j));else,merged(end+1,:)=[a(j) b(j)];end,end
end
function out=intersect_intervals(a,b)
% Half-open interval intersection, sorted inputs.
out=zeros(0,2);i=1;j=1;while i<=size(a,1) && j<=size(b,1),left=max(a(i,1),b(j,1));right=min(a(i,2),b(j,2));if left<right,out(end+1,:)=[left right];end;if a(i,2)<b(j,2),i=i+1;else,j=j+1;end,end
end
