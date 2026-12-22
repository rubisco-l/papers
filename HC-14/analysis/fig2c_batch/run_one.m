function [T,qc]=run_one(cfg,rec,outputDir,cachedStage)
% Run official SleepScoreMaster, or resume validated saved scoring, then count spikes.
runTimer=tic; label=sprintf('Rat%02d',rec.rat); session=char(rec.session_name);info=fullfile(cfg.infoRoot,[label '-Info']);source=fullfile(cfg.dataRoot,label,session);
if nargin<4,cachedStage='';end
if isempty(cachedStage)
 stage=fullfile(outputDir,'staging',session);mkdir(stage);
 copyfile(fullfile(source,[session '.xml']),fullfile(stage,[session '.xml']));
 src=javaObject('java.io.File',fullfile(source,[session '.lfp']));dst=javaObject('java.io.File',fullfile(stage,[session '.lfp']));javaMethod('createSymbolicLink','java.nio.file.Files',dst.toPath(),src.toPath(),javaArray('java.nio.file.attribute.FileAttribute',0));
else
 stage=cachedStage;assert(isfile(fullfile(stage,[session '.SleepState.states.mat'])) && isfile(fullfile(stage,[session '.AccelerometerMotion.adapter.mat'])),'Cached scoring or motion missing');
end
shfile=load(fullfile(info,'ShankChannels.mat'));ch=double(shfile.shankchannels);
profileName=sprintf('rat%02d',rec.rat);assert(isfield(cfg.profiles,profileName),'Unknown rat profile');profile=cfg.profiles.(profileName);accel=profile.accelerometerChannels;hpShanks=profile.hippocampalShanks;
hpc=[];for h=hpShanks,hit=ch(ch(:,1)==h,2);assert(numel(hit)==1);hpc(end+1)=hit;end
xml=xmlread(fullfile(source,[session '.xml']));nch=str2double(char(xml.getElementsByTagName('nChannels').item(0).getTextContent));spikeFs=str2double(char(xml.getElementsByTagName('acquisitionSystem').item(0).getElementsByTagName('samplingRate').item(0).getTextContent));assert(all(accel<nch)&&all(hpc<nch)&&spikeFs>0);
errorFig=false;
if ~isempty(cachedStage)
 q=load(fullfile(stage,[session '.SleepState.states.mat']));S=q.SleepState;errorFig=true;
 assert(isequal(fileread(fullfile(stage,[session '.xml'])),fileread(fullfile(source,[session '.xml']))),'Cached and source XML differ');
 options=S.detectorinfo.detectionparms.userinputs;assert(strcmpi(options.MotionSource,'Accelerometer') && isequal(double(options.AccelerChans(:))',double(accel(:))') && isequal(double(options.SWChannels(:))',double(hpc(:))') && isequal(double(options.ThetaChannels(:))',double(hpc(:))'),'Cached scoring parameters differ');
else
try
 S=SleepScoreMaster(stage,'MotionSource','Accelerometer','AccelerChans',accel,'SWChannels',hpc,'ThetaChannels',hpc,'savedir',fullfile(outputDir,'staging'),'noPrompts',true,'saveLFP',true);
catch e
 statefile=fullfile(stage,[session '.SleepState.states.mat']);
 if isempty(e.stack)||~contains(e.stack(1).name,'ClusterStates_MakeFigure')||~isfile(statefile),rethrow(e);end
 f=fopen(fullfile(outputDir,'buzcode_figure_error.txt'),'w');fprintf(f,'%s',getReport(e,'extended'));fclose(f);q=load(statefile);S=q.SleepState;errorFig=true;
end
end
assert(isfield(S,'idx')&&isfield(S,'ints'));z=bz_INTtoIDX(S.ints,'statenames',{'WAKE','','NREM','','REM'});assert(isequal(S.idx.states(:),z.states(:))&&isequal(S.idx.timestamps(:),z.timestamps(:)),'IDX/interval mismatch');
times=double(S.idx.timestamps(:));states=double(S.idx.states(:));assert(numel(times)==numel(states)&&all(abs(diff(times)-1)<1e-9)&&all(ismember(states,[0 1 3 5])));starts=times-.5;ends=times+.5;st=table(starts,ends,states,'VariableNames',{'start_s','end_s','buz_state'});writetable(st,fullfile(outputDir,'states_1s.csv'));
fid=fopen(fullfile(source,[session '.cat.evt']));assert(fid>0,'Cannot open cat.evt; check data drive');ev=textscan(fid,'%f %[^\n]');fclose(fid);ets=ev{1}/1000; names=string(ev{2});run=false(size(times));sleep=false(size(times));
for i=1:2:numel(ets)-1,inside=starts>=ets(i)&ends<=ets(i+1);nm=lower(names(i));if contains(nm,'sleep'),sleep=sleep|inside;elseif contains(nm,'run'),run=run|inside;end,end
assert(any(run)&&any(sleep),'Missing sleep or run epoch');runWake=mean(states(run)==1);runRem=mean(states(run)==5);
ref=load(fullfile(info,[label '-StatesFR.mat']));ref=ref.StatesFR;ref=ref(ref(:,2)==rec.session_index,:);types=load(fullfile(info,[label '-SpikeParameters.mat']));types=types.SpikeParameters;
shanks=str2double(split(rec.bla_shanks,';'));rows=struct([]);countsByState=[sum(states==1),sum(states==3),sum(states==5)];assert(all(countsByState>0),'Missing sleep states');
for sh=shanks(:)'
 stem=fullfile(source,session);res=readmatrix(sprintf('%s.res.%d',stem,sh),'FileType','text');clu=readmatrix(sprintf('%s.clu.%d',stem,sh),'FileType','text');clu=clu(2:end);assert(numel(res)==numel(clu)&&all(diff(res)>=0));
 idx=floor((double(res)-round(starts(1)*spikeFs))/spikeFs)+1;valid=idx>=1&idx<=numel(states);idx(~valid)=1;rs=ref(ref(:,3)==sh,:);
 for i=1:size(rs,1)
  key=types(:,1)==rec.session_index & types(:,2)==sh & types(:,3)==rs(i,4);assert(sum(key)==1,'Cell type mismatch');cl=rs(i,4);count=zeros(1,3);for k=1:3,codes=[1 3 5];count(k)=sum(valid&states(idx)==codes(k)&clu==cl);end
  row=struct('rat',rec.rat,'session_index',rec.session_index,'session_name',rec.session_name,'shank',sh,'cluster',cl,'cell_type',types(key,end),'wake_spikes',count(1),'nrem_spikes',count(2),'rem_spikes',count(3),'wake_hz',count(1)/countsByState(1),'nrem_hz',count(2)/countsByState(2),'rem_hz',count(3)/countsByState(3),'author_wake_hz',rs(i,8),'author_nrem_hz',rs(i,7),'author_rem_hz',rs(i,6));rows=[rows;row]; %#ok<AGROW>
 end
end
T=struct2table(rows);assert(height(T)==rec.expected_cells,'Mismatch vs BLA metadata');writetable(T,fullfile(outputDir,'cell_rates.csv'));
metric=S.detectorinfo.detectionparms.SleepScoreMetrics;h=metric.histsandthreshs; m=load(fullfile(stage,[session '.AccelerometerMotion.adapter.mat']));m=m.motion; epochSleep=false(size(m.timestamps));epochRun=epochSleep;for i=1:2:numel(ets)-1,inside=m.timestamps>=ets(i)&m.timestamps<ets(i+1);nm=lower(names(i));if contains(nm,'sleep'),epochSleep=epochSleep|inside;elseif contains(nm,'run'),epochRun=epochRun|inside;end,end
motionSleep=median(m.variance_raw(epochSleep));motionRun=median(m.variance_raw(epochRun));qc=struct('rat',rec.rat,'session',session,'elapsed_seconds',toc(runTimer),'expected_cells',rec.expected_cells,'computed_cells',height(T),'hpcCandidates0',hpc,'SWchannel0',metric.SWchanID,'THchannel0',metric.THchanID,'accelerometerChannels0',accel,'stateSeconds',struct('wake',countsByState(1),'nrem',countsByState(2),'rem',countsByState(3),'unclassified',sum(states==0)),'run_wake_fraction',runWake,'run_rem_fraction',runRem,'motion_median_run',motionRun,'motion_median_sleep',motionSleep,'motion_threshold',h.MotionThresh,'slowwave_threshold',h.swthresh,'theta_threshold',h.THthresh,'qc_pass',runWake>=cfg.runWakeReviewThreshold && motionRun>motionSleep,'figure_error_after_save',errorFig,'cachedScoringDirectory',string(cachedStage),'buzcode_revision',cfg.buzcodeRevision,'classification','Automatic scoring; no manual validation; tracking run wake fraction is only a coarse quality check');
f=fopen(fullfile(outputDir,'qc.json'),'w');fwrite(f,jsonencode(qc,PrettyPrint=true));fclose(f);save(fullfile(outputDir,'session_results.mat'),'T','st','qc','-v7.3');
end
