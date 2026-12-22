function score_sessions(outputDir)
% Score configured sessions only; no firing-rate calculation. Raw data read-only.
cfg=batch_config();here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));
assert(isfile(fullfile(cfg.buzcodeRoot,'detectors','detectStates','SleepScoreMaster','SleepScoreMaster.m')),'Buzcode SleepScoreMaster is missing');
addpath(genpath(cfg.buzcodeRoot));addpath(here,'-begin');addpath(fullfile(here,'compat'),'-begin');set(groot,'defaultFigureVisible','off');
if nargin<1,outputDir=fullfile(root,'result','sleep_states',['run_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);end
assert(~isfolder(outputDir),'Output already exists');mkdir(outputDir);
compatDir=prepare_sleep_metrics_compat(cfg.buzcodeRoot,fullfile(outputDir,'metrics_compat'));addpath(compatDir,'-begin');
cacheRoot=getenv('HC14_SLEEP_CACHE_ROOT');status=struct([]);
for k=1:numel(cfg.sleepSessions)
 session=char(cfg.sleepSessions{k});s=struct('session',string(session),'status',"failed",'message',"",'qc_pass',false);out=fullfile(outputDir,'sessions',session);mkdir(out);
 try
  qc=score_one(cfg,session,out,cacheRoot);s.status="complete";s.qc_pass=qc.qc_pass;
 catch e
  s.message=string(e.message);f=fopen(fullfile(out,'failure.txt'),'w');fprintf(f,'%s',getReport(e,'extended'));fclose(f);fprintf(2,'FAILED %s: %s\n',session,e.message);
 end
 status=[status;s];writetable(struct2table(status),fullfile(outputDir,'session_status.csv')); %#ok<AGROW>
end
provenance=struct('created',char(datetime('now','TimeZone','local')),'matlab',version,'config',cfg,'channelConfigCSV',fileread(fullfile(here,'sleep_session_channels.csv')),'metrics_compat','vector orientation fix; generated source in metrics_compat','cache_root',cacheRoot,'code_revision',gitRevision(root),'note','Automatic state estimates; no independent annotation; check per-session QC and channel assumptions');
f=fopen(fullfile(outputDir,'run_summary.json'),'w');fwrite(f,jsonencode(provenance,PrettyPrint=true));fclose(f);disp(struct2table(status));fprintf('OUTPUT_DIR %s\n',outputDir);
end

function qc=score_one(cfg,session,out,cacheRoot)
assert(numel(session)==14 && startsWith(session,'Rat'),'Invalid session name');rat=session(1:5);stem=fullfile(cfg.dataRoot,rat,session,session);
for suffix={'.lfp','.xml','.cat.evt'},assert(isfile([stem suffix{1}]),'Missing %s',[stem suffix{1}]);end
resolved=resolve_sleep_channels(cfg,session);hpc=resolved.hippocampalChannels0;channelSource=resolved.channelSource;accel=resolved.accelerometerChannels0;
stage=fullfile(out,'staging',session);mkdir(stage);copyfile([stem '.xml'],fullfile(stage,[session '.xml']));
cacheNote='none';
if ~isempty(cacheRoot)
 cached=fullfile(cacheRoot,'sessions',session,'staging',session);cacheLFP=fullfile(cached,[session '.SleepScoreLFP.LFP.mat']);cachedXML=fullfile(cached,[session '.xml']);
 assert(isfile(cacheLFP)&&isfile(cachedXML),'Requested LFP cache is missing for %s',session);
 assert(strcmp(fileread(cachedXML),fileread([stem '.xml'])),'Cached XML differs from source');
 previousConfig=fullfile(cacheRoot,'provenance','sleep_session_channels.csv');assert(isfile(previousConfig)&&strcmp(fileread(previousConfig),fileread(resolved.configFile)),'Cached channel configuration differs');
 cacheSource=javaObject('java.io.File',fullfile(cached,[session '.lfp']));currentSource=javaObject('java.io.File',[stem '.lfp']);
 assert(strcmp(char(cacheSource.getCanonicalPath()),char(currentSource.getCanonicalPath())),'Cached raw LFP path differs');
 q=load(cacheLFP,'SleepScoreLFP');assert(isfield(q,'SleepScoreLFP')&&ismember(q.SleepScoreLFP.SWchanID,hpc)&&ismember(q.SleepScoreLFP.THchanID,hpc),'Cached selected channels do not match configured candidates');
 copyfile(cacheLFP,fullfile(stage,[session '.SleepScoreLFP.LFP.mat']));cacheNote=cacheLFP;
end
src=javaObject('java.io.File',[stem '.lfp']);dst=javaObject('java.io.File',fullfile(stage,[session '.lfp']));javaMethod('createSymbolicLink','java.nio.file.Files',dst.toPath(),src.toPath(),javaArray('java.nio.file.attribute.FileAttribute',0));
figError=false;
try
 S=SleepScoreMaster(stage,'MotionSource','Accelerometer','AccelerChans',accel,'SWChannels',hpc,'ThetaChannels',hpc,'savedir',fullfile(out,'staging'),'noPrompts',true,'saveLFP',true);
catch e
 sf=fullfile(stage,[session '.SleepState.states.mat']);if isempty(e.stack)||~contains(e.stack(1).name,'ClusterStates_MakeFigure')||~isfile(sf),rethrow(e);end
 f=fopen(fullfile(out,'buzcode_figure_error.txt'),'w');fprintf(f,'%s',getReport(e,'extended'));fclose(f);q=load(sf);S=q.SleepState;figError=true;
end
assert(isfield(S,'idx')&&isfield(S,'ints'));z=bz_INTtoIDX(S.ints,'statenames',{'WAKE','','NREM','','REM'});assert(isequal(S.idx.states(:),z.states(:))&&isequal(S.idx.timestamps(:),z.timestamps(:)),'IDX/interval mismatch');
times=double(S.idx.timestamps(:));states=double(S.idx.states(:));assert(numel(times)==numel(states)&&all(abs(diff(times)-1)<1e-9)&&all(ismember(states,[0 1 3 5])));starts=times-.5;ends=times+.5;writetable(table(starts,ends,states,'VariableNames',{'start_s','end_s','buz_state'}),fullfile(out,'states_1s.csv'));
f=fopen([stem '.cat.evt']);assert(f>0);ev=textscan(f,'%f %[^\n]');fclose(f);ets=ev{1}/1000;names=lower(string(ev{2}));run=false(size(times));sleep=run;
for i=1:2:numel(ets)-1,inside=starts>=ets(i)&ends<=ets(i+1);if contains(names(i),'sleep'),sleep=sleep|inside;elseif contains(names(i),'run'),run=run|inside;end,end
assert(any(run)&&any(sleep),'Missing sleep/run epoch');m=load(fullfile(stage,[session '.AccelerometerMotion.adapter.mat']));m=m.motion;mr=false(size(m.timestamps));ms=mr;
for i=1:2:numel(ets)-1,inside=m.timestamps>=ets(i)&m.timestamps<ets(i+1);if contains(names(i),'sleep'),ms=ms|inside;elseif contains(names(i),'run'),mr=mr|inside;end,end
medRun=median(m.variance_raw(mr));medSleep=median(m.variance_raw(ms));metric=S.detectorinfo.detectionparms.SleepScoreMetrics;h=metric.histsandthreshs;runWake=mean(states(run)==1);
qc=struct('session',session,'hpcCandidates0',hpc,'hpcSource',channelSource,'accelerometerChannels0',accel,'motionSourceNote',resolved.motionSourceNote,'hippocampalShanks',resolved.hippocampalShanks,'channelConfigFile',resolved.configFile,'authorHpcMapping',resolved.authorHpcMapping,'acquisitionIni',resolved.iniFile,'hippocampalTab',resolved.hippocampalTab,'SWchannel0',metric.SWchanID,'THchannel0',metric.THchanID,'stateSeconds',struct('wake',sum(states==1),'nrem',sum(states==3),'rem',sum(states==5),'unclassified',sum(states==0)),'run_wake_fraction',runWake,'motion_median_run',medRun,'motion_median_sleep',medSleep,'motion_threshold',h.MotionThresh,'slowwave_threshold',h.swthresh,'theta_threshold',h.THthresh,'qc_pass',runWake>=cfg.runWakeReviewThreshold && medRun>medSleep && h.THthresh>0,'figure_error_after_save',figError,'cacheLFPSource',cacheNote,'metricsCompatibility','vector orientation fix','classification','Automatic; coarse checks are not independent validation');
f=fopen(fullfile(out,'qc.json'),'w');fwrite(f,jsonencode(qc,PrettyPrint=true));fclose(f);
end
function revision=gitRevision(root)
[status,result]=system(sprintf('git -C "%s" rev-parse HEAD',root));if status==0,revision=strtrim(result);else,revision='unavailable';end
end
