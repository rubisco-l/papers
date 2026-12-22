function ripple_detect_core(session,opts)
% Exploratory artifact-masked baseline; original LFP remains unchanged.
data=getenv('HC14_DATA_ROOT');buz=getenv('HC14_BUZCODE_ROOT');sel=getenv('HC14_SELECTOR_ROOT');out=getenv('HC14_OUTPUT_DIR');info=getenv('HC14_INFO_ROOT');
if nargin<1,session='Rat08-20130708';end
if nargin<2,opts=struct();end
if ~isfield(opts,'noise_channel0'),opts.noise_channel0=[];end
if ~isfield(opts,'noise_structure'),opts.noise_structure='';end
if ~isempty(opts.noise_channel0),assert(isscalar(opts.noise_channel0)&&isfinite(opts.noise_channel0)&&opts.noise_channel0>=0&&mod(opts.noise_channel0,1)==0&&~isempty(opts.noise_structure),'Invalid noise configuration');end
assert(numel(session)==14 && any(strcmp(session(1:5),{'Rat08','Rat10','Rat11'})),'Unsupported session');
assert(~isempty(data)&&~isempty(buz)&&~isempty(sel)&&~isempty(out)&&~isempty(info));assert(~isfolder(out));mkdir(out);diary(fullfile(out,'run.log'));diaryCleanup=onCleanup(@()diary('off'));
addpath(genpath(buz));addpath(sel);here=fileparts(mfilename('fullpath'));addpath(fullfile(fileparts(here),'fig2c_batch','compat'));addpath(fullfile(fileparts(here),'fig4c','compat'));
rat=session(1:5);stem=fullfile(data,rat,session,session);xml=xmlread([stem '.xml']);acq=xml.getElementsByTagName('acquisitionSystem').item(0);nch=str2double(char(acq.getElementsByTagName('nChannels').item(0).getTextContent));fp=xml.getElementsByTagName('fieldPotentials').item(0);fs=str2double(char(fp.getElementsByTagName('lfpSamplingRate').item(0).getTextContent));assert(fs==1250);
if isfield(opts,'candidate_channel0')
 candidates=double(opts.candidate_channel0(:))';assert(strcmp(rat,'Rat11')&&numel(candidates)==4&&all(candidates>=0 & candidates<nch),'Invalid explicit candidates');
else
 channels=load(fullfile(info,[rat '-Info'],'ShankChannels.mat')); if strcmp(rat,'Rat08'),shanks=1:4;else,shanks=17:20;end;candidates=zeros(1,4);for k=1:4,z=channels.shankchannels(channels.shankchannels(:,1)==shanks(k),2);assert(numel(z)==1);candidates(k)=z;end
end
fid=fopen([stem '.cat.evt']);assert(fid>=0);cleanup=onCleanup(@()fclose(fid));v=textscan(fid,'%f %[^\n]');clear cleanup;times=v{1}/1000;names=lower(string(v{2}));epochs=[];for i=1:2:numel(times)-1,if contains(names(i),'sleep'),epochs(end+1,:)=[times(i),times(i+1)];end,end
assert(size(epochs,1)>=2 && all(diff(epochs,1,2)>0));start=round(mean(epochs(1,:))*fs)-60*fs;n=120*fs;window=zeros(n,numel(candidates),'single');for i=1:numel(candidates),window(:,i)=single(readChannel([stem '.lfp'],nch,candidates(i),start,n));end
[selected,scores]=bz_GetBestRippleChan(struct('data',window,'channels',candidates));[~,rank]=sort(scores,'descend');assert(selected==candidates(rank(1))&&numel(unique(candidates))==4&&all(isfinite(scores)),'Invalid channel selection');otherChannel=candidates(rank(2));clear window
maskSource=[];maskPair=[selected otherChannel];selectionRule='highest and second-highest 120 s selector scores; adaptation for new sessions';
if isfield(opts,'forced_channel0')
 assert(isfield(opts,'reference_run')&&isscalar(opts.forced_channel0)&&opts.forced_channel0>=0&&opts.forced_channel0<nch,'Invalid forced channel or reference');
 ref=jsondecode(fileread(fullfile(opts.reference_run,'detector_parameters.json')));assert(strcmp(ref.session,session)&&isequal(ref.intervals,epochs),'Reference session/epochs mismatch');
 maskSource=readtable(fullfile(opts.reference_run,'artifact_intervals.csv'));maskPair=ref.jump_channel0;selected=opts.forced_channel0;selectionRule='fixed channel comparison; artifact mask copied from reference';
end
writetable(table(candidates',scores(:),'VariableNames',{'channel0','mean_median_rms_ratio'}),fullfile(out,'channel_selection.csv'));
eventsAll=table();masks=table();noiseRejected=table();diagnostics=struct([]);
if ~isempty(opts.noise_channel0),assert(opts.noise_channel0<nch && ~ismember(opts.noise_channel0,candidates),'Noise channel must be outside HPC candidates');end
for ep=1:size(epochs,1)
 interval=epochs(ep,:);start=round(interval(1)*fs);n=round(diff(interval)*fs);fprintf('Read epoch %d\n',ep);x=double(readChannel([stem '.lfp'],nch,selected,start,n));
 % Same-sample raw jump above 1000 ADC on both HPC channels; expand by 1 s.
 if isempty(maskSource)
  other=double(readChannel([stem '.lfp'],nch,otherChannel,start,n));jump=find(abs(diff(x))>1000 & abs(diff(other))>1000)+1;clear other
  [artifact,clean]=maskintervals(jump,fs,interval);jumpCount=numel(jump);
 else
  artifact=[maskSource.start_s(maskSource.epoch==ep),maskSource.stop_s(maskSource.epoch==ep)];assert(all(artifact(:,1)>=interval(1)&artifact(:,2)<=interval(2)),'Reference mask outside epoch');clean=cleanfrommask(artifact,interval);jumpCount=NaN;
 end
 t=(0:n-1)'/fs+interval(1);fprintf('Epoch %d: %d mask intervals\n',ep,size(artifact,1));
 baseline=clean;if isfield(opts,'baseline_windows'),assert(size(opts.baseline_windows,1)==size(epochs,1)&&size(opts.baseline_windows,2)==2,'One baseline per epoch required');baseline=opts.baseline_windows(ep,:);assert(baseline(1)>=interval(1)&&baseline(2)<=interval(2)&&abs(diff(baseline)-60)<1e-8,'Baseline must be 60 s in corresponding epoch');assert(~any(baseline(1)<artifact(:,2)&baseline(2)>artifact(:,1)),'Baseline overlaps artifact mask');end
 noiseOpts={};if ~isempty(opts.noise_channel0),noise=double(readChannel([stem '.lfp'],nch,opts.noise_channel0,start,n));noiseOpts={'noise',noise};end
 [r,d]=bz_FindRipples_cleanmask(x,t,'thresholds',[1 4],'durations',[30 130],'minDuration',20,'frequency',fs,'passband',[100 200],'EMGThresh',0,'saveMat',false,'show','off','restrict',baseline,noiseOpts{:});
 clear noise noiseOpts
 if ~isempty(opts.noise_channel0) && isfield(r,'noise') && ~isempty(r.noise.times)
  nr=size(r.noise.times,1);nrej=false(nr,1);for ii=1:nr,nrej(ii)=any(r.noise.times(ii,1)<artifact(:,2)&r.noise.times(ii,2)>artifact(:,1));end
  nz=table(repmat(ep,nr,1),r.noise.times(:,1),r.noise.peaks(:),r.noise.times(:,2),nrej,'VariableNames',{'epoch','start_s','peak_s','stop_s','artifact_overlap'});noiseRejected=[noiseRejected;nz];
 end
 % Exclude candidate intervals overlapping any marked artifact interval.
 rej=false(numel(r.peaks),1);for i=1:numel(r.peaks),rej(i)=any(r.timestamps(i,1)<artifact(:,2)&r.timestamps(i,2)>artifact(:,1));end
 z=table(repmat(ep,numel(r.peaks),1),r.timestamps(:,1),r.peaks(:),r.timestamps(:,2),r.peakNormedPower(:),rej,'VariableNames',{'epoch','start_s','peak_s','stop_s','peak_normed_power','artifact_overlap'});eventsAll=[eventsAll;z]; %#ok<AGROW>
 z=table(repmat(ep,size(artifact,1),1),artifact(:,1),artifact(:,2),'VariableNames',{'epoch','start_s','stop_s'});masks=[masks;z]; %#ok<AGROW>
 d.epoch=ep;d.jump_samples=jumpCount;d.mask_intervals=size(artifact,1);d.mask_seconds=sum(diff(artifact,1,2));d.clean_seconds=sum(diff(clean,1,2));d.candidates_before_overlap_exclusion=numel(r.peaks);d.rejected_artifact_overlap=sum(rej);if isempty(diagnostics),diagnostics=d;else,diagnostics(end+1)=d;end %#ok<AGROW>
 clear x t
end
if ~isempty(opts.noise_channel0),if isempty(noiseRejected),noiseRejected=table('Size',[0 5],'VariableTypes',{'double','double','double','double','logical'},'VariableNames',{'epoch','start_s','peak_s','stop_s','artifact_overlap'});end;writetable(noiseRejected,fullfile(out,'noise_rejected_events.csv'));end
writetable(eventsAll,fullfile(out,'candidate_events.csv'));writetable(eventsAll(~eventsAll.artifact_overlap,1:5),fullfile(out,'detected_events.csv'));writetable(masks,fullfile(out,'artifact_intervals.csv'));
p=struct('session',session,'fs',fs,'selected_channel0',selected,'jump_channel0',maskPair,'candidate_channel0',candidates,'candidate_scores',scores,'jump_channel_selection',selectionRule,'jump_threshold_adc_per_sample',1000,'jump_rule','both channels same sampling instant; strict > threshold','padding_seconds',1,'intervals',epochs,'baseline','mean/SD from all sleep samples excluding artifact intervals','post_detection','discard candidates overlapping artifact intervals','passband_hz',[100 200],'thresholds_sd',[1 4],'merge_gap_ms',30,'duration_ms',[20 130],'nonhippocampal_noise_control',struct('channel0',opts.noise_channel0,'putative_structure',opts.noise_structure,'normalization','control full-epoch mean, hippocampal clean-baseline SD'),'diagnostics',diagnostics);
if isfield(opts,'reference_run'),p.reference_run=opts.reference_run;end
if isfield(opts,'baseline_windows'),p.baseline='one preselected 60-second NREM window per sleep epoch, no mask overlap';p.baseline_windows=opts.baseline_windows;end
f=fopen(fullfile(out,'detector_parameters.json'),'w');fwrite(f,jsonencode(p,PrettyPrint=true));fclose(f);
end
function [bad,good]=maskintervals(jumps,fs,epoch)
if isempty(jumps),bad=zeros(0,2);good=epoch;return,end
t=epoch(1)+(jumps-1)/fs;left=max(epoch(1),t-1);right=min(epoch(2),t+1);bad=[];a=left(1);b=right(1);for i=2:numel(t),if left(i)<=b,b=max(b,right(i));else,bad(end+1,:)=[a b];a=left(i);b=right(i);end,end;bad(end+1,:)=[a b];
good=[];a=epoch(1);for i=1:size(bad,1),if bad(i,1)>a,good(end+1,:)=[a bad(i,1)];end;a=bad(i,2);end;if a<epoch(2),good(end+1,:)=[a epoch(2)];end
end
function good=cleanfrommask(bad,epoch)
good=[];a=epoch(1);for i=1:size(bad,1),if bad(i,1)>a,good(end+1,:)=[a bad(i,1)];end;a=bad(i,2);end;if a<epoch(2),good(end+1,:)=[a epoch(2)];end
end
function x=readChannel(path,nch,ch,start,n)
f=fopen(path,'r','ieee-le');assert(f>=0);c=onCleanup(@()fclose(f));assert(fseek(f,2*(start*nch+ch),'bof')==0);x=fread(f,n,'*int16',2*(nch-1));assert(numel(x)==n);
end
