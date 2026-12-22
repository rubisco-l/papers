function detect_ripple_pilot()
% Detect a single session using local Buzcode. Paths are provided in environment.
dataRoot=getenv('HC14_DATA_ROOT'); buzRoot=getenv('HC14_BUZCODE_ROOT'); selectorRoot=getenv('HC14_SELECTOR_ROOT'); out=getenv('HC14_OUTPUT_DIR');
assert(~isempty(dataRoot)&&~isempty(buzRoot)&&~isempty(selectorRoot)&&~isempty(out),'Set HC14_DATA_ROOT, HC14_BUZCODE_ROOT, HC14_SELECTOR_ROOT, HC14_OUTPUT_DIR');
assert(~isfolder(out),'Output directory already exists'); mkdir(out);
addpath(genpath(buzRoot));addpath(selectorRoot);
session='Rat08-20130708'; d=fullfile(dataRoot,'Rat08',session); stem=fullfile(d,session); xml=xmlread([stem '.xml']);
acq=xml.getElementsByTagName('acquisitionSystem').item(0); nch=str2double(char(acq.getElementsByTagName('nChannels').item(0).getTextContent)); fp=xml.getElementsByTagName('fieldPotentials').item(0); fs=str2double(char(fp.getElementsByTagName('lfpSamplingRate').item(0).getTextContent));
fid=fopen([stem '.cat.evt']);assert(fid>=0);c=onCleanup(@()fclose(fid));raw=textscan(fid,'%f %[^\n]'); clear c
v=raw{1}/1000; labels=lower(string(raw{2})); intervals=[];
for i=1:2:numel(v)-1
 if contains(labels(i),'sleep'), intervals(end+1,:)=[v(i),v(i+1)]; end %#ok<AGROW>
end
assert(size(intervals,1)==2);
% Four HPC candidates are representative channels from the author ShankChannels.mat
candidates=[16 21 7 13]; start=round((intervals(1,1)+intervals(1,2))/2*fs)-round(60*fs); n=120*fs; x=zeros(n,numel(candidates),'single');
for k=1:numel(candidates),x(:,k)=single(readChannel([stem '.lfp'],nch,candidates(k),start,n));end
[selected,scores]=bz_GetBestRippleChan(struct('data',x,'channels',candidates));clear x
writetable(table(candidates',scores(:),'VariableNames',{'channel0','mean_median_rms_ratio'}),fullfile(out,'channel_selection.csv'));
all=table();
for j=1:size(intervals,1)
 start=round(intervals(j,1)*fs); n=round(diff(intervals(j,:))*fs); x=readChannel([stem '.lfp'],nch,selected,start,n); t=(0:n-1)'/fs+intervals(j,1);
 [r,diag]=bz_FindRipples_diagnostic(double(x),t,'thresholds',[1 4],'durations',[30 130],'minDuration',20,'frequency',fs,'passband',[100 200],'EMGThresh',0,'saveMat',false,'show','off');
 z=table(repmat(j,numel(r.peaks),1),r.timestamps(:,1),r.peaks(:),r.timestamps(:,2),r.peakNormedPower(:),'VariableNames',{'epoch','start_s','peak_s','stop_s','peak_normed_power'}); all=[all;z]; %#ok<AGROW>
 f=fopen(fullfile(out,sprintf('epoch_%d_diagnostics.json',j)),'w');fwrite(f,jsonencode(diag,PrettyPrint=true));fclose(f);clear x t r
end
writetable(all,fullfile(out,'detected_events.csv'));
info=struct('session',session,'lfp_fs',fs,'lfp_channels',nch,'candidate_channel0',candidates,'selected_channel0',selected,'selector','mean/median RMS on first sleep central 120 s; 140-180 Hz','sleep_intervals_s',intervals,'passband_hz',[100 200],'thresholds_sd',[1 4],'min_inter_event_ms',30,'min_duration_ms',20,'max_duration_ms',130,'noise_control','none: author control channel not established','baseline','separately per entire sleep epoch','detector','local bz_FindRipples_diagnostic based on Buzcode');
f=fopen(fullfile(out,'detector_parameters.json'),'w');fwrite(f,jsonencode(info,PrettyPrint=true));fclose(f);
end
function x=readChannel(path,nch,ch,start,n)
f=fopen(path,'r','ieee-le');assert(f>=0);c=onCleanup(@()fclose(f));assert(fseek(f,2*(start*nch+ch),'bof')==0);x=fread(f,n,'*int16',2*(nch-1));assert(numel(x)==n,'Short read');
end
