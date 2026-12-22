function audit_ripple_channel_baseline()
% Controlled candidate-channel and normalization experiments for post-sleep.
data=getenv('HC14_DATA_ROOT'); buz=getenv('HC14_BUZCODE_ROOT'); sel=getenv('HC14_SELECTOR_ROOT'); out=getenv('HC14_OUTPUT_DIR'); original=getenv('HC14_PILOT_DIR');
assert(~isempty(data)&&~isempty(buz)&&~isempty(sel)&&~isempty(out)&&~isempty(original));assert(~isfolder(out));mkdir(out);addpath(genpath(buz));addpath(sel);addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'fig2c_batch','compat'));
session='Rat08-20130708';stem=fullfile(data,'Rat08',session,session);p=jsondecode(fileread(fullfile(original,'detector_parameters.json')));old=jsondecode(fileread(fullfile(original,'epoch_1_diagnostics.json'))); fs=p.lfp_fs;nch=p.lfp_channels;interval=p.sleep_intervals_s(2,:); n=round(diff(interval)*fs);start=round(interval(1)*fs);t=(0:n-1)'/fs+interval(1); candidates=p.candidate_channel0(:)';
% Same selector, same 120-second central window, but taken from post-sleep.
selStart=start+floor((n-120*fs)/2);xs=zeros(120*fs,numel(candidates),'single');for i=1:numel(candidates),xs(:,i)=single(readChannel([stem '.lfp'],nch,candidates(i),selStart,120*fs));end
[best,scores]=bz_GetBestRippleChan(struct('data',xs,'channels',candidates));writetable(table(candidates',scores(:),repmat(best,numel(candidates),1),'VariableNames',{'channel0','post_mean_median_rms_ratio','post_best_channel0'}),fullfile(out,'post_channel_selection.csv'));clear xs
for i=1:numel(candidates)
 ch=candidates(i);fprintf('Channel %d loading\n',ch);x=double(readChannel([stem '.lfp'],nch,ch,start,n));
 % Independent full-epoch detection on the same physical samples and settings.
 runCase(x,t,fs,out,sprintf('ch%d_full',ch),{},[]);
 if ch==7
  % Calculate the local 60 s standard deviation of the very same smoothed
  % squared Buzcode filtered signal; select the median-SD minute as a sensitivity test.
  fil=bz_Filter(x,'filter','butter','passband',[100 200],'order',3);power=conv(fil.^2,ones(11,1)/11,'same');num=floor(numel(power)/(60*fs)); sd=zeros(num,1);means=sd;for k=1:num,ix=(k-1)*60*fs+(1:60*fs);sd(k)=std(power(ix));means(k)=mean(power(ix));end
  cutoff=median(sd);[~,medianidx]=min(abs(sd-cutoff));chosen=false(num,1);chosen(medianidx)=true;starts=interval(1)+(0:num-1)'*60; intervals=[starts(chosen) starts(chosen)+60];
  writetable(table(starts,means,sd,chosen,'VariableNames',{'start_s','mean_power','sd_power','selected_for_baseline'}),fullfile(out,'ch7_minute_power.csv'));clear power fil
  runCase(x,t,fs,out,'ch7_median_minute',{'restrict',intervals},struct('median_60s_sd',cutoff,'intervals',intervals));
  % Buzcode stdev option only replaces the SD, not the post-sleep mean.
  runCase(x,t,fs,out,'ch7_presleep_sd',{'stdev',old.baseline_sd_smoothed_power},struct('presleep_sd',old.baseline_sd_smoothed_power));
 end
 clear x
end
end
function runCase(x,t,fs,out,name,extra,info)
fprintf('Detecting %s\n',name);[r,d]=bz_FindRipples_diagnostic(x,t,'thresholds',[1 4],'durations',[30 130],'minDuration',20,'frequency',fs,'passband',[100 200],'EMGThresh',0,'saveMat',false,'show','off',extra{:});
writetable(table(r.timestamps(:,1),r.peaks(:),r.timestamps(:,2),r.peakNormedPower(:),'VariableNames',{'start_s','peak_s','stop_s','peak_normed_power'}),fullfile(out,[name '_events.csv']));
d.sensitivity_details=info;f=fopen(fullfile(out,[name '_diagnostics.json']),'w');fwrite(f,jsonencode(d,PrettyPrint=true));fclose(f);
end
function x=readChannel(path,nch,ch,start,n)
f=fopen(path,'r','ieee-le');assert(f>=0);c=onCleanup(@()fclose(f));assert(fseek(f,2*(start*nch+ch),'bof')==0);x=fread(f,n,'*int16',2*(nch-1));assert(numel(x)==n);
end
