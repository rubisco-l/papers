function audit_nonhpc_control()
% Explore Buzcode's noise option on two BLA contacts for the same post-sleep.
data=getenv('HC14_DATA_ROOT');buz=getenv('HC14_BUZCODE_ROOT');sel=getenv('HC14_SELECTOR_ROOT');out=getenv('HC14_OUTPUT_DIR');pilot=getenv('HC14_PILOT_DIR');audit=getenv('HC14_AUDIT_DIR');
assert(~isempty(data)&&~isempty(buz)&&~isempty(sel)&&~isempty(out)&&~isempty(pilot)&&~isempty(audit));assert(~isfolder(out));mkdir(out);addpath(genpath(buz));addpath(sel);addpath(fullfile(fileparts(fileparts(mfilename('fullpath'))),'fig2c_batch','compat'));
p=jsondecode(fileread(fullfile(pilot,'detector_parameters.json')));bl=jsondecode(fileread(fullfile(audit,'ch7_median_minute_diagnostics.json')));range=p.sleep_intervals_s(2,:);fs=p.lfp_fs;nch=p.lfp_channels;start=round(range(1)*fs);n=round(diff(range)*fs);t=(0:n-1)'/fs+range(1);stem=fullfile(data,'Rat08','Rat08-20130708','Rat08-20130708');x=double(readChannel([stem '.lfp'],nch,7,start,n));
for ch=[48 57]
 fprintf('Testing noise control channel %d\n',ch);noise=double(readChannel([stem '.lfp'],nch,ch,start,n));
 [r,d]=bz_FindRipples_diagnostic(x,t,'thresholds',[1 4],'durations',[30 130],'minDuration',20,'frequency',fs,'passband',[100 200],'EMGThresh',0,'saveMat',false,'show','off','restrict',reshape(bl.sensitivity_details.intervals,1,2),'noise',noise);
 name=sprintf('ch7_noise%d',ch);writetable(table(r.timestamps(:,1),r.peaks(:),r.timestamps(:,2),r.peakNormedPower(:),'VariableNames',{'start_s','peak_s','stop_s','peak_normed_power'}),fullfile(out,[name '_events.csv']));
 if isfield(r,'noise')
  writetable(table(r.noise.times(:,1),r.noise.peaks(:),r.noise.times(:,2),'VariableNames',{'start_s','peak_s','stop_s'}),fullfile(out,[name '_rejected.csv']));
 end
 f=fopen(fullfile(out,[name '_diagnostics.json']),'w');fwrite(f,jsonencode(d,PrettyPrint=true));fclose(f);clear noise
end
end
function x=readChannel(path,nch,ch,start,n)
f=fopen(path,'r','ieee-le');assert(f>=0);c=onCleanup(@()fclose(f));assert(fseek(f,2*(start*nch+ch),'bof')==0);x=fread(f,n,'*int16',2*(nch-1));assert(numel(x)==n);
end
