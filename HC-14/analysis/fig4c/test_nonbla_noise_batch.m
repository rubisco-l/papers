function test_nonbla_noise_batch()
% Batch non-BLA noise control tests, preserving prior HPC masks and baseline.
data=getenv('HC14_DATA_ROOT');buz=getenv('HC14_BUZCODE_ROOT');sel=getenv('HC14_SELECTOR_ROOT');out=getenv('HC14_OUTPUT_DIR');assert(~isempty(data)&&~isempty(buz)&&~isempty(sel)&&~isempty(out)&&isfolder(out));manifest=readtable(fullfile(out,'control_manifest.csv'),'TextType','string');assert(height(manifest)==5);diary(fullfile(out,'matlab.log'));cleanup=onCleanup(@()diary('off'));
addpath(genpath(buz));addpath(sel);here=fileparts(mfilename('fullpath'));addpath(fullfile(fileparts(here),'fig2c_batch','compat'));addpath(fullfile(here,'compat'));
only=getenv('HC14_ONLY_SESSION');
for j=1:height(manifest)
 row=manifest(j,:);if ~isempty(only)&&~strcmp(char(row.session),only),continue;end;name=char(row.session);ref=char(row.reference_dir);output=fullfile(out,name);assert(~isfolder(output));mkdir(output);fprintf('\n=== %s ===\n',name);
 try
  runone(data,ref,output,row);
 catch e
  fprintf(2,'FAILED %s\n%s\n',name,getReport(e,'extended'));f=fopen(fullfile(output,'error.txt'),'w');fprintf(f,'%s',getReport(e,'extended'));fclose(f);
 end
end
end
function runone(data,ref,out,row)
name=char(row.session);stem=fullfile(data,name(1:5),name,name);p=jsondecode(fileread(fullfile(ref,'detector_parameters.json')));assert(strcmp(p.session,name));fs=p.fs;xml=xmlread([stem '.xml']);acq=xml.getElementsByTagName('acquisitionSystem').item(0);nch=str2double(char(acq.getElementsByTagName('nChannels').item(0).getTextContent));assert(fs==1250);ch=row.control_channel0;if isfield(p,'candidate_channel0'),hpcCandidates=p.candidate_channel0;else,hpcCandidates=p.jump_channel0;end;assert(ch~=p.selected_channel0 && ~ismember(ch,hpcCandidates));m=readtable(fullfile(ref,'artifact_intervals.csv'));retained=table();rejected=table();diags=struct([]);
for ep=1:size(p.intervals,1)
 interval=p.intervals(ep,:);start=round(interval(1)*fs);n=round(diff(interval)*fs);fprintf('Epoch %d read HPC\n',ep);x=double(readChannel([stem '.lfp'],nch,p.selected_channel0,start,n));pair=p.jump_channel0;other=double(readChannel([stem '.lfp'],nch,pair(2),start,n));jumps=find(abs(diff(x))>1000 & abs(diff(other))>1000)+1;clear other;[bad,clean]=maskintervals(jumps,fs,interval);saved=[m.start_s(m.epoch==ep),m.stop_s(m.epoch==ep)];assert(isequal(size(saved),size(bad))&&all(abs(saved-bad)<1e-6,'all'),'mask mismatch');t=(0:n-1)'/fs+interval(1);mu0=p.diagnostics(ep).baseline_mean_smoothed_power;sd0=p.diagnostics(ep).baseline_sd_smoothed_power;
 fprintf('Epoch %d control channel %d\n',ep,ch);noise=double(readChannel([stem '.lfp'],nch,ch,start,n));[r,d]=bz_FindRipples_cleanmask(x,t,'thresholds',[1 4],'durations',[30 130],'minDuration',20,'frequency',fs,'passband',[100 200],'EMGThresh',0,'saveMat',false,'show','off','restrict',clean,'noise',noise);clear noise;
 assert(abs(d.baseline_mean_smoothed_power-mu0)<1e-8*max(1,abs(mu0))&&abs(d.baseline_sd_smoothed_power-sd0)<1e-8*max(1,abs(sd0)),'HPC baseline differs');[good,badMask]=makeTables(r,ep,bad);retained=[retained;good];rejected=[rejected;badMask];d.epoch=ep;d.control_channel0=ch;d.retained_after_mask=height(good);d.noise_rejected_after_mask=height(badMask);if isempty(diags),diags=d;else,diags(end+1)=d;end
 clear x t
end
writetable(retained,fullfile(out,'control_events.csv'));writetable(rejected,fullfile(out,'control_rejected.csv'));
z=struct('session',name,'session_index',row.session_index,'hippocampal_channel0',p.selected_channel0,'control_shank',row.control_shank,'control_channel0',ch,'control_structure',char(row.putative_structure),'fixed_mask_and_hpc_baseline',true,'noise_normalization','Buzcode: noise filtered power centered by whole-epoch noise mean and divided by hippocampal clean-baseline SD; high threshold 4','reference_dir',ref,'diagnostics',diags);f=fopen(fullfile(out,'detector_parameters.json'),'w');fwrite(f,jsonencode(z,PrettyPrint=true));fclose(f);fprintf('COMPLETED %s\n',name);
end
function [good,noiseBad]=makeTables(r,ep,bad)
good=pack(r.timestamps,r.peaks,ep,bad);if isfield(r,'noise') && ~isempty(r.noise.times),noiseBad=pack(r.noise.times,r.noise.peaks,ep,bad);else,noiseBad=table('Size',[0 4],'VariableTypes',repmat({'double'},1,4),'VariableNames',{'epoch','start_s','peak_s','stop_s'});end
end
function t=pack(ints,peaks,ep,bad)
exclude=false(numel(peaks),1);for i=1:numel(peaks),exclude(i)=any(ints(i,1)<bad(:,2)&ints(i,2)>bad(:,1));end;t=table(repmat(ep,sum(~exclude),1),ints(~exclude,1),peaks(~exclude),ints(~exclude,2),'VariableNames',{'epoch','start_s','peak_s','stop_s'});
end
function [bad,good]=maskintervals(jumps,fs,epoch)
if isempty(jumps),bad=zeros(0,2);good=epoch;return,end
t=epoch(1)+(jumps-1)/fs;left=max(epoch(1),t-1);right=min(epoch(2),t+1);bad=[];a=left(1);b=right(1);for i=2:numel(t),if left(i)<=b,b=max(b,right(i));else,bad(end+1,:)=[a b];a=left(i);b=right(i);end,end;bad(end+1,:)=[a b];good=[];a=epoch(1);for i=1:size(bad,1),if bad(i,1)>a,good(end+1,:)=[a bad(i,1)];end;a=bad(i,2);end;if a<epoch(2),good(end+1,:)=[a epoch(2)];end
end
function x=readChannel(path,nch,ch,start,n)
f=fopen(path,'r','ieee-le');assert(f>=0);c=onCleanup(@()fclose(f));assert(fseek(f,2*(start*nch+ch),'bof')==0);x=fread(f,n,'*int16',2*(nch-1));assert(numel(x)==n);
end
