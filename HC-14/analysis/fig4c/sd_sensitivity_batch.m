function sd_sensitivity_batch()
% Compare SD scales while holding the selected channel and artifact mask fixed.
data=getenv('HC14_DATA_ROOT');buz=getenv('HC14_BUZCODE_ROOT');sel=getenv('HC14_SELECTOR_ROOT');out=getenv('HC14_BATCH_OUTPUT');batch=getenv('HC14_REFERENCE_BATCH');pilot=getenv('HC14_PILOT_DIR');
assert(~isempty(data)&&~isempty(buz)&&~isempty(sel)&&~isempty(out)&&~isempty(batch)&&~isempty(pilot));assert(~isfolder(out));mkdir(out);diary(fullfile(out,'matlab.log'));cleanup=onCleanup(@()diary('off'));
addpath(genpath(buz));addpath(sel);here=fileparts(mfilename('fullpath'));addpath(fullfile(fileparts(here),'fig2c_batch','compat'));addpath(fullfile(here,'compat'));
names={'Rat08-20130708','Rat08-20130709','Rat08-20130710','Rat10-20140619','Rat10-20140620','Rat10-20140622'};
for j=1:numel(names)
 name=names{j};if j==1,ref=pilot;else,ref=fullfile(batch,name);end;sessionOut=fullfile(out,name);mkdir(sessionOut);fprintf('\n=== %s ===\n',name);
 try
  p=jsondecode(fileread(fullfile(ref,'detector_parameters.json')));m=readtable(fullfile(ref,'artifact_intervals.csv'));stem=fullfile(data,name(1:5),name,name);xml=xmlread([stem '.xml']);acq=xml.getElementsByTagName('acquisitionSystem').item(0);nch=str2double(char(acq.getElementsByTagName('nChannels').item(0).getTextContent));fs=p.fs;assert(fs==1250);ch=p.selected_channel0;assert(strcmp(p.session,name));
  perScale={table(),table()};details=struct([]);factors=[0.75,1.25];
  for ep=1:size(p.intervals,1)
   interval=p.intervals(ep,:);saved=[m.start_s(m.epoch==ep),m.stop_s(m.epoch==ep)];start=round(interval(1)*fs);n=round(diff(interval)*fs);x=double(readChannel([stem '.lfp'],nch,ch,start,n));pair=p.jump_channel0;other=double(readChannel([stem '.lfp'],nch,pair(2),start,n));jumps=find(abs(diff(x))>1000 & abs(diff(other))>1000)+1;clear other;[bad,clean]=maskintervals(jumps,fs,interval);assert(isequal(size(bad),size(saved))&&all(abs(bad-saved)<1e-6,'all'),'Reconstructed mask differs');assert(~isempty(clean));t=(0:n-1)'/fs+interval(1);sd0=p.diagnostics(ep).baseline_sd_smoothed_power;mu0=p.diagnostics(ep).baseline_mean_smoothed_power;
   for k=1:numel(factors)
    scale=factors(k);fprintf('%s epoch %d scale %.2f\n',name,ep,scale);
    [r,d]=bz_FindRipples_cleanmask(x,t,'thresholds',[1 4],'durations',[30 130],'minDuration',20,'frequency',fs,'passband',[100 200],'EMGThresh',0,'saveMat',false,'show','off','restrict',clean,'stdev',sd0*scale);
    assert(abs(d.baseline_mean_smoothed_power-mu0)<1e-8*max(1,abs(mu0)),'Baseline mean differs from reference');
    reject=false(numel(r.peaks),1);for ii=1:numel(r.peaks),reject(ii)=any(r.timestamps(ii,1)<bad(:,2)&r.timestamps(ii,2)>bad(:,1));end
    z=table(repmat(ep,sum(~reject),1),r.timestamps(~reject,1),r.peaks(~reject),r.timestamps(~reject,2),r.peakNormedPower(~reject),'VariableNames',{'epoch','start_s','peak_s','stop_s','peak_normed_power'});perScale{k}=[perScale{k};z]; %#ok<AGROW>
    d.epoch=ep;d.factor=scale;d.reference_sd=sd0;d.rejected_overlap=sum(reject);d.retained=sum(~reject);if isempty(details),details=d;else,details(end+1)=d;end %#ok<AGROW>
   end
   clear x t
  end
  writetable(perScale{1},fullfile(sessionOut,'sd_075_events.csv'));writetable(perScale{2},fullfile(sessionOut,'sd_125_events.csv'));
  result=struct('session',name,'channel0',ch,'factors',factors,'method','mu fixed from artifact-free data; SD multiplied by factor before 1/4 SD thresholds','same_artifact_mask',true,'reference_dir',ref,'diagnostics',details);f=fopen(fullfile(sessionOut,'diagnostics.json'),'w');fwrite(f,jsonencode(result,PrettyPrint=true));fclose(f);fprintf('COMPLETED %s\n',name);
 catch e
  fprintf(2,'FAILED %s\n%s\n',name,getReport(e,'extended'));f=fopen(fullfile(sessionOut,'error.txt'),'w');fprintf(f,'%s',getReport(e,'extended'));fclose(f);
 end
end
end
function [bad,good]=maskintervals(jumps,fs,epoch)
if isempty(jumps),bad=zeros(0,2);good=epoch;return,end
t=epoch(1)+(jumps-1)/fs;left=max(epoch(1),t-1);right=min(epoch(2),t+1);bad=[];a=left(1);b=right(1);for i=2:numel(t),if left(i)<=b,b=max(b,right(i));else,bad(end+1,:)=[a b];a=left(i);b=right(i);end,end;bad(end+1,:)=[a b];
good=[];a=epoch(1);for i=1:size(bad,1),if bad(i,1)>a,good(end+1,:)=[a bad(i,1)];end;a=bad(i,2);end;if a<epoch(2),good(end+1,:)=[a epoch(2)];end
end
function x=readChannel(path,nch,ch,start,n)
f=fopen(path,'r','ieee-le');assert(f>=0);c=onCleanup(@()fclose(f));assert(fseek(f,2*(start*nch+ch),'bof')==0);x=fread(f,n,'*int16',2*(nch-1));assert(numel(x)==n);
end
