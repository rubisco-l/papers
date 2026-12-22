function run_unified()
% Recompute both regions from raw LFP using the same independent channel scoring.
% Region contacts come from anatomical shank groups, not author representative
% channels. Each region receives its own mask and the configured baseline.
cfg=unified_config();assert(~isfolder(cfg.output),'Refusing to overwrite');for k=1:numel(cfg.sessions),r=cfg.records(k);stem=fullfile(cfg.data,char(r.rat),char(r.session),char(r.session));for ext={'.lfp','.xml','.cat.evt'},assert(isfile([stem ext{1}]),'Missing input: %s',[stem ext{1}]);end;assert(isfile(cfg.state_files{k}),'Missing state file: %s',cfg.state_files{k});end;mkdir(cfg.output);diary(fullfile(cfg.output,'matlab.log'));cleanup=onCleanup(@()diary('off'));
addpath(genpath(cfg.buz));addpath(cfg.selector);addpath(fullfile(cfg.root,'analysis','fig4c','compat'));addpath(fullfile(cfg.root,'analysis','fig2c_batch','compat'));
if strcmp(cfg.detector,'fmatoolbox'),addpath(genpath(cfg.fma),'-end');original=which('FindRipples');assert(startsWith(original,cfg.fma),'Unexpected FindRipples on path');adapt=make_fma_mask_adapter(original,cfg.output);addpath(fileparts(adapt),'-begin');validate_fma_adapter();end
inputs={cfg.manifest};lfpInfo=struct([]);
cfg.lfp_cache=getenv('HC14_LFP_CACHE');
for i=1:numel(cfg.sessions)
 s=cfg.sessions{i};record=cfg.records(i);statefile=cfg.state_files{i};
 out=fullfile(cfg.output,s);mkdir(out);
 meta=unified_session_inputs(cfg.data,record);
 stem=meta.stem;fs=meta.fs;nch=meta.nch;epochs=meta.epochs;
 info=dir([stem '.lfp']);item=struct('session',s,'path',fullfile(info.folder,info.name),'bytes',info.bytes,'mtime',info.datenum);
 if isempty(lfpInfo),lfpInfo=item;else,lfpInfo(end+1)=item;end
 inputs=[inputs;{[stem '.xml'];[stem '.cat.evt'];statefile}];
 states=readtable(statefile);
 if isempty(cfg.selection_dir)
  start=round(mean(epochs(1,:))*fs)-60*fs;
  assert(start>=round(epochs(1,1)*fs)&&start+120*fs<=round(epochs(1,2)*fs));
  fid=fopen([stem '.lfp'],'r','ieee-le');assert(fid>=0);
  assert(fseek(fid,2*start*nch,'bof')==0);
  window=fread(fid,[nch,120*fs],'*int16')';fclose(fid);
  assert(size(window,1)==120*fs);
 end
 rs=meta.regions;candidate=meta.channels;
 selected=zeros(1,numel(rs));runner=selected;selectedShank=selected;runnerShank=selected;
 for ri=1:numel(rs)
  region=rs{ri};chs=meta.channels{ri};sh=meta.contactShanks{ri};
  if isempty(cfg.selection_dir)
   raw=double(window(:,chs+1));
   [~,scores]=bz_GetBestRippleChan(struct('data',single(raw),'channels',chs));
   tab=table(sh(:),chs(:),scores(:),sqrt(mean((raw-mean(raw,1)).^2,1))', ...
       max(abs(raw),[],1)',mean(abs(raw)>=32760,1)',sum(abs(diff(raw,1,1))>cfg.jump_adc,1)', ...
       'VariableNames',{'shank','channel0','rms_mean_median_score','raw_centered_rms_adc','raw_max_abs_adc','digital_rail_fraction','jump_gt_1000_count'});
   [~,order]=sort(scores,'descend');tab.selected=tab.channel0==chs(order(1));tab.runner_up=tab.channel0==chs(order(2));
  else
   selectionFile=fullfile(cfg.selection_dir,s,[region '_channel_selection.csv']);tab=readtable(selectionFile);
   assert(isequal(tab.channel0,chs(:))&&isequal(tab.shank,sh(:)),'Selection candidates differ from session anatomy');
   inputs=[inputs;{selectionFile}];
  end
  [~,order]=sort(tab.rms_mean_median_score,'descend');
  assert(all(isfinite(tab.rms_mean_median_score))&&sum(logical(tab.selected))==1&&sum(logical(tab.runner_up))==1 ...
      &&tab.selected(order(1))&&tab.runner_up(order(2))&&tab.rms_mean_median_score(order(1))>0 ...
      &&(isempty(cfg.selection_dir)||tab.rms_mean_median_score(order(2))>0),'Invalid channel ranking');
  selected(ri)=chs(order(1));runner(ri)=chs(order(2));selectedShank(ri)=sh(order(1));runnerShank(ri)=sh(order(2));
  writetable(tab,fullfile(out,[region '_channel_selection.csv']));
  fprintf('%s %s selected %d shank %d, runner %d shank %d\n',s,region,selected(ri),selectedShank(ri),runner(ri),runnerShank(ri));
 end
 clear raw window
 if ~isempty(cfg.lfp_cache)
  cachePath=fullfile(cfg.lfp_cache,s);
  cache=jsondecode(fileread(fullfile(cachePath,'source.json')));
  assert(strcmp(cache.source,item.path)&&cache.bytes==item.bytes&&cache.mtime==item.mtime ...
      &&cache.fs==fs&&isequal(cache.epochs,epochs),'Selected LFP cache metadata mismatch');
  assert(isequal(cache.channels(:),reshape([selected;runner],[],1)),'Selected LFP cache contacts mismatch');
 end
 for ri=1:numel(rs)
  region=rs{ri};shanks=meta.shanks{ri};ev=cell(1,numel(cfg.baselines));for bi=1:numel(ev),ev{bi}=table();end;masks=table();diag=struct([]);
  for ep=1:size(epochs,1)
   interval=epochs(ep,:);start=round(interval(1)*fs);n=round(diff(interval)*fs);fprintf('%s %s epoch %d samples %d\n',s,region,ep,n);if isempty(cfg.lfp_cache)
    x=double(readch([stem '.lfp'],nch,selected(ri),start,n));
    y=double(readch([stem '.lfp'],nch,runner(ri),start,n));
   else
    cacheFile=fullfile(cachePath,sprintf('epoch_%d.bin',ep));info=dir(cacheFile);
    assert(isscalar(info)&&info.bytes==2*n*numel(cache.channels),'Incomplete selected LFP cache');
    fid=fopen(cacheFile,'r','ieee-le');assert(fid>=0);
    data=fread(fid,[numel(cache.channels),n],'*int16');fclose(fid);
    assert(size(data,2)==n,'Short selected LFP cache read');
    x=double(data(2*ri-1,:))';y=double(data(2*ri,:))';clear data
   end
   jumps=find(abs(diff(x))>cfg.jump_adc & abs(diff(y))>cfg.jump_adc)+1;clear y;[bad,clean]=maskintervals(jumps,fs,interval,cfg.padding_s);sleepclean=[];if ismember('sleep',cfg.baselines),sleep=merge_sleep(states,interval);sleepclean=intersect_intervals(clean,sleep);assert(~isempty(sleepclean),'No sleep baseline');end;t=(0:n-1)'/fs+interval(1);
   for bi=1:numel(cfg.baselines)
    mode=cfg.baselines{bi};if strcmp(mode,'sleep'),restrict=sleepclean;else,restrict=clean;end
    if strcmp(cfg.detector,'fmatoolbox')
     signal=bz_Filter(x,'filter','butter','passband',cfg.bands.(region),'order',3);keep=logical(InIntervals(t,restrict));assert(any(keep),'Empty baseline mask');[fr,sd]=FindRipplesMaskedBaseline([t signal],'baselinemask',keep,'thresholds',cfg.thresholds,'durations',[cfg.merge_ms cfg.durations_ms],'frequency',fs,'show','off');if isempty(fr),fr=zeros(0,4);end;r=struct('timestamps',fr(:,[1 3]),'peaks',fr(:,2),'peakNormedPower',fr(:,4));d=struct('baseline_sd_smoothed_power',sd,'baseline_sample_count',nnz(keep),'baseline_mask_rule','InIntervals identical to Buzcode path');clear signal keep fr
    else
     [r,d]=bz_FindRipples_cleanmask(x,t,'thresholds',cfg.thresholds,'durations',[cfg.merge_ms cfg.durations_ms(2)],'minDuration',cfg.durations_ms(1),'frequency',fs,'passband',cfg.bands.(region),'EMGThresh',0,'saveMat',false,'show','off','restrict',restrict);
    end
    rejected=false(numel(r.peaks),1);for j=1:numel(r.peaks),rejected(j)=any(r.timestamps(j,1)<bad(:,2)&r.timestamps(j,2)>bad(:,1));end
    z=table(repmat(ep,numel(r.peaks),1),r.timestamps(:,1),r.peaks(:),r.timestamps(:,2),r.peakNormedPower(:),rejected,'VariableNames',{'epoch','start_s','peak_s','stop_s','peak_normed_power','artifact_overlap'});ev{bi}=[ev{bi};z];d.epoch=ep;d.baseline=mode;d.jump_samples=numel(jumps);d.mask_seconds=sum(diff(bad,1,2));d.baseline_seconds=sum(diff(restrict,1,2));d.rejected_artifact_overlap=sum(rejected);if isempty(diag),diag=d;else,diag(end+1)=d;end
   end
   z=table(repmat(ep,size(bad,1),1),bad(:,1),bad(:,2),'VariableNames',{'epoch','start_s','stop_s'});masks=[masks;z];clear x t
  end
  writetable(masks,fullfile(out,[region '_artifact_intervals.csv']));for bi=1:numel(ev),mode=cfg.baselines{bi};writetable(ev{bi},fullfile(out,[region '_' mode '_candidates.csv']));writetable(ev{bi}(~ev{bi}.artifact_overlap,1:5),fullfile(out,[region '_' mode '_events.csv']));end
  selectionRule='max 140-180Hz RMS mean/median; first sleep central 120s; all unskipped contacts in mapped anatomical shanks';if ~isempty(cfg.selection_dir),selectionRule='external quality-filtered multi-window NREM median rank; see selection provenance';end;q=struct('session',s,'region',region,'detector',cfg.detector,'sample_rate',fs,'channel0',selected(ri),'channel_shank',selectedShank(ri),'runner_channel0',runner(ri),'runner_shank',runnerShank(ri),'candidate_channels0',candidate{ri},'mapping_note',char(record.mapping_note),'configured_shanks',shanks,'same_shank_mask_pair',selectedShank(ri)==runnerShank(ri),'selection_rule',selectionRule,'selection_band_hz',cfg.selection_band_hz,'intervals',epochs,'passband_hz',cfg.bands.(region),'thresholds_sd',cfg.thresholds,'merge_ms',cfg.merge_ms,'duration_ms',cfg.durations_ms,'artifact_rule','same-sample raw jump >1000 ADC on selected and second ranked region channels; +/- 1s; local mask only','noise_channel','none','baseline_modes',{cfg.baselines},'diagnostics',diag,'matlab',version);
  f=fopen(fullfile(out,[region '_parameters.json']),'w');fwrite(f,jsonencode(q,PrettyPrint=true));fclose(f);
 end
end
cfg.lfp_info=lfpInfo;here=fileparts(mfilename('fullpath'));code={fullfile(here,'run_unified.m');fullfile(here,'unified_config.m');fullfile(here,'unified_session_inputs.m');fullfile(here,'unified_state_file.m');fullfile(here,'summarize_unified_matlab.m');fullfile(here,'verify_unified_matlab.m');fullfile(here,'analysis_provenance.m');fullfile(here,'file_sha256.m');fullfile(cfg.root,'analysis','fig4c','compat','bz_FindRipples_cleanmask.m');fullfile(cfg.root,'analysis','fig2c_batch','compat','FindInInterval.m');which('bz_GetBestRippleChan');which('bz_Filter');which('InIntervals')};if ~isempty(cfg.lfp_cache),code=[code;{fullfile(here,'channel_selection','cache_selected_lfp.m')}];end;if strcmp(cfg.detector,'fmatoolbox'),code=[code;{original;adapt;fullfile(here,'make_fma_mask_adapter.m');fullfile(here,'validate_fma_adapter.m')}];end;analysis_provenance(cfg.output,cfg,inputs,code,'Configured detector, independent regional masks; LFP path/size/mtime only. Automatic states and putative BLA ripple identity require validation.','detection_provenance');
summarize_unified_matlab(cfg.output,fullfile(cfg.output,'summary'),cfg.state_files,cfg.sessions,cfg.baselines,cellstr(string({cfg.records.rat})),{cfg.records.bla_shanks});verify_unified_matlab(cfg.output,cfg.state_files,cfg.sessions,cfg.baselines,{cfg.records.bla_shanks});
end
function x=readch(path,nch,ch,start,n)
f=fopen(path,'r','ieee-le');assert(f>=0);c=onCleanup(@()fclose(f));assert(fseek(f,2*(start*nch+ch),'bof')==0);x=fread(f,n,'*int16',2*(nch-1));assert(numel(x)==n);
end
function [bad,good]=maskintervals(jumps,fs,epoch,padding)
if isempty(jumps),bad=zeros(0,2);good=epoch;return,end
t=epoch(1)+(jumps-1)/fs;left=max(epoch(1),t-padding);right=min(epoch(2),t+padding);bad=[];a=left(1);b=right(1);for i=2:numel(t),if left(i)<=b,b=max(b,right(i));else,bad(end+1,:)=[a b];a=left(i);b=right(i);end,end;bad(end+1,:)=[a b];good=[];a=epoch(1);for i=1:size(bad,1),if bad(i,1)>a,good(end+1,:)=[a bad(i,1)];end;a=bad(i,2);end;if a<epoch(2),good(end+1,:)=[a epoch(2)];end
end
function merged=merge_sleep(states,epoch)
sel=ismember(states.buz_state,[3 5]) & states.end_s>epoch(1) & states.start_s<epoch(2);a=max(states.start_s(sel),epoch(1));b=min(states.end_s(sel),epoch(2));merged=zeros(0,2);for j=1:numel(a),if ~isempty(merged)&&a(j)<=merged(end,2)+1e-9,merged(end,2)=max(merged(end,2),b(j));else,merged(end+1,:)=[a(j) b(j)];end,end
end
function out=intersect_intervals(a,b)
out=zeros(0,2);i=1;j=1;while i<=size(a,1)&&j<=size(b,1),left=max(a(i,1),b(j,1));right=min(a(i,2),b(j,2));if left<right,out(end+1,:)=[left right];end;if a(i,2)<b(j,2),i=i+1;else,j=j+1;end,end
end
