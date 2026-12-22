function select_nrem_windows()
% Up to three non-overlapping 60 s automatic NREM windows per sleep epoch.
% Reads session metadata and scored NREM, and writes channel rankings and QC.
here=fileparts(mfilename('fullpath'));addpath(fileparts(here));cfg=unified_config();out=cfg.output;assert(~isfolder(out));addpath(cfg.selector);mkdir(out);diary(fullfile(out,'matlab.log'));done=onCleanup(@()diary('off'));inputs={cfg.manifest};allwin=table();allqc=table();
for i=1:numel(cfg.sessions)
 s=cfg.sessions{i};
 meta=unified_session_inputs(cfg.data,cfg.records(i));
 stem=meta.stem;fs=meta.fs;nch=meta.nch;N=60*fs;
 st=readtable(cfg.state_files{i});rs=meta.regions;
 mask=st.buz_state==3;diffs=diff([false;mask;false]);starts=st.start_s(diffs(1:end-1)==1);ends=st.end_s(diffs(2:end)==-1);wins=[];
 for ep=1:size(meta.epochs,1)
  candidates=[];for j=1:numel(starts),a=max(starts(j),meta.epochs(ep,1));b=min(ends(j),meta.epochs(ep,2));k=floor((b-a)/60);if k>0,candidates=[candidates;[repmat(ep,k,1) (a+(0:k-1)'*60)]];end,end
  if ~isempty(candidates),idx=unique(round(linspace(1,size(candidates,1),min(3,size(candidates,1)))));wins=[wins;candidates(idx,:)];end
 end
 assert(size(wins,1)>=2,'Fewer than 2 NREM windows for %s',s);windows=table(repmat(string(s),size(wins,1),1),wins(:,1),wins(:,2),wins(:,2)+60,'VariableNames',{'session','epoch','start_s','end_s'});allwin=[allwin;windows];d=fullfile(out,s);mkdir(d);writetable(windows,fullfile(d,'windows.csv'));inputs=[inputs;{cfg.state_files{i};[stem '.xml'];[stem '.cat.evt']}];
 refsel=cell(1,numel(rs));W=size(wins,1);ranks=refsel;stats=refsel;
 for ri=1:numel(rs)
  channels=meta.channels{ri};shanks=meta.contactShanks{ri};n=numel(channels);
  refsel{ri}=table(shanks(:),channels(:),'VariableNames',{'shank','channel0'});
  ranks{ri}=nan(W,n);stats{ri}=nan(W,n,3);
 end
 fid=fopen([stem '.lfp'],'r','ieee-le');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));
 for wi=1:W
  pos=round(wins(wi,2)*fs);assert(fseek(fid,2*pos*nch,'bof')==0);x=fread(fid,[nch,N],'*int16')';assert(size(x,1)==N);
  for ri=1:numel(rs)
   C=refsel{ri};chs=C.channel0';raw=double(x(:,chs+1));centered=raw-mean(raw,1);rmsv=sqrt(mean(centered.^2,1));rail=mean(abs(raw)>=32760,1);jumps=sum(abs(diff(raw,1,1))>cfg.jump_adc,1);[~,score]=bz_GetBestRippleChan(struct('data',single(raw),'channels',chs));good=rmsv>=1&rail<0.0001&jumps<=10&isfinite(score')&score'>0;stats{ri}(wi,:,1)=rmsv;stats{ri}(wi,:,2)=rail;stats{ri}(wi,:,3)=jumps;[~,order]=sort(score,'descend');order=order(good(order));for k=1:numel(order),ranks{ri}(wi,order(k))=k;end
   q=table(repmat(string(s),numel(chs),1),repmat(string(rs{ri}),numel(chs),1),repmat(wi,numel(chs),1),chs(:),score(:),ranks{ri}(wi,:)',rmsv(:),rail(:),jumps(:),good(:),'VariableNames',{'session','region','window','channel0','rms_mean_median_score','rank','raw_rms_adc','rail_fraction','jump_count','valid'});allqc=[allqc;q];
  end
 end
 clear cleanup x raw centered
 for ri=1:numel(rs)
  C=refsel{ri};R=ranks{ri};validCount=sum(isfinite(R),1)';minCount=ceil(.75*W);eligible=validCount>=max(2,minCount);assert(sum(eligible)>=2,'Fewer than two quality-qualified channels %s %s',s,rs{ri});medRank=median(R,1,'omitnan')';aggregate=zeros(height(C),1);aggregate(eligible)=height(C)+1-medRank(eligible);[~,order]=sort(aggregate,'descend');n=height(C);C.rms_mean_median_score=aggregate;C.raw_centered_rms_adc=median(stats{ri}(:,:,1),1,'omitnan')';C.raw_max_abs_adc=nan(n,1);C.digital_rail_fraction=max(stats{ri}(:,:,2),[],1)';C.jump_gt_1000_count=max(stats{ri}(:,:,3),[],1)';C.selected=false(n,1);C.runner_up=false(n,1);C.selected(order(1))=true;C.runner_up(order(2))=true;C.valid_windows=validCount;C.median_rank=medRank;C.quality_eligible=eligible;C.window_wins=sum(R==1,1)';writetable(C,fullfile(d,[rs{ri} '_channel_selection.csv']));fprintf('%s %s windows=%d selected=%d runner=%d\n',s,rs{ri},W,C.channel0(order(1)),C.channel0(order(2)));
 end
end
writetable(allwin,fullfile(out,'windows.csv'));writetable(allqc,fullfile(out,'window_channel_qc.csv'));code={fullfile(here,'select_nrem_windows.m');fullfile(fileparts(here),'unified_config.m');fullfile(fileparts(here),'unified_session_inputs.m');fullfile(fileparts(here),'analysis_provenance.m');fullfile(fileparts(here),'file_sha256.m');which('bz_GetBestRippleChan')};analysis_provenance(out,cfg,inputs,code,'Up to three 60s nonoverlapping NREM windows per recording epoch; RMS>=1 ADC, rail fraction<0.0001, <=10 jumps >1000 ADC per minute; >=75% windows and >=2 valid; highest inverse median per-window score rank. No line-noise screen.');
end
