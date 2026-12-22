function summarize_ripple_characteristics()
% Existing Buzcode detections: session and rat comparisons in MATLAB.
% Uses HC14_DATA_ROOT and an optional HC14_BUZ_RUN detection directory.
% Writes event, session, animal and paired-test tables to HC14_OUTPUT_DIR.
here=fileparts(mfilename('fullpath'));addpath(fileparts(here));addpath(here);root=fileparts(fileparts(fileparts(here)));data=getenv('HC14_DATA_ROOT');out=getenv('HC14_OUTPUT_DIR');assert(isfolder(data)&&~isempty(out)&&~isfolder(out));
manifest=fullfile(fileparts(here),'session_manifest.csv');opt=detectImportOptions(manifest,'Delimiter',',');opt=setvartype(opt,opt.VariableNames,'string');M=readtable(manifest,opt);wanted=getenv('HC14_SESSIONS');if ~isempty(wanted),v=strtrim(split(string(wanted),','));assert(all(ismember(v,M.session)));[~,i]=ismember(v,M.session);M=M(i,:);end
cfg=struct('root',root,'data_root',data,'output',out,'sessions',{cellstr(M.session)},'stages',{{'sleep','nrem','rem'}},'frequency_window_seconds',.25,'frequency_hz',[50 300],'frequency_method','raw LFP linear detrend Hann periodogram; peak on 2048 point FFT grid; actual resolution approximately 4 Hz','session_averaging','equal session means within animal','line_flag_hz','within 2 Hz of 50 Hz harmonics','rate_denominator','full state duration including masked time','independent_unit','animal');validate_ripple_peak_frequency();mkdir(out);diary(fullfile(out,'run.log'));done=onCleanup(@()diary('off'));sessions=table();eventRows=table();inputs={manifest};lfps=struct([]);
runOverride=getenv('HC14_BUZ_RUN');
if ~isempty(runOverride)
    assert(isfolder(runOverride),'Missing HC14_BUZ_RUN: %s',runOverride);
    cfg.buz_run=runOverride;
end
for i=1:height(M)
 s=char(M.session(i));rat=char(M.rat(i));
 if ~isempty(runOverride)
     run=runOverride;
 elseif strcmp(rat,'Rat11')
     run=fullfile(root,'result','ripple_detection','unified_rat11_generic_20261130_03');
 else
     run=fullfile(root,'result','unified_ripples_20261119_01');
 end
 sf=char(M.states_file(i));if ~startsWith(sf,filesep),sf=fullfile(root,sf);end;st=readtable(sf);inputs=[inputs;{sf}];stem=fullfile(data,rat,s,s);xml=xmlread([stem '.xml']);nch=str2double(char(xml.getElementsByTagName('acquisitionSystem').item(0).getElementsByTagName('nChannels').item(0).getTextContent));fs=str2double(char(xml.getElementsByTagName('fieldPotentials').item(0).getElementsByTagName('lfpSamplingRate').item(0).getTextContent));assert(fs==1250);info=dir([stem '.lfp']);assert(numel(info)==1);item=struct('session',s,'path',fullfile(info.folder,info.name),'bytes',info.bytes,'mtime',info.datenum);if isempty(lfps),lfps=item;else,lfps(end+1)=item;end;inputs=[inputs;{[stem '.xml']}];fprintf('\n%s\n',s);
 for rr={'HPC','BLA'}
  region=rr{1};dirpath=fullfile(run,s);ef=fullfile(dirpath,[region '_epoch_events.csv']);pf=fullfile(dirpath,[region '_parameters.json']);mf=fullfile(dirpath,[region '_artifact_intervals.csv']);E=readtable(ef);p=jsondecode(fileread(pf));if ~isempty(runOverride),assert(isfield(p,'detector')&&strcmp(p.detector,'buzcode'),'Expected Buzcode result: %s',pf);end;bad=readtable(mf);inputs=[inputs;{ef;pf;mf}];evstate=state_at_peaks(E.peak_s,st);keep=ismember(evstate,[3 5]);E=E(keep,:);evstate=evstate(keep);n=height(E);hz=nan(n,1);line=false(n,1);valid=false(n,1);half=round(.125*fs);N=2*half+1;fid=fopen([stem '.lfp'],'r','ieee-le');assert(fid>=0);closer=onCleanup(@()fclose(fid));
  for j=1:n
   ep=E.epoch(j);center=round(E.peak_s(j)*fs);first=center-half;last=center+half;window=[first last]/fs;bounds=p.intervals(ep,:);if first<0||window(1)<bounds(1)||window(2)>=bounds(2),continue,end;mask=bad.epoch==ep;if any(window(1)<bad.stop_s(mask)&window(2)>bad.start_s(mask)),continue,end
   assert(fseek(fid,2*(first*nch+p.channel0),'bof')==0);x=fread(fid,N,'*int16',2*(nch-1));assert(numel(x)==N);[hz(j),line(j)]=ripple_peak_frequency(x,fs);valid(j)=true;
  end
  clear closer;fprintf('%s: %d sleep events, %d frequency windows\n',region,n,sum(valid));eventRows=[eventRows;table(repmat(string(s),n,1),repmat(string(rat),n,1),repmat(string(region),n,1),E.epoch,E.start_s,E.peak_s,E.stop_s,evstate,(E.stop_s-E.start_s)*1000,hz,valid,line,'VariableNames',{'session','rat','region','epoch','start_s','peak_s','stop_s','state','duration_ms','peak_hz','frequency_valid','near_line_harmonic'})];
  exp=zeros(height(st),1);for ep=1:size(p.intervals,1),exp=exp+max(0,min(st.end_s,p.intervals(ep,2))-max(st.start_s,p.intervals(ep,1)));end
  for stage={'sleep','nrem','rem'}
   label=stage{1};if strcmp(label,'sleep'),codes=[3 5];elseif strcmp(label,'nrem'),codes=3;else,codes=5;end;ix=ismember(evstate,codes);sec=sum(exp(ismember(st.buz_state,codes)));k=sum(ix);dur=NaN;rate=NaN;freq=NaN;lineFrac=NaN;if k>0,dur=mean((E.stop_s(ix)-E.start_s(ix))*1000);end;if sec>0,rate=k/(sec/60);end;v=ix&valid;if any(v),freq=mean(hz(v));lineFrac=mean(line(v));end;sessions=[sessions;table(string(s),string(rat),string(region),string(label),sec/3600,k,rate,dur,sum(v),freq,lineFrac,'VariableNames',{'session','rat','region','stage','duration_hours','events','events_per_min','mean_duration_ms','frequency_events','mean_peak_hz','line_harmonic_fraction'})];
  end
 end
end
writetable(eventRows,fullfile(out,'event_metrics.csv'));writetable(sessions,fullfile(out,'session_metrics.csv'));animal=table();for rat=unique(sessions.rat)',for region={'HPC','BLA'},for stage={'sleep','nrem','rem'},v=sessions(sessions.rat==rat&sessions.region==region{1}&sessions.stage==stage{1},:);animal=[animal;table(rat,string(region{1}),string(stage{1}),height(v),mean(v.events_per_min,'omitnan'),mean(v.mean_duration_ms,'omitnan'),mean(v.mean_peak_hz,'omitnan'),'VariableNames',{'rat','region','stage','sessions','events_per_min','mean_duration_ms','mean_peak_hz'})];end,end,end;writetable(animal,fullfile(out,'animal_metrics.csv'));
result=table();for stage={'sleep','nrem','rem'},for metric={'events_per_min','mean_duration_ms','mean_peak_hz'},a=animal(animal.stage==stage{1}&animal.region=="HPC",:);b=animal(animal.stage==stage{1}&animal.region=="BLA",:);[rats,ia,ib]=intersect(a.rat,b.rat);x=a.(metric{1})(ia);y=b.(metric{1})(ib);valid=isfinite(x)&isfinite(y);x=x(valid);y=y(valid);rats=rats(valid);N=numel(x);t=NaN;pval=NaN;df=NaN;ci=[NaN NaN];if N>=2,[~,pval,ci,stats]=ttest(x,y);t=stats.tstat;df=stats.df;end;result=[result;table(string(stage{1}),string(metric{1}),N,string(strjoin(rats,',')),mean(x,'omitnan'),mean(y,'omitnan'),mean(x-y,'omitnan'),ci(1),ci(2),t,df,pval,'VariableNames',{'stage','metric','paired_rats','rat_ids','hpc_mean','bla_mean','mean_difference','difference_ci_low','difference_ci_high','t_stat','df','p_value'})];end,end;writetable(result,fullfile(out,'paired_tests.csv'));
for stage={'sleep','nrem','rem'}
 summaryName=['epoch_' stage{1} '_summary.csv'];
 if ~isempty(runOverride)
     summaryFiles={fullfile(runOverride,'summary',summaryName)};
 else
     summaryFiles={fullfile(root,'result','unified_ripples_20261119_01',summaryName); ...
         fullfile(root,'result','ripple_detection','unified_rat11_generic_20261130_03','summary',summaryName)};
 end
 summary=table();
 for k=1:numel(summaryFiles)
     summary=[summary;readtable(summaryFiles{k},'TextType','string')];
 end
 inputs=[inputs;summaryFiles(:)];
 for i=1:height(M),s=M.session(i);old=summary(summary.session==s,:);assert(height(old)==1);for rr={'HPC','BLA'},q=sessions(sessions.session==s&sessions.region==rr{1}&sessions.stage==stage{1},:);assert(height(q)==1&&abs(q.duration_hours-old.duration_hours)<1e-8);if strcmp(rr{1},'HPC'),expect=old.hpc_events;else,expect=old.bla_events;end;assert(q.events==expect);end,end;end
cfg.lfp_info=lfps;code={fullfile(here,'summarize_ripple_characteristics.m');fullfile(here,'ripple_peak_frequency.m');fullfile(here,'validate_ripple_peak_frequency.m');fullfile(fileparts(here),'state_at_peaks.m');fullfile(fileparts(here),'analysis_provenance.m');fullfile(fileparts(here),'file_sha256.m')};analysis_provenance(out,cfg,inputs,code,'Animal-level paired t tests are exploratory, n=3; unequal detection bands influence selection; raw unfiltered common-window spectral peaks are not necessarily physiological ripple frequency. LFP file metadata only.');fprintf('PASS: %d session-region-stage rows agree with saved summaries.\n',height(sessions));
end
