function compare_baseline_rules_fma(run)
% Complementary comparison with FMAToolbox FindRipples on identical windows.
% Fixed channel/filter/masks, match window, holdout and states as Buzcode test.
% Requires HC14_FMAT_ROOT and full MATLAB analysis environment.
cfg=matlab_analysis_config();rc=ripple_config();fma=getenv('HC14_FMAT_ROOT');assert(isfolder(fma)&&isfolder(run));addpath(genpath(rc.buzcode_root));addpath(genpath(fma),'-begin');assert(contains(which('FindRipples'),fma));q=readtable(fullfile(run,'selected_windows.csv'),'TextType','string');methods={'bursts','energy','variation','combined'};refs=readtable(fullfile(cfg.baseline_candidate_run,'reference_manifest.csv'),'FileType','text','Delimiter',',','TextType','string');results=table();inputs={fullfile(run,'selected_windows.csv')};
for si=1:numel(cfg.sessions)
 s=cfg.sessions{si};stem=fullfile(cfg.data_root,s(1:5),s,s);ref=char(refs.reference_run(refs.session==s));if ~isfolder(ref),ref=fullfile(cfg.root,ref);end;p=jsondecode(fileread(fullfile(ref,'detector_parameters.json')));mask=readtable(fullfile(ref,'artifact_intervals.csv'));st=readtable(fullfile(cfg.states_root,s,'states_1s.csv'));author=read_author_ripples([stem '.rip.evt']);aw=state_at_peaks(author.peak_s,st);xml=xmlread([stem '.xml']);nch=str2double(char(xml.getElementsByTagName('acquisitionSystem').item(0).getElementsByTagName('nChannels').item(0).getTextContent));fs=p.fs;chs=unique(q.channel0(q.session==s));assert(isscalar(chs));ch=chs;allwin=q(q.session==s,:);
 for mi=1:numel(methods)
  method=methods{mi};w=q(q.session==s&q.method==method,:);w=sortrows(w,'epoch');assert(height(w)==size(p.intervals,1));wins=[w.start_s w.end_s];folder=fullfile(run,s,['fma_' method]);assert(~isfolder(folder));mkdir(folder);events=table();
  for ep=1:size(p.intervals,1)
   interval=p.intervals(ep,:);start=round(interval(1)*fs);n=round(diff(interval)*fs);fid=fopen([stem '.lfp'],'r','ieee-le');assert(fid>=0);cleanup=onCleanup(@()fclose(fid));assert(fseek(fid,2*(start*nch+ch),'bof')==0);x=double(fread(fid,n,'*int16',2*(nch-1)));assert(numel(x)==n);clear cleanup;signal=bz_Filter(x,'filter','butter','passband',[100 200],'order',3);clear x;t=(0:n-1)'/fs+interval(1);[ripples,sd]=FindRipples([t signal],'baseline',wins(ep,:),'thresholds',[1 4],'durations',[30 20 130],'frequency',fs,'show','off');if isempty(ripples),ripples=zeros(0,4);end;bad=[mask.start_s(mask.epoch==ep) mask.stop_s(mask.epoch==ep)];reject=interval_overlap_flags(ripples(:,1),ripples(:,3),bad);z=table(repmat(ep,size(ripples,1),1),ripples(:,1),ripples(:,2),ripples(:,3),ripples(:,4),reject,'VariableNames',{'epoch','start_s','peak_s','stop_s','peak_normed_power','artifact_overlap'});events=[events;z];fprintf('%s %s epoch %d: baseline SD %.5g\n',s,method,ep,sd);clear t signal
  end
  writetable(events,fullfile(folder,'candidate_events.csv'));events=events(~events.artifact_overlap,1:5);writetable(events,fullfile(folder,'detected_events.csv'));dw=state_at_peaks(events.peak_s,st);
  for scope={'sleep','NREM'}
   if strcmp(scope{1},'sleep'),states=[3 5];else,states=3;end;A=0;D=0;M=0;MX=0;
   for ep=1:size(p.intervals,1)
    a=author.peak_s>=p.intervals(ep,1)&author.peak_s<p.intervals(ep,2)&ismember(aw,states)&~interval_overlap_flags(author.start_s,author.stop_s,[mask.start_s(mask.epoch==ep) mask.stop_s(mask.epoch==ep)]);d=events.epoch==ep&ismember(dw,states);starts=unique(allwin.start_s(allwin.epoch==ep));for k=1:numel(starts),t=starts(k);a=a&~(author.peak_s>=t&author.peak_s<t+60);d=d&~(events.peak_s>=t&events.peak_s<t+60);end
    for state=states,[pairs,mx]=match_peaks(author.peak_s(a&aw==state),events.peak_s(d&dw==state),.05);A=A+sum(a&aw==state);D=D+sum(d&dw==state);M=M+size(pairs,1);MX=MX+mx;end
   end
   results=[results;table(string(s),string(method),string(scope{1}),A,D,M,100*M/A,100*M/D,2*M/(A+D),MX,'VariableNames',{'session','method','scope','author_events','detected_events','matched','author_match_pct','detected_match_pct','f1','maximum_cardinality'})];
  end
  inputs=[inputs;{fullfile(folder,'candidate_events.csv');fullfile(folder,'detected_events.csv')}];
 end
 inputs=[inputs;{fullfile(cfg.states_root,s,'states_1s.csv');[stem '.rip.evt'];fullfile(ref,'detector_parameters.json');fullfile(ref,'artifact_intervals.csv');[stem '.xml']}];
end
writetable(results,fullfile(run,'comparison_fma.csv'));here=fileparts(mfilename('fullpath'));code={fullfile(here,'compare_baseline_rules_fma.m');fullfile(here,'match_peaks.m');which('FindRipples');which('bz_Filter')};analysis_provenance(run,cfg,inputs,code,'Official FMAToolbox FindRipples with Buzcode prefilter; same per-epoch selected baseline windows and common holdout as Buzcode comparison.','fma_provenance');
end
