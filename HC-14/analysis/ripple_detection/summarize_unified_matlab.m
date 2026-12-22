function summarize_unified_matlab(run,out,statesRoot,sessions,baselines,rats,blaShanks)
% Summarize independently detected HPC/BLA events by automatic sleep state.
% Rates use full state duration inside sleep recording epochs, including mask
% time; author events are optional reference labels, not biological truth.
% No arguments retain compatibility with the previous saved-result workflow.
cfg=matlab_analysis_config();if nargin<1,run=cfg.unified_run;end;if nargin<2,out=cfg.output;end;if nargin<3,statesRoot=cfg.overlap_states_root;end;if nargin<4,sessions=cfg.overlap_sessions;end;if nargin<5,baselines=cfg.baselines;end;if nargin<6,rats=cellfun(@(x) regexp(x,'^[^-]+','match','once'),sessions,'UniformOutput',false);end
if nargin<7,blaShanks=repmat({'mapped'},size(sessions));end
assert(isfolder(run)&&~isempty(out)&&~isfolder(out));mkdir(out);inputs={};results=struct();authorResults=table();
for si=1:numel(sessions)
 s=char(sessions{si});d=fullfile(run,s);sf=unified_state_file(statesRoot,s,si);st=readtable(sf);hp=jsondecode(fileread(fullfile(d,'HPC_parameters.json')));hasBla=~strcmp(blaShanks{si},'unavailable');
 blaChannel=NaN;
 if hasBla
  bf=fullfile(d,'BLA_parameters.json');bp=jsondecode(fileread(bf));
  assert(isequal(hp.intervals,bp.intervals));blaChannel=bp.channel0;inputs=[inputs;{bf}];
 end
 epochs=hp.intervals;exposure=zeros(height(st),1);for ep=1:size(epochs,1),exposure=exposure+max(0,min(st.end_s,epochs(ep,2))-max(st.start_s,epochs(ep,1)));end;assert(all(exposure<=st.end_s-st.start_s+1e-7));inputs=[inputs;{sf;fullfile(d,'HPC_parameters.json');fullfile(d,'HPC_artifact_intervals.csv')}];mask=readtable(fullfile(d,'HPC_artifact_intervals.csv'));
 afile='';if ~isempty(cfg.data_root),afile=fullfile(cfg.data_root,char(rats{si}),s,[s '.rip.evt']);end;hasAuthor=~isempty(afile)&&isfile(afile);if hasAuthor,author=read_author_ripples(afile);aw=state_at_peaks(author.peak_s,st);inputs=[inputs;{afile}];end
 for bi=1:numel(baselines)
  mode=char(baselines{bi});hfile=fullfile(d,['HPC_' mode '_events.csv']);bfile=fullfile(d,['BLA_' mode '_events.csv']);H=readtable(hfile);hs=state_at_peaks(H.peak_s,st);inputs=[inputs;{hfile}];
  if hasBla,B=readtable(bfile);bs=state_at_peaks(B.peak_s,st);inputs=[inputs;{bfile}];end
  for stage={'sleep','rem','nrem'}
   name=stage{1};if strcmp(name,'sleep'),codes=[3 5];elseif strcmp(name,'rem'),codes=5;else,codes=3;end;seconds=sum(exposure(ismember(st.buz_state,codes)));h=sum(ismember(hs,codes));b=NaN;if hasBla,b=sum(ismember(bs,codes));end;hr=NaN;br=NaN;if seconds>0,hr=h*3600/seconds;br=b*3600/seconds;end;row=table(string(s),seconds/3600,hp.channel0,h,hr,blaChannel,b,br,'VariableNames',{'session','duration_hours','hpc_channel0','hpc_events','hpc_events_per_hour','bla_channel0','bla_events','bla_events_per_hour'});field=[mode '_' name];if ~isfield(results,field),results.(field)=row;else,results.(field)=[results.(field);row];end
   A=NaN;D=NaN;M=NaN;MX=NaN;ap=NaN;dp=NaN;if hasAuthor,A=0;D=0;M=0;MX=0;for ep=1:size(epochs,1),bounds=epochs(ep,:);bad=[mask.start_s(mask.epoch==ep) mask.stop_s(mask.epoch==ep)];a=author.peak_s>=bounds(1)&author.peak_s<bounds(2)&~interval_overlap_flags(author.start_s,author.stop_s,bad);hsel=H.epoch==ep;for code=codes,aa=a&aw==code;dd=hsel&hs==code;[pairs,mx]=match_peaks(author.peak_s(aa),H.peak_s(dd),.05);A=A+sum(aa);D=D+sum(dd);M=M+size(pairs,1);MX=MX+mx;end,end;if A>0,ap=100*M/A;end;if D>0,dp=100*M/D;end,end
   authorResults=[authorResults;table(string(s),string(mode),string(name),hasAuthor,A,D,M,MX,ap,dp,'VariableNames',{'session','baseline','stage','author_available','author_events','detected_events','matched','maximum_cardinality','author_match_pct','detected_match_pct'})];
  end
 end
end
names=fieldnames(results);for i=1:numel(names),writetable(results.(names{i}),fullfile(out,[names{i} '_summary.csv']));end;writetable(authorResults,fullfile(out,'author_hpc_comparison.csv'));cfg.summary_run=run;cfg.summary_states=statesRoot;cfg.summary_sessions=sessions;cfg.summary_baselines=baselines;here=fileparts(mfilename('fullpath'));code={fullfile(here,'summarize_unified_matlab.m');fullfile(here,'unified_state_file.m');fullfile(here,'state_at_peaks.m');fullfile(here,'read_author_ripples.m');fullfile(here,'match_peaks.m');fullfile(here,'interval_overlap_flags.m');fullfile(here,'matlab_analysis_config.m');fullfile(here,'analysis_provenance.m');fullfile(here,'file_sha256.m')};analysis_provenance(out,cfg,inputs,code,'Full state duration denominator includes masked time; sleep=automatic NREM+REM; event state by negative filtered trough; authors are reference, not truth.','summary_provenance');
end
