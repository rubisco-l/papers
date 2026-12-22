function summarize_oneminute_matlab()
% Summarize fixed-channel baseline comparisons, matching same epoch/state.
% Requires HC14_BASELINE_PILOT_DIR and matlab_analysis_config paths.
cfg=matlab_analysis_config();run=getenv('HC14_BASELINE_PILOT_DIR');assert(isfolder(run)&&~isempty(cfg.data_root));cs=readtable(fullfile(run,'candidates.csv'),'TextType','string');sessions=unique(cs.session,'stable');cond={'epoch','one_minute','one_minute_rank2','one_minute_rank3','fma_one_minute'};scopes={'recording_sleep','sleep','sleep_heldout'};output=table();checks=table();inputs={fullfile(run,'candidates.csv');fullfile(run,'reference_manifest.csv')};
for si=1:numel(sessions)
 s=char(sessions(si));dir=fullfile(run,s);inputs=[inputs;{fullfile(cfg.states_root,s,'states_1s.csv');fullfile(cfg.data_root,s(1:5),s,[s '.rip.evt']);fullfile(dir,'epoch','detector_parameters.json');fullfile(dir,'epoch','artifact_intervals.csv');fullfile(dir,'epoch','run_metadata.json')}];p=jsondecode(fileread(fullfile(dir,'epoch','detector_parameters.json')));meta=jsondecode(fileread(fullfile(dir,'epoch','run_metadata.json')));ch=meta.channel0;bad=readtable(fullfile(dir,'epoch','artifact_intervals.csv'));st=readtable(fullfile(cfg.states_root,s,'states_1s.csv'));assert(all(abs(st.start_s(2:end)-st.end_s(1:end-1))<1e-8),'state gaps not supported');author=read_author_ripples(fullfile(cfg.data_root,s(1:5),s,[s '.rip.evt']));aw=stateat(author.peak_s,st);selected=cs(cs.session==string(s)&cs.selected_rank>0,:);
 for ep=1:size(p.intervals,1)
  for rank=1:3
   window=selected(selected.epoch==ep&selected.selected_rank==rank,:);assert(height(window)==1 && abs(window.end_s-window.start_s-60)<1e-8);bins=st.start_s<window.end_s & st.end_s>window.start_s;assert(any(bins)&&all(st.buz_state(bins)==3)&&min(st.start_s(bins))<=window.start_s&&max(st.end_s(bins))>=window.end_s);mask=bad(bad.epoch==ep,:);assert(~any(mask.start_s<window.end_s&mask.stop_s>window.start_s));
  end
 end
 for ci=1:numel(cond)
  name=cond{ci};d=fullfile(dir,name);assert(isfolder(d));inputs=[inputs;{fullfile(d,'candidate_events.csv');fullfile(d,'detected_events.csv')}];if startsWith(name,'fma'),inputs=[inputs;{fullfile(d,'parameters.json')}];else,inputs=[inputs;{fullfile(d,'detector_parameters.json');fullfile(d,'artifact_intervals.csv')}];end;if startsWith(name,'fma'),q=jsondecode(fileread(fullfile(d,'parameters.json')));assert(q.channel0==ch&&isequal(q.thresholds_sd,[1;4])||q.channel0==ch&&isequal(q.thresholds_sd,[1 4]));else,q=jsondecode(fileread(fullfile(d,'detector_parameters.json')));assert(q.selected_channel0==ch&&strcmp(q.reference_run,p.reference_run));end
  if ci>1&&ci<5,mb=readtable(fullfile(d,'artifact_intervals.csv'));assert(isequaln(bad,mb));end
  c=readtable(fullfile(d,'candidate_events.csv'));events=readtable(fullfile(d,'detected_events.csv'));flags=logical(c.artifact_overlap);assert(isequal(c(~flags,{'epoch','start_s','peak_s','stop_s'}),events(:,{'epoch','start_s','peak_s','stop_s'})));assert(all(events.start_s<=events.peak_s&events.peak_s<=events.stop_s));dw=stateat(events.peak_s,st);
  for scopeidx=1:numel(scopes)
   scope=scopes{scopeidx};A=0;D=0;M=0;MX=0;
   for ep=1:size(p.intervals,1)
    epoch=p.intervals(ep,:);mask=bad(bad.epoch==ep,:);aselect=author.peak_s>=epoch(1)&author.peak_s<epoch(2)&~overlap(author.start_s,author.stop_s,mask.start_s,mask.stop_s);dselect=events.epoch==ep;assert(~any(overlap(events.start_s(dselect),events.stop_s(dselect),mask.start_s,mask.stop_s)));
    if scopeidx>1,aselect=aselect&ismember(aw,[3 5]);dselect=dselect&ismember(dw,[3 5]);end
    if scopeidx==3,w=selected(selected.epoch==ep,:);for j=1:height(w),aselect=aselect&~(author.peak_s>=w.start_s(j)&author.peak_s<w.end_s(j));dselect=dselect&~(events.peak_s>=w.start_s(j)&events.peak_s<w.end_s(j));end,end
    if scopeidx==1,groups=0;else,groups=[3 5];end
    for g=groups
     aa=aselect;dd=dselect;if g~=0,aa=aa&aw==g;dd=dd&dw==g;end
     av=author.peak_s(aa);dv=events.peak_s(dd);[pairs,mx]=match_peaks(av,dv,.05);A=A+numel(av);D=D+numel(dv);M=M+size(pairs,1);MX=MX+mx;
    end
   end
   z=table(string(s),ch,string(name),string(scope),A,D,M,100*M/max(A,1),100*M/max(D,1),MX,M==MX,'VariableNames',{'session','channel0','condition','scope','author_eligible','detected','matched','author_match_pct','detected_match_pct','maximum_cardinality','greedy_equals_maximum'});if A==0,z.author_match_pct=NaN;end;if D==0,z.detected_match_pct=NaN;end;output=[output;z];
  end
  checks=[checks;table(string(s),string(name),height(c),height(events),sum(flags),'VariableNames',{'session','condition','candidate_total','detected_total','excluded_by_mask'})];
 end
 fprintf('%s matched\n',s);
end
writetable(output,fullfile(run,'comparison_matlab.csv'));writetable(checks,fullfile(run,'verification_matlab.csv'));here=fileparts(mfilename('fullpath'));code={fullfile(here,'summarize_oneminute_matlab.m');fullfile(here,'read_author_ripples.m');fullfile(here,'match_peaks.m');fullfile(here,'matlab_analysis_config.m');fullfile(here,'analysis_provenance.m');fullfile(here,'file_sha256.m')};analysis_provenance(run,cfg,inputs,code,'Greedy ascending peak distance <=50ms and ordered maximum-cardinality audit; automatic states and label-channel hypothesis unvalidated; event filtering by peak; author reference not ground truth.','comparison_matlab_provenance');
end
function code=stateat(t,st)
% The last edge is excluded to preserve [start,end) state semantics.
idx=discretize(t,[st.start_s;st.end_s(end)]);valid=~isnan(idx);code=zeros(size(t));code(valid)=st.buz_state(idx(valid));code(t>=st.end_s(end))=0;
end
function yes=overlap(a,b,l,r)
yes=false(size(a));for j=1:numel(l),yes=yes|(a<r(j)&b>l(j));end
end
