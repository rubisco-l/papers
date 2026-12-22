function compare_baseline_rules()
% Compare prespecified NREM baseline ranking rules against author event labels.
% Existing candidate grid and quality exclusions are shared across rules.
% Ranking is within session and epoch; ties resolve by earlier start time.
% All methods are scored in a common held-out sleep interval excluding the
% union of selected windows. Author labels are a comparator, not ground truth.
cfg=matlab_analysis_config();out=cfg.output;assert(~isempty(out)&&~isfolder(out));mkdir(out);diary(fullfile(out,'run.log'));cleanup=onCleanup(@()diary('off'));
old=cfg.baseline_candidate_run;T=readtable(fullfile(old,'candidates.csv'),'TextType','string');refs=readtable(fullfile(old,'reference_manifest.csv'),'FileType','text','Delimiter',',','TextType','string');methods={'bursts','energy','variation','combined'};chosen=table();summary=table();inputs={fullfile(old,'candidates.csv');fullfile(old,'reference_manifest.csv')};
for si=1:numel(cfg.sessions)
 s=cfg.sessions{si};ref=char(refs.reference_run(refs.session==s));if ~isfolder(ref),ref=fullfile(cfg.root,ref);end;p=jsondecode(fileread(fullfile(ref,'detector_parameters.json')));mask=readtable(fullfile(ref,'artifact_intervals.csv'));sf=fullfile(cfg.states_root,s,'states_1s.csv');st=readtable(sf);authorfile=fullfile(cfg.data_root,s(1:5),s,[s '.rip.evt']);author=read_author_ripples(authorfile);aw=state_at_peaks(author.peak_s,st);ch=unique(T.channel0(T.session==s));assert(isscalar(ch));selected=zeros(size(p.intervals,1),numel(methods));
 for ep=1:size(p.intervals,1)
  q=T(T.session==s&T.epoch==ep&logical(T.eligible),:);assert(~isempty(q));ranked=zeros(height(q),3);columns={'initial_burst_proxy_count','median_band_power','power_robust_sd'};for k=1:3,[~,ord]=sortrows([q.(columns{k}) q.start_s],[1 2]);ranked(ord,k)=1:height(q);end;scores=[q.initial_burst_proxy_count q.median_band_power q.power_robust_sd mean(ranked,2)];
  for m=1:numel(methods),[~,ord]=sortrows([scores(:,m) q.start_s],[1 2]);j=ord(1);selected(ep,m)=q.start_s(j);chosen=[chosen;table(string(s),ep,string(methods{m}),ch,q.start_s(j),q.end_s(j),q.initial_burst_proxy_count(j),q.median_band_power(j),q.power_robust_sd(j),scores(j,m),'VariableNames',{'session','epoch','method','channel0','start_s','end_s','burst_proxy','median_band_power','power_robust_sd','score'})];end
 end
 refmask=readtable(fullfile(old,s,'epoch','artifact_intervals.csv'));assert(isequaln(mask,refmask));
 for m=1:numel(methods)
  name=methods{m};wins=[selected(:,m),selected(:,m)+60];prior='';
  for rank=1:3
   z=T(T.session==s&T.selected_rank==rank,:);z=sortrows(z,'epoch');if height(z)==size(wins,1)&&isequal([z.start_s z.end_s],wins),if rank==1,prior='one_minute';else,prior=sprintf('one_minute_rank%d',rank);end;break,end
  end
  if isempty(prior)
   dir=fullfile(out,s,name);setenv('HC14_OUTPUT_DIR',dir);opts=struct('noise_channel0',[],'noise_structure','','forced_channel0',ch,'reference_run',ref,'baseline_windows',wins,'candidate_channel0',p.candidate_channel0);ripple_detect_core(s,opts);source='new';
  else
   dir=fullfile(old,s,prior);source=['reused:' prior];
  end
  events=readtable(fullfile(dir,'detected_events.csv'));cand=readtable(fullfile(dir,'candidate_events.csv'));flags=logical(cand.artifact_overlap);assert(isequal(cand(~flags,{'epoch','start_s','peak_s','stop_s'}),events(:,{'epoch','start_s','peak_s','stop_s'})));dp=jsondecode(fileread(fullfile(dir,'detector_parameters.json')));assert(dp.selected_channel0==ch&&isequal(dp.baseline_windows,wins));assert(isequaln(readtable(fullfile(dir,'artifact_intervals.csv')),mask));dw=state_at_peaks(events.peak_s,st);inputs=[inputs;{fullfile(dir,'detected_events.csv');fullfile(dir,'candidate_events.csv');fullfile(dir,'detector_parameters.json');fullfile(dir,'artifact_intervals.csv')}];
  for scope={'sleep','NREM'}
   if strcmp(scope{1},'sleep'),states=[3 5];else,states=3;end;A=0;D=0;M=0;MX=0;
   for ep=1:size(p.intervals,1)
    a=author.peak_s>=p.intervals(ep,1)&author.peak_s<p.intervals(ep,2)&ismember(aw,states)&~interval_overlap_flags(author.start_s,author.stop_s,[mask.start_s(mask.epoch==ep) mask.stop_s(mask.epoch==ep)]);d=events.epoch==ep&ismember(dw,states);
    for w=unique(selected(ep,:)),a=a&~(author.peak_s>=w&author.peak_s<w+60);d=d&~(events.peak_s>=w&events.peak_s<w+60);end
    for state=states,[pairs,mx]=match_peaks(author.peak_s(a&aw==state),events.peak_s(d&dw==state),.05);A=A+sum(a&aw==state);D=D+sum(d&dw==state);M=M+size(pairs,1);MX=MX+mx;end
   end
   summary=[summary;table(string(s),string(name),string(scope{1}),string(source),A,D,M,100*M/A,100*M/D,2*M/(A+D),MX,'VariableNames',{'session','method','scope','event_source','author_events','detected_events','matched','author_match_pct','detected_match_pct','f1','maximum_cardinality'})];
  end
  fprintf('%s %s %s complete\n',s,name,source);
 end
 inputs=[inputs;{sf;authorfile;fullfile(ref,'detector_parameters.json');fullfile(ref,'artifact_intervals.csv')}];
end
writetable(chosen,fullfile(out,'selected_windows.csv'));writetable(summary,fullfile(out,'comparison.csv'));code={'compare_baseline_rules.m','matlab_analysis_config.m','ripple_detect_core.m','read_author_ripples.m','state_at_peaks.m','match_peaks.m','interval_overlap_flags.m','analysis_provenance.m','file_sha256.m'};here=fileparts(mfilename('fullpath'));code=cellfun(@(x)fullfile(here,x),code,'UniformOutput',false);analysis_provenance(out,cfg,inputs,code,'Four prespecified ranking rules. Per epoch union of all selected baseline windows excluded by peak from common heldout comparison; author labels not ground truth.','provenance');
end
