function verify_unified_matlab(run,statesRoot,sessions,baselines,blaShanks)
% Verify channel ranking, artifact partitions, event times and state summaries.
% Comparisons with author events are descriptive; see summary provenance.
if nargin<5,blaShanks=repmat({'mapped'},size(sessions));end
assert(isfolder(run));rows=table();for si=1:numel(sessions)
 s=char(sessions{si});d=fullfile(run,s);st=readtable(unified_state_file(statesRoot,s,si));assert(all(abs(st.start_s(2:end)-st.end_s(1:end-1))<1e-8));
 for region={'HPC','BLA'}
  name=region{1};
  if strcmp(name,'BLA')&&strcmp(blaShanks{si},'unavailable')
   assert(~isfile(fullfile(d,'BLA_parameters.json')),'Unexpected BLA result');
   continue
  end
  p=jsondecode(fileread(fullfile(d,[name '_parameters.json'])));assert(strcmp(p.session,s)&&strcmp(p.region,name));C=readtable(fullfile(d,[name '_channel_selection.csv']));[~,ix]=sort(C.rms_mean_median_score,'descend');assert(height(C)>=2&&C.channel0(ix(1))==p.channel0&&C.channel0(ix(2))==p.runner_channel0&&sum(logical(C.selected))==1&&sum(logical(C.runner_up))==1);mask=readtable(fullfile(d,[name '_artifact_intervals.csv']));
  for ep=1:size(p.intervals,1),bad=[mask.start_s(mask.epoch==ep) mask.stop_s(mask.epoch==ep)];assert(all(bad(:,1)>=p.intervals(ep,1)&bad(:,2)<=p.intervals(ep,2)&bad(:,1)<bad(:,2)));assert(isempty(bad)||all(bad(2:end,1)>bad(1:end-1,2)));end
  for bi=1:numel(baselines)
   mode=char(baselines{bi});candidates=readtable(fullfile(d,[name '_' mode '_candidates.csv']));events=readtable(fullfile(d,[name '_' mode '_events.csv']));flags=logical(candidates.artifact_overlap);keys={'epoch','start_s','peak_s','stop_s','peak_normed_power'};assert(isequaln(candidates(~flags,keys),events(:,keys)),'Candidate/final partition mismatch');assert(all(candidates.start_s<=candidates.peak_s&candidates.peak_s<=candidates.stop_s));assert(all(ismember(candidates.epoch,1:size(p.intervals,1))));
   for ep=1:size(p.intervals,1),bad=[mask.start_s(mask.epoch==ep) mask.stop_s(mask.epoch==ep)];sel=candidates.epoch==ep;assert(isequal(flags(sel),interval_overlap_flags(candidates.start_s(sel),candidates.stop_s(sel),bad)));assert(all(candidates.peak_s(sel)>=p.intervals(ep,1)&candidates.peak_s(sel)<p.intervals(ep,2)));assert(issorted(candidates.peak_s(sel)));end
   state=state_at_peaks(events.peak_s,st);for stage={'sleep','rem','nrem'},if strcmp(stage{1},'sleep'),codes=[3 5];elseif strcmp(stage{1},'rem'),codes=5;else,codes=3;end;summary=readtable(fullfile(run,'summary',[mode '_' stage{1} '_summary.csv']),'TextType','string');q=summary(summary.session==string(s),:);assert(height(q)==1);if strcmp(name,'HPC'),n=q.hpc_events;else,n=q.bla_events;end;assert(n==sum(ismember(state,codes)),'State count mismatch');end
   rows=[rows;table(string(s),string(name),string(mode),height(candidates),height(events),sum(flags),'VariableNames',{'session','region','baseline','candidates','events','rejected_artifacts'})];
  end
 end
end
writetable(rows,fullfile(run,'verification.csv'));fprintf('PASS: %d region/baseline event partitions, channel scores, and state counts.\n',height(rows));
end
