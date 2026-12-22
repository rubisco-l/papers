function analyze_overlap()
% MATLAB-native HPC/BLA overlap. Same-event matching maximizes summed overlap;
% peak proximity allows reuse. Outputs comparable to analyze_overlap.py.
cfg=matlab_analysis_config();out=cfg.output;assert(~isempty(out)&&~isfolder(out));mkdir(out);diary(fullfile(out,'run.log'));cleanup=onCleanup(@()diary('off'));strata=table();pairsOut=table();excluded=table();inputs={cfg.overlap_manifest};
for si=1:numel(cfg.coripple_sessions)
 s=cfg.coripple_sessions{si};d=fullfile(cfg.coripple_run,s);inputs=[inputs;{cfg.overlap_state_files{si};fullfile(d,'HPC_parameters.json');fullfile(d,'BLA_parameters.json');fullfile(d,'HPC_artifact_intervals.csv');fullfile(d,'BLA_artifact_intervals.csv')}];st=readtable(cfg.overlap_state_files{si});hp=jsondecode(fileread(fullfile(d,'HPC_parameters.json')));bp=jsondecode(fileread(fullfile(d,'BLA_parameters.json')));assert(isequal(hp.intervals,bp.intervals));epochs=hp.intervals;mh=readtable(fullfile(d,'HPC_artifact_intervals.csv'));mb=readtable(fullfile(d,'BLA_artifact_intervals.csv'));mask=merge_intervals_matlab([[mh.start_s mh.stop_s];[mb.start_s mb.stop_s]]);
 for bi=1:numel(cfg.overlap_baselines)
  base=cfg.overlap_baselines{bi};inputs=[inputs;{fullfile(d,['HPC_' base '_events.csv']);fullfile(d,['BLA_' base '_events.csv'])}];H=readtable(fullfile(d,['HPC_' base '_events.csv']));B=readtable(fullfile(d,['BLA_' base '_events.csv']));H.id=(1:height(H))';B.id=(1:height(B))';[H,eh]=prepare(H,st,epochs,mask);[B,eb]=prepare(B,st,epochs,mask);
  excluded=[excluded;table(string(s),string(base),"HPC",eh,height(H),'VariableNames',{'session','baseline','region','removed_by_union_mask','retained'});table(string(s),string(base),"BLA",eb,height(B),'VariableNames',{'session','baseline','region','removed_by_union_mask','retained'})];
  for stage={'NREM','REM','sleep'}
   stageName=stage{1};if strcmp(stageName,'NREM'),codes=3;elseif strcmp(stageName,'REM'),codes=5;else,codes=[3 5];end
   for ep=1:size(epochs,1)
    for state=codes
     h=H(H.epoch==ep&H.state==state,:);b=B(B.epoch==ep&B.state==state,:);assert(issorted(h.stop_s)&&issorted(b.stop_s));
     for threshold=cfg.overlap_ms
      p=match_overlap([h.start_s h.stop_s],[b.start_s b.stop_s],threshold/1000);n=size(p,1);strata=[strata;makeRow(s,base,stageName,ep,state,'overlap',threshold,height(h),height(b),n,n)];
      if threshold==25&&n>0
       i=p(:,1);j=p(:,2);q=table(repmat(string(s),n,1),repmat(string(base),n,1),repmat(string(stageName),n,1),repmat(ep,n,1),repmat(state,n,1),h.id(i),b.id(j),h.start_s(i),h.peak_s(i),h.stop_s(i),b.start_s(j),b.peak_s(j),b.stop_s(j),p(:,3)*1000,(b.peak_s(j)-h.peak_s(i))*1000,'VariableNames',{'session','baseline','stage','epoch','state','hpc_id','bla_id','hpc_start_s','hpc_peak_s','hpc_stop_s','bla_start_s','bla_peak_s','bla_stop_s','overlap_ms','peak_lag_ms'});pairsOut=[pairsOut;q];
      end
     end
     peaks=sort(b.peak_s);for window=cfg.peak_windows_ms
      count=0;j=1;for i=1:height(h),t=h.peak_s(i);while j<=numel(peaks)&&peaks(j)<t-window/1000-1e-12,j=j+1;end;if j<=numel(peaks)&&peaks(j)<=t+window/1000+1e-12,count=count+1;end,end
      strata=[strata;makeRow(s,base,stageName,ep,state,'peak',window,height(h),height(b),count,NaN)];
     end
    end
   end
  end
 end
 fprintf('%s complete\n',s);
end
[G,sess,base,stage,method,th]=findgroups(strata.session,strata.baseline,strata.stage,strata.method,strata.threshold_ms);h=splitapply(@sum,strata.hpc,G);b=splitapply(@sum,strata.bla,G);a=splitapply(@sum,strata.matched_hpc,G);bb=splitapply(@(x)sum(x,'omitnan'),strata.matched_bla,G);bb(method=="peak")=NaN;hf=a./h;bf=bb./b;summary=table(sess,base,stage,method,th,h,b,a,bb,hf,bf,'VariableNames',{'session','baseline','stage','method','threshold_ms','hpc','bla','matched_hpc','matched_bla','hpc_fraction','bla_fraction'});writetable(summary,fullfile(out,'summary.csv'));writetable(strata,fullfile(out,'strata.csv'));writetable(pairsOut,fullfile(out,'pairs_overlap25.csv'));writetable(excluded,fullfile(out,'mask_exclusions.csv'));here=fileparts(mfilename('fullpath'));code={fullfile(here,'analyze_overlap.m');fullfile(here,'match_overlap.m');fullfile(here,'merge_intervals_matlab.m');fullfile(here,'interval_overlap_flags.m');fullfile(here,'state_at_peaks.m');fullfile(here,'matlab_analysis_config.m');fullfile(here,'analysis_provenance.m');fullfile(here,'file_sha256.m')};analysis_provenance(out,cfg,inputs,code,'same epoch/state, union masks, strict overlap, ordered maximum total overlap; peak may reuse; states and BLA events unvalidated');
end
function [E,removed]=prepare(E,st,epochs,mask)
assert(all(E.start_s<=E.peak_s&E.peak_s<=E.stop_s));for i=1:height(E),assert(E.epoch(i)>=1&&E.epoch(i)<=size(epochs,1)&&E.peak_s(i)>=epochs(E.epoch(i),1)&&E.peak_s(i)<epochs(E.epoch(i),2));end
bad=interval_overlap_flags(E.start_s,E.stop_s,mask);removed=sum(bad);E=E(~bad,:);E.state=state_at_peaks(E.peak_s,st);E=sortrows(E,{'epoch','start_s'});
end
function row=makeRow(s,b,stage,ep,state,method,th,h,bl,m,mb)
row=table(string(s),string(b),string(stage),ep,state,string(method),th,h,bl,m,mb,'VariableNames',{'session','baseline','stage','epoch','state','method','threshold_ms','hpc','bla','matched_hpc','matched_bla'});
end
