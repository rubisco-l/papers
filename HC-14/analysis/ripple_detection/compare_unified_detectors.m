function compare_unified_detectors(fmaRun,buzRat0810,buzRat11)
% Paired comparison using the saved Buzcode reference for each session.
% One-to-one matching within each epoch and state, negative peaks <=50 ms.
cfg=unified_config();assert(strcmp(cfg.detector,'fmatoolbox')&&isfolder(fmaRun));rows=table();checks=table();inputs={};
for i=1:numel(cfg.sessions)
 s=cfg.sessions{i};if startsWith(s,'Rat11-'),ref=buzRat11;else,ref=buzRat0810;end;fd=fullfile(fmaRun,s);bd=fullfile(ref,s);st=readtable(cfg.state_files{i});inputs=[inputs;{cfg.state_files{i}}];
 for reg={'HPC','BLA'}
  region=reg{1};
  if strcmp(region,'BLA')&&strcmp(cfg.records(i).bla_shanks,'unavailable'),continue;end
  suffixes={'channel_selection.csv','artifact_intervals.csv'};for k=1:numel(suffixes),a=fullfile(fd,[region '_' suffixes{k}]);b=fullfile(bd,[region '_' suffixes{k}]);assert(isequaln(readtable(a,'TextType','string'),readtable(b,'TextType','string')),'Channel or mask differs: %s %s',s,region);inputs=[inputs;{a;b}];end
  a=fullfile(fd,[region '_epoch_events.csv']);b=fullfile(bd,[region '_epoch_events.csv']);F=readtable(a);B=readtable(b);fs=state_at_peaks(F.peak_s,st);bs=state_at_peaks(B.peak_s,st);inputs=[inputs;{a;b}];checks=[checks;table(string(s),string(region),true,true,'VariableNames',{'session','region','channel_selection_equal','artifact_mask_equal'})];
  for stage={'sleep','nrem','rem'}
   if strcmp(stage{1},'sleep'),codes=[3 5];elseif strcmp(stage{1},'nrem'),codes=3;else,codes=5;end
   nf=0;nb=0;matched=0;maximum=0;epochs=union(F.epoch,B.epoch)';for ep=epochs,for code=codes,fp=F.peak_s(F.epoch==ep&fs==code);bp=B.peak_s(B.epoch==ep&bs==code);[pairs,mx]=match_peaks(fp,bp,.05);nf=nf+numel(fp);nb=nb+numel(bp);matched=matched+size(pairs,1);maximum=maximum+mx;end,end
   pctf=NaN;pctb=NaN;if nf>0,pctf=100*matched/nf;end;if nb>0,pctb=100*matched/nb;end;rows=[rows;table(string(s),string(region),string(stage{1}),nf,nb,matched,maximum,pctf,pctb,'VariableNames',{'session','region','stage','fma_events','buz_events','matched','maximum_cardinality','fma_matched_pct','buz_matched_pct'})];
  end
 end
end
out=fullfile(fmaRun,'detector_comparison');assert(~isfolder(out));mkdir(out);writetable(rows,fullfile(out,'paired_events.csv'));writetable(checks,fullfile(out,'input_checks.csv'));here=fileparts(mfilename('fullpath'));analysis_provenance(out,cfg,inputs,{fullfile(here,'compare_unified_detectors.m');fullfile(here,'match_peaks.m');fullfile(here,'state_at_peaks.m');fullfile(here,'analysis_provenance.m');fullfile(here,'file_sha256.m')},'FMA versus saved Buzcode; equal channel selection and regional artifact intervals; one-to-one negative-peak tolerance 50 ms within epoch and automatic state.');fprintf('PASS: %d paired region checks, %d state comparisons.\n',height(checks),height(rows));
end
