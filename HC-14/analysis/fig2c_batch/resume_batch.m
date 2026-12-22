function resume_batch(previousDir,outputDir)
% Finish a partially interrupted batch in a new result directory.
cfg=batch_config();codeDir=fileparts(mfilename('fullpath'));root=fileparts(fileparts(codeDir));addpath(genpath(cfg.buzcodeRoot));addpath(codeDir,'-begin');addpath(fullfile(codeDir,'compat'),'-begin');set(groot,'defaultFigureVisible','off','defaultAxesColor','w','defaultAxesXColor','k','defaultAxesYColor','k','defaultTextColor','k');
if nargin<2,outputDir=fullfile(root,'result',['fig2c_resumed_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);end
assert(~isfolder(outputDir),'Output exists');assert(isfile(fullfile(previousDir,'session_status.csv')),'Prior run missing');mkdir(outputDir);M=build_manifest(cfg);writetable(M,fullfile(outputDir,'session_inventory.csv'));old=readtable(fullfile(previousDir,'session_status.csv'),'TextType','string');allT=table();status=struct([]);
for i=1:height(M)
 rec=M(i,:);name=char(rec.session_name);out=fullfile(outputDir,'sessions',name);prev=fullfile(previousDir,'sessions',name);before=old(old.session_name==rec.session_name,:);assert(height(before)==1);
 s=struct('rat',rec.rat,'session_index',rec.session_index,'session_name',rec.session_name,'expected_cells',rec.expected_cells,'status',"missing_data",'computed_cells',0,'run_wake_fraction',NaN,'qc_pass',false,'message',"");
 if before.status=="complete"
  mkdir(out);copyfile(fullfile(prev,'cell_rates.csv'),fullfile(out,'cell_rates.csv'));copyfile(fullfile(prev,'states_1s.csv'),fullfile(out,'states_1s.csv'));copyfile(fullfile(prev,'qc.json'),fullfile(out,'qc.json'));T=readtable(fullfile(out,'cell_rates.csv'),'TextType','string');assert(height(T)==rec.expected_cells);q=jsondecode(fileread(fullfile(out,'qc.json')));s.status="complete";s.computed_cells=height(T);s.run_wake_fraction=q.run_wake_fraction;s.qc_pass=q.qc_pass;s.message="copied verified prior result";allT=[allT;T];
 elseif rec.data_complete
  mkdir(out);cached=fullfile(prev,'staging',name);if ~isfile(fullfile(cached,[name '.SleepState.states.mat'])),cached='';end
  try
   [T,q]=run_one(cfg,rec,out,cached);s.status="complete";s.computed_cells=height(T);s.run_wake_fraction=q.run_wake_fraction;s.qc_pass=q.qc_pass;s.message="resumed saved scoring";allT=[allT;T];
  catch e
   s.status="failed";s.message=string(e.message);f=fopen(fullfile(out,'failure.txt'),'w');fprintf(f,'%s',getReport(e,'extended'));fclose(f);
  end
 elseif before.status=="failed"
  s.status="failed";s.message="input unavailable to resume";
 end
 status=[status;s];
end
S=struct2table(status);writetable(S,fullfile(outputDir,'session_status.csv'));writetable(allT,fullfile(outputDir,'all_computed_cells.csv'));good=S.session_name(S.status=="complete"&S.qc_pass);kept=allT(ismember(allT.session_name,good),:);writetable(kept,fullfile(outputDir,'qc_pass_cells.csv'));if ~isempty(kept),plot_batch(kept,outputDir);end
summary=struct('created',char(datetime('now','TimeZone','local')),'matlab',version,'previousRun',previousDir,'buzcode_revision',cfg.buzcodeRevision,'expected_sessions',height(M),'available',sum(M.data_complete),'completed',sum(S.status=="complete"),'qc_pass',sum(S.qc_pass),'run_wake_qc_threshold',cfg.runWakeReviewThreshold,'qc_note','Heuristic only, not independent state validation');f=fopen(fullfile(outputDir,'run_summary.json'),'w');fwrite(f,jsonencode(summary,PrettyPrint=true));fclose(f);disp(S);fprintf('OUTPUT_DIR %s\n',outputDir);
end
