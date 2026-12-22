function run_batch(outputDir)
cfg=batch_config();codeDir=fileparts(mfilename('fullpath'));root=fileparts(fileparts(codeDir));addpath(genpath(cfg.buzcodeRoot));addpath(codeDir,'-begin');addpath(fullfile(codeDir,'compat'),'-begin');set(groot,'defaultFigureVisible','off','defaultAxesColor','w','defaultAxesXColor','k','defaultAxesYColor','k','defaultTextColor','k');
if nargin==0,outputDir=fullfile(root,'result',['fig2c_batch_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);end
assert(~isfolder(outputDir),'Output already exists');mkdir(outputDir);M=build_manifest(cfg);writetable(M,fullfile(outputDir,'session_inventory.csv'));allT=table();status=struct([]);
for i=1:height(M)
 rec=M(i,:);out=fullfile(outputDir,'sessions',char(rec.session_name));s=struct('rat',rec.rat,'session_index',rec.session_index,'session_name',rec.session_name,'expected_cells',rec.expected_cells,'status',"missing_data",'computed_cells',0,'run_wake_fraction',NaN,'qc_pass',false,'message',"");
 if rec.data_complete
  mkdir(out);fprintf('\nSTART %s (%d of %d)\n',rec.session_name,i,height(M));
  try
   [T,q]=run_one(cfg,rec,out); allT=[allT;T];s.status="complete";s.computed_cells=height(T);s.run_wake_fraction=q.run_wake_fraction;s.qc_pass=q.qc_pass;if ~q.qc_pass,s.message="Review: run-wake or motion QC";end
   fprintf('DONE %s cells=%d runWake=%.3f qc=%d\n',rec.session_name,height(T),q.run_wake_fraction,q.qc_pass);
  catch e
   s.status="failed";s.message=string(e.message);f=fopen(fullfile(out,'failure.txt'),'w');fprintf(f,'%s',getReport(e,'extended'));fclose(f);fprintf(2,'FAILED %s: %s\n',rec.session_name,e.message);
  end
 end
 status=[status;s];writetable(struct2table(status),fullfile(outputDir,'session_status.csv'));if ~isempty(allT),writetable(allT,fullfile(outputDir,'all_computed_cells.csv'));end
end
if ~isempty(allT)
 S=struct2table(status); good=S.session_name(S.status=="complete" & S.qc_pass); kept=allT(ismember(allT.session_name,good),:);writetable(kept,fullfile(outputDir,'qc_pass_cells.csv'));if ~isempty(kept),plot_batch(kept,outputDir);end
end
summary=struct('created',char(datetime('now','TimeZone','local')),'matlab',version,'buzcode_revision',cfg.buzcodeRevision,'input_config',cfg,'available',sum(M.data_complete),'expected_sessions',height(M),'completed',sum(string({status.status})=="complete"),'qc_pass',sum([status.qc_pass]),'run_wake_qc_threshold',cfg.runWakeReviewThreshold,'qc_note','Diagnostic heuristic only; no manual or independent state validation; failed QC results are excluded from main plot but retained in all_computed_cells.csv.');
f=fopen(fullfile(outputDir,'run_summary.json'),'w');fwrite(f,jsonencode(summary,PrettyPrint=true));fclose(f);disp(summary);fprintf('OUTPUT_DIR %s\n',outputDir);
end
