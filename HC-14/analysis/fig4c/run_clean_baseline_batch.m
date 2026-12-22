function run_clean_baseline_batch()
% Five independent sleep-epoch analyses; error files remain in a new run folder.
root=getenv('HC14_BATCH_OUTPUT');assert(~isempty(root)&&~isfolder(root));mkdir(root);
names={'Rat08-20130709','Rat08-20130710','Rat10-20140619','Rat10-20140620','Rat10-20140622'};
for i=1:numel(names)
 name=names{i};fprintf('\n=== %s ===\n',name);out=fullfile(root,name);setenv('HC14_OUTPUT_DIR',out);
 try
  detect_clean_baseline(name);fprintf('COMPLETED %s\n',name);
 catch e
  fprintf(2,'FAILED %s\n%s\n',name,getReport(e,'extended'));if ~isfolder(out),mkdir(out);end;f=fopen(fullfile(out,'error.txt'),'w');fprintf(f,'%s',getReport(e,'extended'));fclose(f);
 end
end
end
