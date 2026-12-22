function assemble_sleep_states(outputDir)
% Assemble configured existing state files into a non-overwriting collection.
% Input: optional new output directory. Output: sessions, manifest and provenance.
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));
if nargin<1,outputDir=fullfile(root,'result','sleep_states',['combined_' char(datetime('now','Format','yyyyMMdd_HHmmss'))]);end
assert(~isfolder(outputDir),'Output already exists');
sourceFile=fullfile(here,'sleep_collection_sources.csv');T=readtable(sourceFile,'TextType','string','Delimiter',',');
assert(numel(unique(T.session))==height(T),'Duplicate session in collection configuration');
addpath(fullfile(root,'analysis','ripple_detection'));mkdir(fullfile(outputDir,'sessions'));rows=struct([]);
for i=1:height(T)
 s=char(T.session(i));src=fullfile(root,char(T.source_run(i)),'sessions',s);state=fullfile(src,'states_1s.csv');qcFile=fullfile(src,'qc.json');
 row=struct('session',string(s),'status',"missing",'qc_pass',false,'source_run',T.source_run(i),'source_state_sha256',"",'source_qc_sha256',"",'message',"");
 if isfile(state)&&isfile(qcFile)
  try
   x=readtable(state);assert(all(ismember({'start_s','end_s','buz_state'},x.Properties.VariableNames)));
   assert(height(x)>0&&all(ismember(x.buz_state,[0 1 3 5]))&&all(abs(x.end_s-x.start_s-1)<1e-7)&&all(abs(x.start_s(2:end)-x.end_s(1:end-1))<1e-7));
   qc=jsondecode(fileread(qcFile));assert(strcmp(qc.session,s));dest=fullfile(outputDir,'sessions',s);mkdir(dest);
   copyfile(state,fullfile(dest,'states_1s.csv'));copyfile(qcFile,fullfile(dest,'qc.json'));
   h1=file_sha256(state);h2=file_sha256(qcFile);assert(strcmp(h1,file_sha256(fullfile(dest,'states_1s.csv')))&&strcmp(h2,file_sha256(fullfile(dest,'qc.json'))));
   row.status="complete";row.qc_pass=logical(qc.qc_pass);row.source_state_sha256=string(h1);row.source_qc_sha256=string(h2);
  catch e,row.status="failed";row.message=string(e.message);end
 else,row.message="Source states_1s.csv or qc.json missing";end
 rows=[rows;row]; %#ok<AGROW>
end
manifest=struct2table(rows);writetable(manifest,fullfile(outputDir,'session_status.csv'));
% Inventory the session directories on the configured data drive as well.
dataRoot=getenv('HC14_DATA_ROOT');assert(~isempty(dataRoot),'HC14_DATA_ROOT missing');
dataRootAvailable=isfolder(dataRoot);rats=dir(fullfile(dataRoot,'Rat*'));inventory=struct([]);
for ri=1:numel(rats)
 if ~rats(ri).isdir||isempty(regexp(rats(ri).name,'^Rat[0-9]{2}$','once')),continue;end
 dirs=dir(fullfile(rats(ri).folder,rats(ri).name,[rats(ri).name '-*']));
 for di=1:numel(dirs)
  name=dirs(di).name;if ~dirs(di).isdir||isempty(regexp(name,'^Rat[0-9]{2}-[0-9]{8}$','once')),continue;end
  stem=fullfile(dirs(di).folder,name,name);idx=find(manifest.session==string(name));item=struct('session',string(name),'lfp',isfile([stem '.lfp']),'xml',isfile([stem '.xml']),'cat_evt',isfile([stem '.cat.evt']),'state_status',"unscored",'qc_pass',false);
  if ~isempty(idx),assert(isscalar(idx));item.state_status=manifest.status(idx);item.qc_pass=manifest.qc_pass(idx);end
  inventory=[inventory;item]; %#ok<AGROW>
 end
end
if ~isempty(inventory),writetable(sortrows(struct2table(inventory),'session'),fullfile(outputDir,'data_inventory.csv'));end
copyfile(sourceFile,fullfile(outputDir,'source_config.csv'));
[status,rev]=system(sprintf('git -C "%s" rev-parse HEAD',root));if status~=0,rev='unavailable';end
info=struct('created',char(datetime('now','TimeZone','local')),'source_config',sourceFile,'source_config_sha256',file_sha256(sourceFile),'complete',sum(manifest.status=="complete"),'failed_or_missing',sum(manifest.status~="complete"),'data_root_available_at_inventory',dataRootAvailable,'note','Automatic candidate states; QC checks are not independent validation. Original per-run full output remains at source_run.','git_revision',strtrim(rev));
fid=fopen(fullfile(outputDir,'run_summary.json'),'w');fwrite(fid,jsonencode(info,PrettyPrint=true));fclose(fid);
fprintf('OUTPUT_DIR %s\n',outputDir);disp(manifest(:,{'session','status','qc_pass','message'}));
end
