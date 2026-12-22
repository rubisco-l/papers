function run_session(session)
% Run one validated hc-14 session; never modify input or overwrite output.
if nargin<1,error('Supply a session name');end;cfg=ripple_config();T=readtable(cfg.candidate_file,'TextType','string');hit=T(T.session==string(session),:);assert(height(hit)==1,'Only the six listed sessions are configured');
rat=session(1:5);sh=load(fullfile(cfg.info_root,[rat '-Info'],'ShankChannels.mat'));q=sh.shankchannels(sh.shankchannels(:,1)==hit.control_shank,2);assert(numel(q)==1&&q==hit.channel0,'Candidate channel does not match author ShankChannels');opts=struct('noise_channel0',[],'noise_structure','');
if strcmp(cfg.noise_mode,'candidate')
 opts.noise_channel0=hit.channel0;opts.noise_structure=char(hit.putative_structure);
 % Recheck current session anatomy against author mapping before using it.
 if strcmp(rat,'Rat10')
  idx=findSessionIndex(fullfile(cfg.info_root,'Rat10-Info','Rat10-SessionList'),session);n=load(fullfile(cfg.info_root,'Rat10-Info','Structures','CeCM.mat'));b=load(fullfile(cfg.info_root,'Rat10-Info','Structures','BLA.mat'));h=load(fullfile(cfg.info_root,'Rat10-Info','Structures','Hpc.mat'));assert(any(n.CeCM(:,1)==idx&n.CeCM(:,2)==hit.control_shank)&&~any(b.BLA(:,1)==idx&b.BLA(:,2)==hit.control_shank)&&~any(h.Hpc(:,1)==idx&h.Hpc(:,2)==hit.control_shank),'Noise channel failed anatomy check');
 else
  mapping=readtable(fullfile(cfg.analysis_root,'fig2c_batch','rat08_bla_shanks.csv'));known={'Rat08-20130708','Rat08-20130709','Rat08-20130710'};sessidx=find(strcmp(known,session));assert(numel(sessidx)==1,'Unexpected Rat08 session');
  assert(~any(mapping.session==sessidx & mapping.shank==hit.control_shank)&&hit.control_shank>4,'Noise channel overlaps BLA or HPC');
  % Cx/DEn label was transcribed from author ODS and is recorded in the CSV;
  % the file must exist and is separately checksummed in verification.
  assert(isfile(fullfile(cfg.info_root,'Rat08-Info','StructureMapping.ods')),'Missing author anatomy map');
 end
end
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));out=fullfile(cfg.result_root,'ripple_detection',[session '_' cfg.noise_mode '_' stamp]);assert(~isfolder(out));setenv('HC14_OUTPUT_DIR',out);ripple_detect_core(session,opts);
meta=struct('session',session,'noise_mode',cfg.noise_mode,'control_shank',[],'control_channel0',[],'control_structure','','candidate_mapping_source','', 'created_at',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss Z')),'matlab_version',version,'project_root',cfg.project_root,'data_root',cfg.data_root,'info_root',cfg.info_root,'buzcode_root',cfg.buzcode_root,'selector_root',cfg.selector_root);
if strcmp(cfg.noise_mode,'candidate'),meta.control_shank=hit.control_shank;meta.control_channel0=hit.channel0;meta.control_structure=char(hit.putative_structure);meta.candidate_mapping_source=char(hit.mapping_source);end
f=fopen(fullfile(out,'run_metadata.json'),'w');fwrite(f,jsonencode(meta,PrettyPrint=true));fclose(f);fprintf('OUTPUT_DIRECTORY=%s\n',out);
end
function idx=findSessionIndex(file,session)
lines=splitlines(string(fileread(file)));lines=lines(strlength(strtrim(lines))>0);idx=find(endsWith(strtrim(lines),session));assert(numel(idx)==1,'Session index missing or ambiguous');
end
