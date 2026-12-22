function run_rat11(session, forcedChannel, referenceRun)
% Run Rat11 with explicit hippocampal proxy contacts and noise disabled.
if nargin<1,error('Supply Rat11 session name');end
cfg=ripple_config();assert(startsWith(session,'Rat11-') && strcmp(cfg.noise_mode,'off'),'Rat11 requires HC14_NOISE_MODE=off');
stem=fullfile(cfg.data_root,'Rat11',session,session);ini=[stem '-02-presleep.ini'];txt=fileread(ini);
names=regexp(txt,'(?m)^TabNames=([^\r\n]+)','tokens','once');assert(~isempty(names));names=strtrim(split(string(names{1}),','));idx=find(strcmpi(names,'Hippo Left'));assert(isscalar(idx),'Hippo Left tab missing or ambiguous');
line=regexp(txt,sprintf('(?m)^ChanList%d=([^\\r\\n]+)',idx-1),'tokens','once');assert(~isempty(line));tab=str2double(split(string(line{1}),','));
x=xmlread([stem '.xml']);node=x.getElementsByTagName('anatomicalDescription').item(0);groups=node.getElementsByTagName('group');candidates=zeros(1,numel(cfg.rat11_hpc_shanks));
for i=1:numel(candidates)
 g=groups.item(cfg.rat11_hpc_shanks(i)-1);ch=g.getElementsByTagName('channel');assert(ch.getLength()>0);candidates(i)=str2double(char(ch.item(0).getTextContent));
end
assert(isequal(candidates,tab(1:numel(candidates))'),'XML first contacts do not match Hippo Left tab first row');
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));out=fullfile(cfg.result_root,'ripple_detection',[session '_off_' stamp]);setenv('HC14_OUTPUT_DIR',out);
opts=struct('noise_channel0',[],'noise_structure','','candidate_channel0',candidates);
if nargin>=2 && ~isempty(forcedChannel)
 assert(nargin>=3 && isfolder(referenceRun) && any(tab==forcedChannel),'Forced channel must be in Hippo Left tab and have reference');opts.forced_channel0=forcedChannel;opts.reference_run=referenceRun;
end
ripple_detect_core(session,opts);
meta=struct('session',session,'noise_mode','off','candidate_mapping_source',ini,'candidate_channel_rule','first contact of XML groups 17-20, cross-checked Hippo Left tab; proxy for missing Rat11 ShankChannels.mat','candidate_channel0',candidates,'created_at',char(datetime('now','Format','yyyy-MM-dd HH:mm:ss Z')),'matlab_version',version,'project_root',cfg.project_root,'data_root',cfg.data_root,'info_root',cfg.info_root,'buzcode_root',cfg.buzcode_root,'selector_root',cfg.selector_root);
if isfield(opts,'forced_channel0'),meta.forced_channel0=forcedChannel;meta.reference_run=referenceRun;end
f=fopen(fullfile(out,'run_metadata.json'),'w');assert(f>=0);fwrite(f,jsonencode(meta,PrettyPrint=true));fclose(f);fprintf('OUTPUT_DIRECTORY=%s\n',out);
end
