function cfg=unified_config()
% Session-specific anatomy and state files are explicit in an editable manifest.
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));
cfg=struct('root',root,'data',getenv('HC14_DATA_ROOT'),'info',getenv('HC14_INFO_ROOT'),'buz',getenv('HC14_BUZCODE_ROOT'),'selector',getenv('HC14_SELECTOR_ROOT'),'output',getenv('HC14_OUTPUT_DIR'));
cfg.manifest=getenv('HC14_SESSION_MANIFEST');if isempty(cfg.manifest),cfg.manifest=fullfile(here,'session_manifest.csv');end
opts=detectImportOptions(cfg.manifest,'Delimiter',',');opts.DataLines=[2 Inf];opts=setvartype(opts,opts.VariableNames,'string');m=readtable(cfg.manifest,opts);required={'session','rat','hpc_shanks','bla_shanks','states_file','mapping_note'};assert(all(ismember(required,m.Properties.VariableNames)),'Invalid manifest columns');assert(height(m)>0&&numel(unique(m.session))==height(m),'Empty or duplicate sessions in manifest');
requested=getenv('HC14_SESSIONS');if ~isempty(requested),names=strtrim(split(string(requested),','));assert(all(strlength(names)>0)&&numel(unique(names))==numel(names)&&all(ismember(names,m.session)),'Invalid or missing manifest sessions');[~,idx]=ismember(names,m.session);m=m(idx,:);end
cfg.sessions=cellstr(m.session(:))';cfg.records=table2struct(m);cfg.state_files=cell(1,height(m));override=getenv('HC14_STATES_ROOT');
for i=1:height(m)
 assert(~isempty(regexp(char(m.session(i)),'^[A-Za-z0-9][A-Za-z0-9_-]*$','once'))&&~isempty(regexp(char(m.rat(i)),'^[A-Za-z0-9][A-Za-z0-9_-]*$','once')),'Invalid session or rat path component');
 if ~isempty(override),p=fullfile(override,char(m.session(i)),'states_1s.csv');else,p=char(m.states_file(i));if ~startsWith(p,filesep),p=fullfile(root,p);end,end;cfg.state_files{i}=p;
end
cfg.detector=lower(getenv('HC14_DETECTOR'));if isempty(cfg.detector),cfg.detector='buzcode';end;assert(ismember(cfg.detector,{'buzcode','fmatoolbox'}),'HC14_DETECTOR must be buzcode or fmatoolbox');cfg.fma=getenv('HC14_FMAT_ROOT');if strcmp(cfg.detector,'fmatoolbox'),assert(isfolder(cfg.fma),'Set HC14_FMAT_ROOT');end
cfg.selection_dir=getenv('HC14_SELECTION_DIR');if ~isempty(cfg.selection_dir),assert(isfolder(cfg.selection_dir),'Missing selection directory');end
cfg.selection_band_hz=[140 180];cfg.bands=struct('HPC',[100 200],'BLA',[100 300]);cfg.baselines={'epoch'};cfg.thresholds=[1 4];cfg.merge_ms=30;cfg.durations_ms=[20 130];cfg.jump_adc=1000;cfg.padding_s=1;
baselines=getenv('HC14_BASELINES');if ~isempty(baselines),requested=strtrim(split(string(baselines),','));assert(all(ismember(requested,["epoch","sleep"]))&&numel(unique(requested))==numel(requested),'HC14_BASELINES must contain epoch and/or sleep');cfg.baselines=cellstr(requested(:))';end
for f={'data','buz','selector','output'},assert(~isempty(cfg.(f{1})),['Missing ' f{1}]);end
end
