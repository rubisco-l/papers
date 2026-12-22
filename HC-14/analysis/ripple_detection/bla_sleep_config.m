function cfg=bla_sleep_config()
% Configuration for exploratory regional high-frequency event summaries.
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));
cfg=struct('root',root,'data',getenv('HC14_DATA_ROOT'),'info',getenv('HC14_INFO_ROOT'),'buz',getenv('HC14_BUZCODE_ROOT'),'output',getenv('HC14_OUTPUT_DIR'));
cfg.baseline_mode=getenv('HC14_BLA_BASELINE');if isempty(cfg.baseline_mode),cfg.baseline_mode='epoch';end;assert(ismember(cfg.baseline_mode,{'epoch','sleep'}),'Invalid HC14_BLA_BASELINE');
cfg.passband=[100 200]; band=getenv('HC14_BLA_PASSBAND');if ~isempty(band),cfg.passband=sscanf(band,'%f,%f')';assert(numel(cfg.passband)==2 && cfg.passband(1)>0 && cfg.passband(2)>cfg.passband(1) && cfg.passband(2)<625,'Invalid HC14_BLA_PASSBAND');end
cfg.sessions={'Rat08-20130708','Rat08-20130709','Rat08-20130710','Rat10-20140619','Rat10-20140620','Rat10-20140622'};
cfg.hpc_batch=fullfile(root,'result','fig4c_clean_baseline_five_sessions_20261118_02');
cfg.hpc_first=fullfile(root,'result','ripple_detection','Rat08-20130708_off_20261119_084052_527');
cfg.states=fullfile(root,'result','fig2c_resumed_20261118_101058','sessions');
for f={'data','info','buz','output'},assert(~isempty(cfg.(f{1})),['Missing ' f{1}]);end
end
