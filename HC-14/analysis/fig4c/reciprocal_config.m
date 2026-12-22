function cfg=reciprocal_config()
% Paths, sessions and analysis parameters. Override paths by environment.
here=fileparts(mfilename('fullpath'));root=fileparts(fileparts(here));
cfg.root=root; cfg.data=getenv('HC14_DATA_ROOT'); cfg.archive=getenv('HC14_ARCHIVE'); cfg.output=getenv('HC14_OUTPUT_DIR');
cfg.events=getenv('HC14_EVENTS_ROOT');if isempty(cfg.events),cfg.events=fullfile(root,'result','ripple_detection','unified_nine_sessions_20261130_01');end
cfg.manifest=getenv('HC14_SESSION_MANIFEST');if isempty(cfg.manifest),cfg.manifest=fullfile(root,'analysis','ripple_detection','session_manifest.csv');end
cfg.extra_manifest=getenv('HC14_EXTRA_SESSION_MANIFEST');
cfg.extra_events=getenv('HC14_EXTRA_EVENTS_ROOT');
assert(isempty(cfg.extra_manifest)==isempty(cfg.extra_events),'Set both extension manifest and event root');
cfg.scope=getenv('HC14_RECIPROCAL_SCOPE');if isempty(cfg.scope),cfg.scope='nrem';end;assert(ismember(cfg.scope,{'nrem','rem','sleep','recording'}),'Scope must be nrem, rem, sleep or recording');
cfg.event_baseline='epoch';cfg.pvalue=.0005;cfg.buffer_s=.1;cfg.window_s=.5;cfg.bin_s=.01;
for k={'data','archive','output'},assert(~isempty(cfg.(k{1})),'Set HC14_%s',upper(k{1}));end
end
