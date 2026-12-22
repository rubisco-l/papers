function cfg = config_bla_hpc_response(allowExistingOutput)
% Resolve project paths and analysis parameters. Environment overrides inputs and sessions.
if nargin == 0
    allowExistingOutput = false;
end
cfg.root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cfg.data = getenv('HC14_DATA_ROOT');
cfg.archive = getenv('HC14_ARCHIVE');
cfg.events = getenv('HC14_EVENTS_ROOT');
cfg.output = getenv('HC14_OUTPUT_DIR');
cfg.manifest = getenv('HC14_SESSION_MANIFEST');
cfg.sessions = strtrim(split(string(getenv('HC14_SESSIONS')), ','));
if isempty(cfg.events)
    cfg.events = fullfile(cfg.root, 'result', 'ripple_detection', ...
        'nrem_selection_detection_nine_20261203_01');
end
if isempty(cfg.manifest)
    cfg.manifest = fullfile(cfg.root, 'analysis', 'ripple_detection', 'session_manifest.csv');
end
assert(isfolder(cfg.data) && isfolder(cfg.archive) && isfolder(cfg.events), ...
    'Set the HC14 data paths and check the event directory.');
assert(strlength(string(cfg.output)) > 0 && (allowExistingOutput || ~isfolder(cfg.output)), ...
    'Set HC14_OUTPUT_DIR to a new directory.');
cfg.group_names = ["isolated", "bla_leads", "hpc_leads"];
cfg.bin_s = .010;
cfg.window_s = .500;
cfg.coincidence_s = .050;
cfg.pseudo_bla_guard_s = .100;
cfg.pseudo_stride_s = .008;
cfg.match_min_offset_s = 1.5;
cfg.match_max_offset_s = 60;
cfg.match_time_scale_s = 30;
cfg.pre_s = [-.50 -.25];
cfg.pre_bins = 10;
cfg.match_pre_weight = .30;
cfg.low_tf_window_s = .250;
cfg.high_tf_window_s = .064;
cfg.seed = 20261208;
end
