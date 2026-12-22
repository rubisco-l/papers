function cfg = config_bla_hpc_followup(varargin)
% Extend the existing BLA-HPC paths with settings for the three follow-up methods.
cfg = config_bla_hpc_response(varargin{:});
cfg.matched = getenv('HC14_MATCHED_ROOT');
if isempty(cfg.matched)
    cfg.matched = fullfile(cfg.root,'result','bla_hpc_response','matched_nine_20261208_03');
end
cfg.spectrum = getenv('HC14_BLA_SPECTRUM');
if isempty(cfg.spectrum)
    cfg.spectrum = fullfile(cfg.root,'result','ripple_detection', ...
        'buz_nrem_selection_characteristics_20261203_01','event_metrics.csv');
end
cfg.response_s = .05;
cfg.glm_bin_s = .020;
cfg.glm_block_s = 120;
cfg.glm_folds = 5;
cfg.glm_history_s = [0 .06 .5];
cfg.glm_association_s = [-.20 -.10 -.05 -.01 .01 .05 .10 .20];
cfg.glm_forecast_s = [0 .05 .10 .20];
cfg.glm_ridge = 1;
cfg.feature_min_events = 30;
assert(isfolder(cfg.matched) && isfile(cfg.spectrum), 'Missing matched run or spectra');
end
