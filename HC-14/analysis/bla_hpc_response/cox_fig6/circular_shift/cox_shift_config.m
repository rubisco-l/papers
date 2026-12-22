function cfg = cox_shift_config()
% Use the original analysis settings and a separate circular-shift result batch.
cfg = config();
base = fullfile(cfg.root,'result','bla_hpc_response');
cfg.shift_reference = cfg.output;
cfg.output = getenv('HC14_COX_SHIFT_OUTPUT');
if isempty(cfg.output)
    cfg.output = fullfile(base,'cox_fig6_circular_shift_nine_20261211_01');
end
assert(~strcmp(cfg.output,cfg.shift_reference) && isfolder(fullfile(cfg.shift_reference,'events')));
cfg.methods = cfg.methods(1:4);
cfg.n_event_surrogates = cfg.circular_draws;
cfg.shift_min_s = 30;
cfg.seed = 20261212;
end
