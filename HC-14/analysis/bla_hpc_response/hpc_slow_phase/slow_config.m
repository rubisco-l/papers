function [cfg,m] = slow_config()
% Resolve Cox inputs and the single circular-shift analysis configuration.
here = fileparts(mfilename('fullpath'));
base = fullfile(fileparts(here),'cox_fig6');
addpath(fullfile(base,'bla_groups'),fullfile(base,'circular_shift'));
[cfg,m] = group_config();
cfg.here = here;
cfg.cox = base;
cfg.control = fullfile(cfg.reference,'circular_shift');
cfg.guard_s = 3;
cfg.reflect_s = 6;
cfg.phase_bands = [.5 1.5;1.5 4;4 8;2 8];
cfg.labels = ["0.5-1.5","1.5-4","4-8","2-8"];
cfg.groups = ["all","isolated"];
cfg.seed = 20261219;
cfg.nshift = cfg.circular_draws;
cfg.min_shift_s = 30;
cfg.edges = 0:20:360;
cfg.order = 3;
cfg.alpha = .05;
cfg.results = fullfile(cfg.output,'sessions');
cfg.roi = [2 8];
cfg = rmfield(cfg,{'draws','min_trials','bands','n_event_surrogates'});
assert(height(m)==cfg.expected_sessions && isfolder(cfg.control));
addpath(cfg.cache);
end
