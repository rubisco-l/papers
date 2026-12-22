function [cfg,m] = group_config()
% Resolve Cox inputs, prepared output and the prespecified BLA group estimands.
here = fileparts(mfilename('fullpath'));
base = fileparts(here);
addpath(base,fullfile(base,'shared'),fullfile(fileparts(base),'shared'));
cfg = config();
addpath(fullfile(cfg.root,'analysis','ripple_detection'));
cfg.reference = cfg.output;
cfg.output = getenv('HC14_GROUP_OUTPUT');
assert(~isempty(cfg.output) && ~strcmp(cfg.output,cfg.reference));
cfg.cache = fullfile(cfg.output,'_work');
cfg.manifest = fullfile(cfg.reference,'cohort.csv');
m = sortrows(readtable(cfg.manifest,'TextType','string','Delimiter',','),'session');
assert(height(m)==numel(unique(m.session)) && all(m.included));
cfg.groups = ["isolated","BLA_first","HPC_first"];
cfg.gate_ms = 50;
cfg.roi_ms = 100;
cfg.bands = [2 8;100 200];
cfg.seed = 20261212;
cfg.draws = 200;
cfg.min_trials = 10;
cfg.sessions = m.session;
end
