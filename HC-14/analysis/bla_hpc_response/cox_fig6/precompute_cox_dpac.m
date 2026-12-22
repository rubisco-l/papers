function precompute_cox_dpac()
% Optionally fill dPAC checkpoints as LFPs become available during run_cox_all.
cfg = config();
assert(~isempty(getenv('HC14_COX_OUTPUT')) && ~strcmp(cfg.output,cfg.reference));
assert(~strcmp(cfg.output,cfg.batch_reference));
addpath(fullfile(cfg.here,'shared'),fullfile(cfg.here,cfg.methods(5)));
m = readtable(fullfile(cfg.output,'cohort.csv'),'TextType','string','Delimiter',',');
prev = jsondecode(fileread(fullfile(cfg.batch_reference,'provenance.json')));
cfg.reuse = string(prev.config.sessions);
diary(fullfile(cfg.output,'dpac.log'));
finish = onCleanup(@() diary('off'));
cox_methods(5,cfg,m,true);
end
