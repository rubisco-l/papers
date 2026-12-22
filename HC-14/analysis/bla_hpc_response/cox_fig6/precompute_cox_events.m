function precompute_cox_events()
% Fill early event checkpoints while the main process reads later sessions.
% Requires the dPAC wavelet worker and both joint runners. No summary writes.
cfg = config();
control = cox_shift_config();
assert(~isempty(getenv('HC14_COX_OUTPUT')) && ~isempty(getenv('HC14_COX_SHIFT_OUTPUT')));
assert(~strcmp(cfg.output,cfg.batch_reference) && ~strcmp(cfg.output,cfg.reference));
assert(~strcmp(control.output,control.shift_checkpoints) && ...
    ~strcmp(control.output,fullfile(cfg.batch_reference,'circular_shift')));
cache = fullfile(cfg.output,'_work');
addpath(cache,fullfile(cfg.here,'shared'));
folders = cellstr(fullfile(cfg.here,cfg.methods));
addpath(folders{:});
m = readtable(fullfile(cfg.output,'cohort.csv'),'TextType','string','Delimiter',',');
assert(height(m)==cfg.expected_sessions);
prior = jsondecode(fileread(fullfile(cfg.batch_reference,'provenance.json')));
cfg.reuse = string(prior.config.sessions);
control.reuse = cfg.reuse;
control.shared_cache = cache;
diary(fullfile(cfg.output,'precompute_events.log'));
finish = onCleanup(@() diary('off'));
% Leave the last two recordings and the full-cohort checks to run_cox_all.
stop = fullfile(cache,m.session(end-1)+".mat");
for j=numel(cfg.reuse)+1:height(m)-2
    s = m.session(j);
    needed = [fullfile(cache,s+"_morlet_"+cfg.regions+".bin"), ...
              fullfile(control.output,'_work',s+".mat")];
    timer = tic;
    while ~all(isfile(needed))
        if isfile(stop) || toc(timer)>600, return; end
        pause(3);
    end
    for useShift=[false true]
        if isfile(stop), return; end
        batch = cfg;
        if useShift, batch = control; end
        cox_methods(1:4,batch,m(j,:),false,true);
    end
end
end
