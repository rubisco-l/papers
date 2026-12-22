function precompute_shift_maps()
% Fill time-frequency checkpoints as each dual-contact LFP becomes available.
% Run once alongside refresh_events. Exit before the main pass reaches step 3.
here = fileparts(mfilename('fullpath'));
addpath(here,fileparts(here));
cfg = cox_shift_config();
cache = fullfile(cfg.output,'_work');
assert(cfg.n_event_surrogates==10000 && isfile(fullfile(cfg.output,'verify_shift_events.csv')));
assert(~strcmp(cfg.output,cfg.shift_checkpoints) && ~strcmp(cfg.output,fullfile(cfg.shift_source,'circular_shift')));
addpath(cache,fullfile(cfg.here,'shared'));
folders = cellstr(fullfile(cfg.here,cfg.methods));
addpath(folders{:});
m = readtable(fullfile(cfg.output,'cohort.csv'),'TextType','string','Delimiter',',');
assert(height(m)==cfg.expected_sessions && exist('cox_average_windows_mex','file')==3);
diary(fullfile(cfg.output,'precompute_maps.log'));
finish = onCleanup(@() diary('off'));
stop = fullfile(cache,m.session(end-1)+".mat");
for j=1:height(m)-2
    session = m.session(j);
    timer = tic;
    while ~isfile(fullfile(cache,session+".mat"))
        if isfile(stop) || toc(timer)>900, return; end
        pause(2);
    end
    for step=3:4
        if isfile(stop), return; end
        fprintf('%s %s step %d\n',string(datetime('now')),session,step);
        cox_methods(step,cfg,m(j,:),false,true);
    end
end
end
