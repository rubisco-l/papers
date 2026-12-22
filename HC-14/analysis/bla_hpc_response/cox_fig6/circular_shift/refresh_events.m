function refresh_events()
% Resume the verified event-shift plans with raw signals and unchanged main estimates.
% This entry point expects the completed plan_all_shifts and plan_slow_shifts stages.
here = fileparts(mfilename('fullpath'));
addpath(here,fileparts(here),fullfile(fileparts(fileparts(here)),'hpc_slow_phase'));
[cfg,m] = slow_config();
main = config();
assert(~strcmp(main.output,main.shift_source) && strcmp(cfg.reference,main.output));
assert(strcmp(cfg.control,getenv('HC14_COX_SHIFT_OUTPUT')));
assert(isfile(fullfile(cfg.output,'planned_counts.csv')));
v = readtable(fullfile(cfg.control,'verify_shift_events.csv'),'TextType','string');
assert(height(v)==2*height(m) && all(v.repetitions==cfg.nshift));
assert(isequal(unique(v.session),m.session));
old = main.shift_source;
lfp = readtable(fullfile(old,'lfp_inputs.csv'),'TextType','string','DatetimeType','text');
assert(isequal(sort(lfp.session),m.session));
for j=1:height(lfp)
    signal = fullfile(cfg.data,lfp.rat(j),lfp.session(j),lfp.session(j)+".lfp");
    info = dir(signal);
    assert(isscalar(info) && info.bytes==lfp.bytes(j) && strcmp(info.date,lfp.modified(j)), ...
        'Input unavailable or changed: %s',signal);
end
% Copy only components unaffected by event shifts. Never copy old circular statistics.
for name=[main.methods "by_session.csv" "by_rat.csv" "provenance.json" "provenance_sha256.csv"]
    dest = fullfile(main.output,name);
    if ~isfile(dest) && ~isfolder(dest), copyfile(fullfile(old,name),dest); end
end
run_cox_all("shift");
summarize_cox_all();
prepare_groups();
run_slow();
slow_stats();
end
