function contact_check(cfg,m,out)
% Describe local HPC ripple-locked polarity without changing any phase signs.
% A central voltage relative to flanks is a recording diagnostic, not a layer label.
source = readtable(fullfile(cfg.reference,'lfp_inputs.csv'),'TextType','string');
T = table();
for s=m.session'
    load(fullfile(cfg.cache,s+".mat"),'c');
    h = c.anchors{2};
    take = h.accepted;
    trial = h.trial(take);
    pos = c.pos(trial)+h.clock_sample(take)-c.first(trial);
    assert(c.fs==1000 && ~isempty(pos));
    trace = mean(double(c.lfp(pos+(-100:100))),1);
    delta = mean(trace(91:111))-mean(trace([1:51 151:201]));
    channel0 = source.hpc_channel0(source.session==s);
    n = numel(pos);
    T = [T;table(s,channel0,n,delta,'VariableNames', ...
        {'session','hpc_channel0','hpc_events','center_minus_flanks_adc'})];
end
writetable(T,fullfile(out,'contact_polarity.csv'));
end
