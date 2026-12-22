function observed_profiles()
% Export real-event traces and phase profiles only, without any surrogate values.
[cfg,m] = slow_config();
old = fullfile(fileparts(cfg.reference),'hpc_slow_phase_20261219_01');
rat = unique(m.rat);
coverage = readtable(fullfile(old,'coverage.csv'),'TextType','string');
planned = readtable(fullfile(cfg.output,'planned_counts.csv'),'TextType','string');
assert(isequal(coverage.session,planned.session,m.session));
assert(isequal(coverage{:,4:7},planned{:,["all_tf","isolated_tf","all_phase","isolated_phase"]}));
assert(all(planned.draws==cfg.nshift));
input = {};
for j=1:height(m)
    name = m.session(j);
    src = fullfile(old,'sessions',name+".mat");
    input{end+1,1} = char(src);
    load(src,'D');
    for g=1:2
        count = numel(D.ids{g});
        h = squeeze(D.hist(g,:,:));
        e = squeeze(D.exposure(g,:,:));
        assert(all(sum(h,2)==count));
        rate(j,g,:,:) = h./count./e;
    end
    for k=[1 3 4]
        src = fullfile(cfg.shift_source,cfg.methods(k),name+"_BLA_to_HPC.mat");
        input{end+1,1} = char(src);
        a = load(src,'d');
        if k==1
            t = a.d.axis*1000;
            erp(j,:) = a.d.real;
        else
            ms = a.d.axis*1000;
            use = a.d.frequency_hz>=2 & a.d.frequency_hz<=8;
            traces(j,k-2,:) = mean(a.d.real(use,:),1);
            assert(abs(mean(traces(j,k-2,abs(ms)<=100))-D.tf(1,k-2,1))<1e-6);
        end
    end
end
for j=1:numel(rat)
    keep = m.rat==rat(j);
    waves(j,:) = mean(erp(keep,:),1);
    roi(j,:,:) = mean(traces(keep,:,:),1);
    curves(j,:,:,:) = mean(rate(keep,:,:,:),1);
end
deg = cfg.edges(1:end-1)+diff(cfg.edges)/2;
save(fullfile(cfg.output,'observed.mat'),'t','ms','deg','waves','roi','curves','-v7');
code = {which('observed_profiles');which('slow_config');which('config'); ...
    which('slow_plan');which('plan_slow_shifts');which('cox_circular_plan');which('plan_all_shifts')};
input = [input;{fullfile(cfg.output,'planned_counts.csv');cfg.manifest}];
analysis_provenance(cfg.output,cfg,input,code,'Observed values only, no null statistics.','observed');
fprintf('PASS %d sessions, %d phase and %d isolated phase events.\n',height(m), ...
    sum(planned.all_phase),sum(planned.isolated_phase));
end
