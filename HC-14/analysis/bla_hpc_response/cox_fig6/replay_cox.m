function replay_cox()
% Replay both directions of the shortest reference NREM session from raw contacts.
cfg = config();
addpath(fullfile(cfg.here,'shared'),fullfile(cfg.here,'circular_shift'), ...
    fullfile(cfg.root,'analysis','ripple_detection'));
folders = cellstr(fullfile(cfg.here,cfg.methods));
addpath(folders{:});
cache = fullfile(cfg.output,'_work');
assert(isfile(fullfile(cfg.output,'cohort.csv')));
addpath(cache);
cache = fullfile(cache,'replay');
if ~isfolder(cache), mkdir(cache); end
m = readtable(cfg.manifest,'TextType','string','Delimiter',',');
summary = readtable(fullfile(cfg.reference,'by_session.csv'),'TextType','string');
[~,idx] = min(summary.clean_min);
j = find(m.session==summary.session(idx));
assert(isscalar(j));
s = cox_input(m(j,:),cfg);
diary(fullfile(cfg.output,'replay.log'));
finish = onCleanup(@() diary('off'));
fprintf('Raw LFP replay %s, %.2f clean min\n',s.name,summary.clean_min(idx));
c = cox_prepare(s,cfg);
ref = cfg;
for model=["random","shift"]
    if model=="shift"
        cfg = cox_shift_config();
        cfg.shift_reference = ref.reference;
        cfg.output = ref.shift_checkpoints;
        % Replay the historical reference at its own original draw count.
        prior = jsondecode(fileread(fullfile(cfg.output,'provenance.json')));
        cfg.n_event_surrogates = prior.config.n_event_surrogates;
    else
        cfg.output = ref.reference;
    end
    saved = load(fullfile(cfg.output,'events',s.name,'surrogate_samples.mat'),'plans');
    for r=1:2
        seed = cfg.seed+10*j+r;
        if model=="random"
            plan = cox_event_plan(c,r,cfg,seed);
        else
            plan = cox_circular_plan(c,s,r,cfg,seed);
        end
        assert(isequal(plan.actual,saved.plans{r}.actual) && ...
            isequal(plan.surrogate,saved.plans{r}.surrogate));
        plan.use_native = true;
        target = 3-r;
        name = s.name+"_"+cfg.regions(r)+"_to_"+cfg.regions(target)+".mat";
        w = cox_wavelets(cache,s.name,c,target,cfg);
        for k=1:numel(cfg.methods)
            fields = "z";
            switch k
                case 1
                    d = cox_erp(c,plan,target,cfg);
                    erp = d;
                    fields = ["z","traces","ci"];
                case 2
                    d = cox_erp_spectrum(erp,cfg);
                    fields = ["z","real","null_mean"];
                case 3
                    d = cox_wavelet_power(w,c,plan,cfg);
                case 4
                    d = cox_itpc(w,c,plan,cfg);
                case 5
                    source = cox_wavelets(cache,s.name,c,r,cfg);
                    d = cox_dpac(source,w,c,cfg,seed);
                    fields = ["mean_z","t","p","null_max_mass","reps_z"];
            end
            old = load(fullfile(cfg.output,cfg.methods(k),name),'d');
            for field=fields
                u = double(d.(field)); v = double(old.d.(field));
                assert(isequal(size(u),size(v)) && isequal(isnan(u),isnan(v)));
                err = max(abs(u-v),[],'all','omitnan');
                fprintf('%s %s %s %s max abs difference %.6g\n',model,name,cfg.methods(k),field,err);
                assert(err<1e-6*max(1,max(abs(v),[],'all','omitnan')));
            end
        end
    end
end
fprintf('PASS both directions, exact trigger and null anchors, all methods.\n');
end
