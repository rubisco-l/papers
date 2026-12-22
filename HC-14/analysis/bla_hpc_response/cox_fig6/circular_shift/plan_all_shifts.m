function plan_all_shifts()
% Build all event clocks without reading LFP. Verify before signal processing.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here),here);
ref = config();
src = ref.shift_source;
out = ref.output;
assert(~isempty(getenv('HC14_COX_OUTPUT')) && ~strcmp(src,out));
assert(~isempty(getenv('HC14_COX_SHIFT_OUTPUT')) && strcmp(getenv('HC14_COX_SHIFT_OUTPUT'),fullfile(out,'circular_shift')));
if ~isfolder(out), mkdir(out); end
for item=["cohort.csv","screening.csv","events","lfp_inputs.csv"]
    dst = fullfile(out,item);
    if ~isfile(dst) && ~isfolder(dst), copyfile(fullfile(src,item),dst); end
end
cfg = cox_shift_config();
m = readtable(fullfile(src,'cohort.csv'),'TextType','string','Delimiter',',');
assert(height(m)==cfg.expected_sessions && numel(unique(m.session))==height(m));
if ~isfolder(cfg.output), mkdir(cfg.output); end
diary(fullfile(cfg.output,'planning.log'));
finish = onCleanup(@() diary('off'));
for j=1:height(m)
    s.name = m.session(j);
    folder = fullfile(out,'events',s.name);
    dst = fullfile(cfg.output,'events',s.name);
    if ~isfolder(dst), mkdir(dst); end
    file = fullfile(dst,'surrogate_samples.mat');
    if isfile(file)
        tmp = load(file,'plans');
        assert(all(cellfun(@(x) size(x.surrogate,2)==cfg.n_event_surrogates,tmp.plans)));
        clear tmp
        continue
    end
    grid = readtable(fullfile(folder,'trial_grid.csv'));
    c = struct('first',grid.clock_first,'pos',grid.compressed_first, ...
        'count',grid.samples,'fs',cfg.analysis_fs);
    s.params = jsondecode(fileread(fullfile(m.event_root(j),s.name,'BLA_parameters.json')));
    prev = load(fullfile(src,'circular_shift','events',s.name,'surrogate_samples.mat'),'plans');
    plans = cell(1,2);
    for r=1:2
        seed = cfg.seed+10*j+r;
        [plans{r},~] = cox_circular_plan(c,s,r,cfg,seed);
        assert(isequal(plans{r}.actual,prev.plans{r}.actual));
        assert(isequal(plans{r}.trial_epoch,prev.plans{r}.trial_epoch));
        assert(plans{r}.seed==prev.plans{r}.seed);
        copyfile(fullfile(folder,cfg.regions(r)+"_anchors.csv"),dst);
    end
    copyfile(fullfile(folder,'trial_grid.csv'),dst);
    save(file+".partial",'plans','-v7','-nocompression');
    movefile(file+".partial",file);
    fprintf('PASS %s %d/%d both directions, %d shifts per epoch\n', ...
        s.name,j,height(m),cfg.n_event_surrogates);
    clear plans prev
end
clear finish
diary(fullfile(cfg.output,'verification.log'));
finish = onCleanup(@() diary('off'));
verify_cox_circular_shift;
end
