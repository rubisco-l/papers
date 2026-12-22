function run_cox_fig6(steps,cfg)
% Run in Fig. 6 order and checkpoint each direction before advancing a method.
if nargin==0, steps=1:5; end
assert(all(ismember(steps,1:5)) && issorted(steps));
if nargin<2, cfg = config(); end
assert(all(steps<=numel(cfg.methods)));
assert(isfolder(cfg.data),'Source analysis/hc14_paths.env from the repository root.');
ripple = fullfile(cfg.root,'analysis','ripple_detection');
methodPaths = cellstr(fullfile(cfg.here,cfg.methods));
addpath(fullfile(cfg.here,'shared'),ripple,methodPaths{:});
m = readtable(cfg.manifest,'TextType','string','Delimiter',',');
if any(strlength(cfg.sessions)>0)
    assert(all(ismember(cfg.sessions,m.session)),'Unknown session selection.');
    m = m(ismember(m.session,cfg.sessions),:);
end
cfg.sessions = m.session';
assert(height(m)>0 && height(m)==numel(unique(m.session)));
out = cfg.output;
cache = fullfile(out,'_work');
if ~isfolder(cache), mkdir(cache); end
diary(fullfile(out,'run.log'));
closeLog = onCleanup(@() diary('off'));
inputs = {cfg.manifest};
lfps = table();
for j=1:height(m)
    if ismember('event_root',m.Properties.VariableNames)
        cfg.events = char(m.event_root(j));
    end
    [s,paths,info] = cox_input(m(j,:),cfg);
    lfps = [lfps;info];
    inputs = [inputs;paths];
    mfile = fullfile(cache,s.name+".mat");
    if isfield(cfg,'shift_reference')
        ref = fullfile(cfg.shift_reference,'events',s.name);
        inputs = [inputs;cellstr(fullfile(ref,["trial_grid.csv";cfg.regions'+"_anchors.csv"]))];
    end
    if ~isfile(mfile)
        fprintf('%s preparing dual-region NREM: %.1f min\n',s.name,sum(diff(s.clean,1,2))/60);
        if isfield(cfg,'reuse') && ismember(s.name,cfg.reuse)
            continue
        elseif isfield(cfg,'shared_cache') && isfile(fullfile(cfg.shared_cache,s.name+".mat"))
            ready = fullfile(cfg.shared_cache,s.name+".mat");
            source = load(ready,'c');
            c = source.c;
        else
            c = cox_prepare(s,cfg);
        end
        plans = cell(1,2);
        sharedDir = fullfile(out,'events',s.name);
        if ~isfolder(sharedDir), mkdir(sharedDir); end
        prepared = fullfile(sharedDir,'surrogate_samples.mat');
        if isfield(cfg,'shift_reference') && isfile(prepared)
            stored = load(prepared,'plans');
            plans = stored.plans;
            for r=1:2
                assert(size(plans{r}.surrogate,2)==cfg.n_event_surrogates);
                assert(plans{r}.seed==cfg.seed+10*j+r);
                a = readtable(fullfile(sharedDir,cfg.regions(r)+"_anchors.csv"));
                assert(isequaln(round(a.envelope_peak_s*s.fs),round(c.anchors{r}.envelope_peak_s*s.fs)));
                assert(isequal(a.trial,c.anchors{r}.trial));
            end
            grid = readtable(fullfile(sharedDir,'trial_grid.csv'));
            assert(isequal([c.first c.pos c.count],grid{:,:}));
            clear stored
        else
            for r=1:2
                seed = cfg.seed+10*j+r;
                if isfield(cfg,'shift_reference')
                    [plans{r},events] = cox_circular_plan(c,s,r,cfg,seed);
                else
                    [plans{r},events] = cox_event_plan(c,r,cfg,seed);
                end
                writetable(events,fullfile(sharedDir,cfg.regions(r)+"_anchors.csv"));
                fprintf('  %s accepted %d/%d, candidate null %.2f min\n',cfg.regions(r), ...
                    numel(plans{r}.actual),height(events),plans{r}.pool_n/c.fs/60);
            end
            trialGrid = table(c.first,c.pos,c.count,'VariableNames',{'clock_first','compressed_first','samples'});
            writetable(trialGrid,fullfile(sharedDir,'trial_grid.csv'));
            save(fullfile(sharedDir,'surrogate_samples.mat'),'plans','-v7');
        end
        partial = mfile+".partial";
        save(partial,'c','plans','-v7.3','-nocompression');
        movefile(partial,mfile);
    end
end
writetable(lfps,fullfile(out,'lfp_inputs.csv'));
files = dir(fullfile(cfg.here,'**','*.m'));
if isfield(cfg,'shift_reference') || isfield(cfg,'reuse')
    files = [files;dir(fullfile(cfg.here,'circular_shift','*.cpp'))];
    native = which('cox_average_windows_mex');
    if ~isempty(native)
        fprintf('Optional native averaging kernel: %s\n',native);
    end
end
paths = fullfile({files.folder}',{files.name}');
paths = [paths;{fullfile(ripple,'merge_intervals_matlab.m'); ...
    fullfile(ripple,'analysis_provenance.m')}];
if isfield(cfg,'reuse')
    cfg.events = cfg.detections;
    inputs = [inputs;{cfg.sleep_status};cellstr(cfg.manifests);{fullfile(cfg.previous,'provenance.json'); ...
        fullfile(cfg.previous,'provenance_sha256.csv');fullfile(cfg.previous,'by_session.csv')}];
end
analysis_provenance(out,cfg,inputs,paths, ...
    'LFP paths and file sizes recorded separately. Source DOI 10.1093/texcom/tgaa051.');
cox_methods(steps,cfg,m,false);
if all(isfile(fullfile(out,cfg.methods,'by_session.csv')))
    allRows = table();
    for i=1:numel(cfg.methods)
        t = readtable(fullfile(out,cfg.methods(i),'by_session.csv'),'TextType','string');
        allRows = [allRows;t];
    end
    cox_write_summary(allRows,out);
end
end
