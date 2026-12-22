function run_cox_all(mode)
% Build a joint cohort and run the main and/or circular null into fresh output.
if nargin==0, mode="both"; end
mode = string(mode);
assert(ismember(mode,["main","shift","both"]));
cfg = config();
addpath(fullfile(cfg.here,'circular_shift'),fullfile(cfg.root,'analysis','ripple_detection'));
assert(~isempty(getenv('HC14_COX_OUTPUT')) && ~strcmp(cfg.output,cfg.reference));
assert(~strcmp(cfg.output,cfg.shift_source) && ~strcmp(cfg.output,cfg.batch_reference),'Keep the reference batch read-only.');
if ~isfolder(cfg.output), mkdir(cfg.output); end
cache = fullfile(cfg.output,'_work');
if isfolder(cache), addpath(cache); end
assert(~any(strlength(cfg.sessions)>0),'Run the full cohort without HC14_SESSIONS.');
if mode=="main" || mode=="both"
    cfg.previous = cfg.batch_reference;
    cfg = prepare_batch(cfg);
    run_cox_fig6(1:5,cfg);
    export_cox_clusters(cfg);
    diary(fullfile(cfg.output,'verification.log'));
    finish = onCleanup(@() diary('off'));
    verify_cox_fig6;
    clear finish
end
if mode=="shift" || mode=="both"
    cfg = cox_shift_config();
    assert(~isempty(getenv('HC14_COX_SHIFT_OUTPUT')) && ~strcmp(cfg.output,cfg.shift_checkpoints));
    assert(~ismember(string(cfg.output),fullfile(string({cfg.batch_reference,cfg.shift_source}),'circular_shift')));
    % The archived shifts have a different draw count. Never import them.
    cfg.manifest = fullfile(cfg.shift_reference,'cohort.csv');
    assert(isfile(cfg.manifest));
    if ~isfolder(cfg.output), mkdir(cfg.output); end
    copyfile(cfg.manifest,cfg.output);
    copyfile(fullfile(cfg.shift_reference,'screening.csv'),cfg.output);
    if isfolder(cache), cfg.shared_cache = cache; end
    shiftWork = fullfile(cfg.output,'_work');
    if isfolder(shiftWork), addpath(shiftWork); end
    run_cox_fig6(1:4,cfg);
    diary(fullfile(cfg.output,'verification.log'));
    finish = onCleanup(@() diary('off'));
    verify_cox_circular_shift;
    start = tic;
    while ~isfile(fullfile(cfg.shift_reference,'by_session.csv'))
        assert(toc(start)<1200,'Run the main batch first.');
        pause(5);
    end
    compare_cox_circular_shift;
end
end

function cfg = prepare_batch(cfg)
% Validate matching source parameters and inputs before copying complete results.
out = cfg.output;
if ~isfolder(out), mkdir(out); end
m = table();
for j=1:numel(cfg.manifests)
    % Keep semicolon-delimited shank lists as text even when one row has a single shank.
    opts = detectImportOptions(cfg.manifests(j),'TextType','string','Delimiter',',');
    opts.DataLines = [2 Inf];
    opts = setvartype(opts,opts.VariableNames,'string');
    a = readtable(cfg.manifests(j),opts);
    assert(~any(ismissing(a.bla_shanks)) && ~any(ismissing(a.hpc_shanks)));
    a.event_root = repmat(cfg.detections(j),height(a),1);
    m = [m;a];
end
assert(numel(unique(m.session))==height(m));
m.included = m.bla_shanks~="unavailable";
m = cox_sleep_qc(m,cfg);
writetable(sortrows(m,'session'),fullfile(out,'screening.csv'));
m = m(m.included,:);
assert(height(m)==cfg.expected_sessions,'Unexpected eligible cohort size.');
cfg.manifest = fullfile(out,'cohort.csv');
writetable(m,cfg.manifest);
prev = jsondecode(fileread(fullfile(cfg.previous,'provenance.json')));
cfg.reuse = string(prev.config.sessions);
assert(isequal(m.session(1:numel(cfg.reuse)),cfg.reuse));
for key=string(fieldnames(prev.config))'
    if ismember(key,["output","manifest","shift_reference","sessions"]), continue; end
    if ismember(key,["previous","reuse","shared_cache"]), continue; end
    x = cfg.(key); y = prev.config.(key);
    % The original source lists must be an unchanged prefix of the extended cohort.
    if ismember(key,["events","manifests","detections"])
        if key=="events", x = cfg.detections; end
        x = x(1:numel(y));
    end
    if isnumeric(x)
        assert(isequal(size(x(:)),size(y(:))) && all(abs(x(:)-y(:))<1e-10),key);
    else
        assert(isequal(string(x(:)),string(y(:))),key);
    end
end
h = readtable(fullfile(cfg.previous,'provenance_sha256.csv'),'TextType','string');
inputs = ~endsWith(h.path,[".m",".cpp"]);
for j=find(inputs)'
    assert(strcmp(file_sha256(h.path(j)),h.sha256(j)),'Changed input %s',h.path(j));
end
lfp = readtable(fullfile(cfg.previous,'lfp_inputs.csv'),'TextType','string','DatetimeType','text');
for j=1:height(lfp)
    info = dir(lfp.lfp(j));
    assert(info.bytes==lfp.bytes(j) && strcmp(info.date,lfp.modified(j)));
end
fprintf('Verified %d input hashes and %d LFP size/time records.\n',nnz(inputs),height(lfp));
if ~isfolder(fullfile(out,'events')), mkdir(fullfile(out,'events')); end
for s=cfg.reuse'
    src = fullfile(cfg.previous,'events',s);
    dest = fullfile(out,'events',s);
    if ~isfolder(dest), copyfile(src,dest); end
end
for name=cfg.methods
    folder = fullfile(out,name);
    if ~isfolder(folder), mkdir(folder); end
    for s=cfg.reuse'
        for direction=["BLA_to_HPC","HPC_to_BLA"]
            for suffix=[".mat",".png"]
                file = s+"_"+direction+suffix;
                dest = fullfile(folder,file);
                if ~isfile(dest), copyfile(fullfile(cfg.previous,name,file),dest); end
            end
        end
    end
end
end
