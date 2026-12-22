function run_bla_hpc_series(steps)
% Run one or more consecutive HC-14 methods, finalizing each output before the next.
if nargin==0, steps=1:8; end
assert(isvector(steps) && all(ismember(steps,1:8)) && all(diff(steps)==1));
cfg = config_bla_hpc_series();
here = fileparts(mfilename('fullpath'));
ripple = fullfile(cfg.root,'analysis','ripple_detection');
behavior = fullfile(cfg.root,'analysis','behavior_fig1');
addpath(fullfile(here,'shared'),ripple,behavior);
for i = steps
    assert(~isfolder(fullfile(cfg.output,folder(i,cfg))),'Method output already exists');
end
if ~isfolder(cfg.output), mkdir(cfg.output); end
[data, inputs, lfp] = load_series_sessions(cfg);
prefix = sprintf('inputs_%02d_to_%02d',steps(1),steps(end));
writetable(lfp,fullfile(cfg.output,[prefix '_lfp.csv']));
manifest = fullfile(cfg.output,[prefix '_sha256.csv']);
analysis_provenance(cfg.output,cfg,[inputs;{fullfile(cfg.output,[prefix '_lfp.csv'])}],{}, ...
    'Common input file hashes; full LFP sources are recorded by path, size and modification date.',prefix);
for i = steps
    out = fullfile(cfg.output,folder(i,cfg));
    mkdir(out);
    diary(fullfile(out,'run.log'));
    closeLog = onCleanup(@()diary('off'));
    method = fullfile(here,cfg.method_dirs(i));
    addpath(method);
    sessionRows = table();
    details = struct();
    extraFiles = cell(0,1);
    fprintf('Method %d | %s\n',i,cfg.labels(i));
    for j = 1:numel(data)
        rng(cfg.seed+100*i+j,'twister');
        [rows, notes, extra] = feval(cfg.methods(i),data(j),cfg);
        assert(~isempty(rows) && any(rows.metric==cfg.primary(i)) && ...
            all(isfinite(rows.estimate) | strlength(rows.reason)>0),'Incomplete metrics');
        sessionRows = [sessionRows; identify(rows,data(j))];
        for field = string(fieldnames(notes))'
            item = identify(notes.(field),data(j));
            if ~isfield(details,field), details.(field)=table(); end
            details.(field) = [details.(field); item];
        end
        if ~isempty(extra), extraFiles = [extraFiles;cellstr(string(extra(:)))]; end
        fprintf('%s completed | %d metrics\n',data(j).name,height(rows));
    end
    write_series_outputs(out,i,sessionRows,details,cfg);
    phase = cfg;
    phase.method_number = i;
    phase.session_names = [data.name];
    phase.output = out;
    files = [dir(fullfile(here,'shared','*.m'));dir(fullfile(method,'*.m'))];
    paths = fullfile({files.folder}',{files.name}');
    paths = [paths; cellstr(string(fullfile(here,{'run_bla_hpc_series.m';'write_series_outputs.m'; ...
        'config_bla_hpc_series.m';'config_bla_hpc_response.m';'config_bla_hpc_followup.m'})))];
    analysis_provenance(out,phase,[{manifest};extraFiles],paths,'Session estimates summarized with equal session weights within each animal.');
    primary = sessionRows(sessionRows.metric==cfg.primary(i),:);
    assert(height(primary)==numel(data) && numel(unique(primary.session))==height(primary));
    check = struct('status','PASS','sessions_screened',numel(data), ...
        'sessions_usable',nnz(isfinite(primary.estimate)), ...
        'animals_usable',numel(unique(primary.rat(isfinite(primary.estimate)))), ...
        'metric_rows',height(sessionRows));
    write_series_json(fullfile(out,'verification.json'),check);
    fprintf('Method %d finalized | %d qualifying sessions\n',i,check.sessions_usable);
    rmpath(method);
    clear closeLog
end
end

function out = folder(i,cfg)
% Prefix each output directory with its fixed execution order.
out = compose('%02d_',i)+cfg.method_dirs(i);
end

function t = identify(t,s)
% Add common session and animal columns to an output table.
assert(istable(t));
t = [table(repmat(s.name,height(t),1),repmat(s.rat,height(t),1), ...
    'VariableNames',{'session','rat'}),t];
end
