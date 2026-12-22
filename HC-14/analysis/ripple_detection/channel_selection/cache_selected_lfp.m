function cache_selected_lfp(cacheDir)
% Copy selected int16 contacts into temporary epoch files without altering samples.
% Inputs are the configured session manifest and shared NREM selection directory.
% The cache records the original LFP size/mtime, epoch range and contact order.
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
cfg = unified_config();
assert(~isempty(cfg.selection_dir)&&~isfolder(cacheDir));
mkdir(cacheDir);
for i = 1:numel(cfg.sessions)
    session = cfg.sessions{i};
    meta = unified_session_inputs(cfg.data,cfg.records(i));
    path = fullfile(cacheDir,session);
    mkdir(path);
    channels = [];
    for region = meta.regions
        C = readtable(fullfile(cfg.selection_dir,session,[region{1} '_channel_selection.csv']));
        channels = [channels,C.channel0(logical(C.selected)),C.channel0(logical(C.runner_up))]; %#ok<AGROW>
    end
    assert(numel(unique(channels))==numel(channels));
    info = dir([meta.stem '.lfp']);
    details = struct('source',fullfile(info.folder,info.name),'bytes',info.bytes, ...
        'mtime',info.datenum,'channels',channels,'epochs',meta.epochs,'fs',meta.fs);
    src = fopen(details.source,'r','ieee-le');
    assert(src>=0);
    sourceClose = onCleanup(@()fclose(src));
    for ep = 1:size(meta.epochs,1)
        n = round(diff(meta.epochs(ep,:))*meta.fs);
        first = round(meta.epochs(ep,1)*meta.fs);
        assert(fseek(src,2*first*meta.nch,'bof')==0);
        dest = fopen(fullfile(path,sprintf('epoch_%d.bin',ep)),'w','ieee-le');
        assert(dest>=0);
        destClose = onCleanup(@()fclose(dest));
        for offset = 0:65536:n-1
            count = min(65536,n-offset);
            block = fread(src,[meta.nch count],'*int16');
            assert(size(block,2)==count);
            assert(fwrite(dest,block(channels+1,:),'int16')==numel(channels)*count);
        end
        clear destClose
    end
    clear sourceClose
    dest = fopen(fullfile(path,'source.json'),'w');
    assert(dest>=0);fwrite(dest,jsonencode(details));fclose(dest);
    fprintf('%s cached %d selected channels across %d epochs\n',session,numel(channels),size(meta.epochs,1));
end
end
