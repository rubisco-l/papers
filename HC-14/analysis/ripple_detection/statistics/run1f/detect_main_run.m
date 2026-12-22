function detect_main_run(resume,c)
% Read main RUN only. Reuse sleep channel pairs and detector parameters.
if nargin<2, c=run1f_config(); end
fs=c.fs;
if nargin==0, resume=false; end
assert((resume||~isfolder(c.out))&&isfolder(c.data)&&isfolder(c.buz));
summary=fullfile(c.det,'summary','epoch_run_summary.csv');
mkdir(c.det); mkdir(fullfile(c.det,'summary'));
diary(fullfile(c.out,'run.log')); done=onCleanup(@()diary('off'));
disp(datetime('now')); tic
L=readtable(c.periods,'TextType','string');
A=readtable(fullfile(c.previous,'NREM.csv'),'TextType','string');
if ~isempty(c.sessions), A=A(ismember(A.session,c.sessions),:); end
D=table(); inputs={c.periods,fullfile(c.previous,'NREM.csv')};
if resume && isfile(summary)
    D=readtable(summary,'TextType','string');
    assert(isequal(D.session,A.session(1:height(D))));
end
for i=1:height(A)
    s=char(A.session(i)); stem=fullfile(c.data,s(1:5),s,s);
    cat=[stem '.cat.evt']; inputs=[inputs {cat,[stem '.xml']}];
    q=L(L.session==string(s),:); interval=unique([q.run_start_s q.run_end_s],'rows');
    assert(isequal(size(interval),[1 2]));
    lines=splitlines(strtrim(string(fileread(cat))));
    run=lines(endsWith(lower(lines),'-run'));
    times=sscanf(join(extractBefore(run,' '),' '),'%f')/1000;
    j=find(abs(times-interval(1))<1e-6);
    assert(isscalar(j)&&contains(run(j),'beginning')&&contains(run(j+1),'end')&&abs(times(j+1)-interval(2))<1e-6);
    xml=xmlread([stem '.xml']);
    nch=str2double(char(xml.getElementsByTagName('nChannels').item(0).getTextContent));
    n=round(diff(interval)*fs); t=interval(1)+(0:n-1)'/fs;
    out=fullfile(c.det,s); mkdir(out);
    channels=[];
    for reg=["BLA","HPC"]
        path=fullfile(c.results,c.runs{1},s,char(reg+"_parameters.json"));
        if ~isfile(path), path=fullfile(c.results,c.runs{2},s,char(reg+"_parameters.json")); end
        inputs{end+1}=path; p=jsondecode(fileread(path));
        assert(strcmp(p.detector,'buzcode')&&p.channel0==A.(reg+"_channel0")(i)&&p.sample_rate==fs);
        assert(all(p.intervals(:,2)<=interval(1)+1e-6 | p.intervals(:,1)>=interval(2)-1e-6));
        params.(reg)=p; channels=[channels p.channel0 p.runner_channel0];
    end
    if i<=height(D), continue; end
    fid=fopen([stem '.lfp'],'r','ieee-le'); assert(fid>=0);
    closer=onCleanup(@()fclose(fid));
    assert(fseek(fid,2*nch*round(interval(1)*fs),'bof')==0);
    raw=zeros(n,4);
    for k=1:50000:n
        m=min(n-k+1,50000); block=fread(fid,[nch m],'*int16');
        assert(numel(block)==nch*m,'Short read %s at %d: %s',s,k,ferror(fid)); raw(k:k+m-1,:)=block(1+channels,:)';
    end
    clear closer
    row=table(string(s),interval(1),interval(2),diff(interval)/3600, ...
        'VariableNames',{'session','start_s','end_s','duration_hours'});
    for reg=["BLA","HPC"]
        p=params.(reg); col=1+2*(reg=="HPC"); x=raw(:,col); y=raw(:,col+1);
        jumps=find(abs(diff(x))>c.jump & abs(diff(y))>c.jump)+1;
        [bad,clean]=maskintervals(jumps,fs,interval,c.maskPad);
        assert(~isempty(clean));
        [r,d]=bz_FindRipples_cleanmask(x,t,'thresholds',p.thresholds_sd(:)', ...
          'durations',[p.merge_ms p.duration_ms(2)],'minDuration',p.duration_ms(1), ...
          'frequency',fs,'passband',p.passband_hz(:)','EMGThresh',0,'saveMat',false, ...
          'show','off','restrict',clean);
        rejected=false(numel(r.peaks),1);
        for h=1:size(bad,1)
            rejected=rejected | (r.timestamps(:,1)<bad(h,2)&r.timestamps(:,2)>bad(h,1));
        end
        E=table(ones(size(rejected)),r.timestamps(:,1),r.peaks(:),r.timestamps(:,2), ...
            r.peakNormedPower(:),rejected,'VariableNames', ...
            {'epoch','start_s','peak_s','stop_s','peak_normed_power','artifact_overlap'});
        prefix=fullfile(out,char(reg));
        writetable(E,[prefix '_epoch_candidates.csv']);
        writetable(E(~rejected,1:5),[prefix '_epoch_events.csv']);
        writetable(array2table([ones(size(bad,1),1) bad], ...
           'VariableNames',{'epoch','start_s','stop_s'}),[prefix '_artifact_intervals.csv']);
        d.jump_samples=numel(jumps); d.mask_seconds=sum(diff(bad,1,2));
        d.baseline_seconds=sum(diff(clean,1,2)); d.rejected_artifact_overlap=sum(rejected);
        p.intervals=interval; p.diagnostics=d; p.baseline_modes={'epoch'}; p.epoch_name='main RUN';
        f=fopen([prefix '_parameters.json'],'w'); fprintf(f,'%s',jsonencode(p,PrettyPrint=true)); fclose(f);
        row.(reg+"_events")=nnz(~rejected);
        row.(reg+"_events_per_hour")=nnz(~rejected)/row.duration_hours;
        row.(reg+"_masked_s")=d.mask_seconds;
    end
    D=[D;row]; fprintf('RUN %s BLA %d HPC %d %.1fs\n',s,row.BLA_events,row.HPC_events,toc);
    writetable(D,fullfile(c.det,'summary','epoch_run_summary.csv'));
end
analysis_provenance(c.det,c,inputs,{which('detect_main_run'),which('run1f_config'), ...
    which('bz_FindRipples_cleanmask'),which('bz_Filter'),which('InIntervals')}, ...
    'Main task only, per-region clean RUN baseline. Channel pairs from sleep.');
disp(datetime('now'))
end

function [bad,good]=maskintervals(jumps,fs,epoch,padding)
% Merge padded jump times and return bad intervals and their complement.
if isempty(jumps),bad=zeros(0,2);good=epoch;return,end
t=epoch(1)+(jumps-1)/fs;left=max(epoch(1),t-padding);right=min(epoch(2),t+padding);bad=[];a=left(1);b=right(1);for i=2:numel(t),if left(i)<=b,b=max(b,right(i));else,bad(end+1,:)=[a b];a=left(i);b=right(i);end,end;bad(end+1,:)=[a b];good=[];a=epoch(1);for i=1:size(bad,1),if bad(i,1)>a,good(end+1,:)=[a bad(i,1)];end;a=bad(i,2);end;if a<epoch(2),good(end+1,:)=[a epoch(2)];end
end
