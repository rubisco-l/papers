function extract8()
% Extract session medians from existing detections and read-only LFP windows.
c=paired8_config(); addpath(c.base);
assert(isfolder(c.data)&&~isfolder(c.out)); mkdir(c.out);
diary(fullfile(c.out,'run.log')); finish=onCleanup(@()diary('off'));
tic; inputs={}; T=table(); disp(datetime('now'));
for k=1:numel(c.runs)
    folder=fullfile(c.results,c.runs{k});
    mf=fullfile(c.base,c.manifests{k});
    M=readtable(mf,'TextType','string','Delimiter',',');
    inputs{end+1}=mf;
    for j=1:2
        names={'nrem','rem'};
        path=fullfile(folder,'summary',['epoch_' names{j} '_summary.csv']);
        S{j}=readtable(path,'TextType','string');
        inputs{end+1}=path;
    end
    for i=1:height(M)
        s=char(M.session(i)); rat=char(M.rat(i));
        if ~isempty(c.sessions)&&~ismember(string(s),c.sessions), continue; end
        if M.bla_shanks(i)=="unavailable", continue; end
        stem=fullfile(c.data,rat,s,s);
        sf=fullfile(c.root,M.states_file(i)); st=readtable(sf);
        xml=xmlread([stem '.xml']);
        val=@(key)str2double(char(xml.getElementsByTagName(key).item(0).getTextContent));
        nch=val('nChannels'); assert(val('lfpSamplingRate')==c.fs && val('nBits')==16);
        uv=1e6*val('voltageRange')/val('amplification')/2^val('nBits');
        info=dir([stem '.lfp']); assert(mod(info.bytes,2*nch)==0);
        c.lfp.(strrep(s,'-','_'))=struct('bytes',info.bytes,'date',info.date,'uv',uv);
        inputs=[inputs {char(sf),[stem '.xml']}];
        fid=fopen([stem '.lfp'],'r','ieee-le'); assert(fid>=0);
        closeFile=onCleanup(@()fclose(fid));
        for reg=["BLA","HPC"]
            prefix=fullfile(folder,s,char(reg));
            files=strcat(prefix,{'_epoch_events.csv','_parameters.json','_artifact_intervals.csv'});
            inputs=[inputs files];
            E=readtable(files{1}); p=jsondecode(fileread(files{2})); bad=readtable(files{3});
            assert(strcmp(p.detector,'buzcode')&&p.sample_rate==c.fs);
            state=state_at_peaks(E.peak_s,st);
            for j=1:2
                a=S{j}(S{j}.session==string(s),:);
                e=E(state==2*j+1,:); n=height(e);
                assert(height(a)==1&&n==a.(lower(reg)+"_events")&&p.channel0==a.(lower(reg)+"_channel0"));
                X=windows(e,p,bad,fid,nch,uv,c);
                dur=round((e.stop_s-e.start_s)*c.fs)*1000/c.fs;
                row=table(string(s),string(rat),upper(string(names{j})),reg,a.duration_hours,n, ...
                    sum(isfinite(X(:,1))),sum(isfinite(X(:,2))),sum(X(:,6)==1),p.channel0, ...
                    'VariableNames',{'session','rat','stage','region','hours','events','wave_n','spec_n','line_n','channel0'});
                values=[n/(60*a.duration_hours),median(dur),median(e.peak_normed_power),median(X(:,1:5),1,'omitnan')];
                T=[T;row array2table(values,'VariableNames',c.metrics)];
            end
            fprintf('%s %s: %d events, %.1fs elapsed\n',s,reg,sum(T.events(end-1:end)),toc);
        end
        clear closeFile
        save(fullfile(c.out,'checkpoint.mat'),'T','inputs','c');
    end
end
disp(datetime('now'));
end

function X=windows(e,p,bad,fid,nch,uv,c)
% Return amplitude, spectral peak, cycles, bandwidth, entropy and line flag.
fs=c.fs; h=round(c.half*fs); pad=round(c.padding*fs);
[b,a]=butter(c.order,c.pass/(fs/2));
X=nan(height(e),6); N=2*h+1; w=hann(N);
f=(0:c.nfft-1)'*fs/c.nfft; ix=find(f>=c.band(1)&f<=c.band(2)); f=f(ix);
for j=1:height(e)
    ep=e.epoch(j); t=round(e.peak_s(j)*fs);
    ends=round([e.start_s(j) e.stop_s(j)]*fs);
    limits=p.intervals(ep,:)*fs; mask=bad.epoch==ep;
    ok=@(u,v)u>=limits(1)&&v<limits(2)&&~any(u<bad.stop_s(mask)*fs & v>bad.start_s(mask)*fs);
    spec=ok(t-h,t+h); wave=ok(ends(1)-pad,ends(2)+pad);
    if ~spec && ~wave, continue; end
    lo=t-h; hi=t+h;
    if wave, lo=ends(1)-pad; hi=ends(2)+pad; end
    if spec, lo=min(lo,t-h); hi=max(hi,t+h); end
    assert(fseek(fid,2*lo*nch,'bof')==0);
    raw=fread(fid,[nch hi-lo+1],'*int16'); assert(numel(raw)==nch*(hi-lo+1));
    x=double(raw(p.channel0+1,:)')*uv;
    if wave
        y=filtfilt(b,a,x); y=y(ends(1)-lo+1:ends(2)-lo+1);
        X(j,1)=max(y)-min(y);
        X(j,3)=max(0,nnz(islocalmin(y))-1);
    end
    if spec
        z=abs(fft(w.*detrend(x(t-h-lo+1:t+h-lo+1)),c.nfft)).^2;
        z=z(ix); if sum(z)==0, continue; end
        z=z/sum(z); [~,m]=max(z); X(j,2)=f(m);
        X(j,4)=sqrt(sum(z.*(f-sum(f.*z)).^2));
        X(j,5)=-sum(z.*log(max(z,realmin)))/log(numel(z));
        X(j,6)=any(abs(f(m)-(50:50:300))<=2);
    end
end
end
