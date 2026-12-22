function extract_run1f(c)
% Augment previous sleep tables with corrected peaks and compute RUN metrics.
if nargin==0, c=run1f_config(); end
 diary(fullfile(c.out,'run.log')); done=onCleanup(@()diary('off'));
disp(datetime('now')); tic;
names=["NREM","REM","RUN"];
paths=[fullfile(c.previous,"NREM.csv"),fullfile(c.previous,"REM.csv"), ...
    fullfile(c.det,"summary","epoch_run_summary.csv")];
for j=1:3, old{j}=readtable(paths(j),'TextType','string'); end
inputs=cellstr(paths); T=table();
checkpoint=fullfile(c.out,'checkpoint.mat');
if isfile(checkpoint)
    prior=load(checkpoint); assert(isequal(rmfield(prior.c,'lfp'),c));
    T=prior.T; inputs=prior.inputs; c=prior.c;
end
for k=1:numel(c.runs)
    mf=fullfile(c.base,c.manifests{k}); inputs{end+1}=mf;
    M=readtable(mf,'TextType','string','Delimiter',',');
    for i=1:height(M)
        s=char(M.session(i)); rat=char(M.rat(i));
        if ~isempty(c.sessions)&&~ismember(string(s),c.sessions), continue; end
        if string(M.bla_shanks(i))=="unavailable" || (~isempty(T)&&any(T.session==string(s))), continue; end
        stem=fullfile(c.data,rat,s,s);
        sf=char(fullfile(c.root,M.states_file(i))); st=readtable(sf);
        xml=xmlread([stem '.xml']);
        val=@(key)str2double(char(xml.getElementsByTagName(key).item(0).getTextContent));
        nch=val('nChannels'); assert(val('lfpSamplingRate')==c.fs && val('nBits')==16);
        uv=1e6*val('voltageRange')/val('amplification')/2^val('nBits');
        info=dir([stem '.lfp']); assert(mod(info.bytes,2*nch)==0);
        c.lfp.(strrep(s,'-','_'))=struct('bytes',info.bytes,'date',info.date,'uv',uv);
        inputs=[inputs {sf,[stem '.xml']}];
        fid=fopen([stem '.lfp'],'r','ieee-le'); assert(fid>=0);
        closeFile=onCleanup(@()fclose(fid));
        for reg=["BLA","HPC"]
            for part=1:2
                folder=fullfile(c.results,c.runs{k});
                if part==2, folder=c.det; end
                prefix=fullfile(folder,s,char(reg));
                files=strcat(prefix,{'_epoch_events.csv','_parameters.json','_artifact_intervals.csv'});
                inputs=[inputs files];
                E=readtable(files{1}); p=jsondecode(fileread(files{2})); bad=readtable(files{3});
                if part==1
                    state=state_at_peaks(E.peak_s,st); stages=[1 2];
                else
                    state=7*ones(height(E),1); stages=3;
                    p.intervals=reshape(p.intervals,1,2);
                end
                for j=stages
                    a=old{j}(old{j}.session==string(s),:);
                    e=E(state==2*j+1,:); n=height(e);
                    assert(height(a)==1&&n==a.(reg+"_events"));
                    X=windows(e,p,bad,fid,nch,uv,c,j==3);
                    raw=median(X(:,2),'omitnan'); count=nnz(isfinite(X(:,7)));
                    peak=median(X(:,7),'omitnan'); spec=nnz(isfinite(X(:,2)));
                    if j<3
                        assert(p.channel0==a.(reg+"_channel0")&&spec==a.(reg+"_spec_n"));
                        assert(abs(raw-a.(reg+"_peak_hz"))<1e-6);
                        values=a{1,reg+"_"+c.metrics}; values(5)=peak;
                        wave=a.(reg+"_wave_n"); hours=a.hours;
                    else
                        hours=a.duration_hours; wave=nnz(isfinite(X(:,1)));
                        dur=round((e.stop_s-e.start_s)*c.fs)*1000/c.fs;
                        values=[n/(60*hours),median(dur),median(e.peak_normed_power), ...
                            median(X(:,1:5),1,'omitnan')]; values(5)=peak;
                    end
                    row=table(string(s),string(rat),names(j),reg,hours,n,wave,spec, ...
                        sum(X(:,6)==1),p.channel0,raw,count,count/spec,'VariableNames', ...
                        {'session','rat','stage','region','hours','events','wave_n','spec_n', ...
                         'line_n','channel0','raw_peak_hz','peak_n','valid_fraction'});
                    T=[T;row array2table(values,'VariableNames',c.metrics)];
                end
            end
        end
        clear closeFile
        fprintf('Frequency %s, elapsed %.1fs\n',s,toc);
        save(checkpoint,'T','inputs','c');
    end
end
end

function X=windows(e,p,bad,fid,nch,uv,c,doWave)
% Return amplitude, spectral peak, cycles, bandwidth, entropy line flag and corrected peak.
fs=c.fs; h=round(c.half*fs); pad=round(c.padding*fs);
[b,a]=butter(c.order,c.pass/(fs/2));
X=nan(height(e),7); N=2*h+1; w=hann(N);
f=(0:c.nfft-1)'*fs/c.nfft; ix=find(f>=c.band(1)&f<=c.band(2)); f=f(ix);
for j=1:height(e)
    ep=e.epoch(j); t=round(e.peak_s(j)*fs);
    ends=round([e.start_s(j) e.stop_s(j)]*fs);
    limits=p.intervals(ep,:)*fs; mask=bad.epoch==ep;
    ok=@(u,v)u>=limits(1)&&v<limits(2)&&~any(u<bad.stop_s(mask)*fs & v>bad.start_s(mask)*fs);
    spec=ok(t-h,t+h); wave=doWave && ok(ends(1)-pad,ends(2)+pad);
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
        X(j,7)=corrected_peak(f,z,c);
        X(j,6)=any(abs(f(m)-(50:50:300))<=2);
    end
end
end
