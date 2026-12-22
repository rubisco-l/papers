function wave6()
% Export six median-near examples from final event tables without redetection.
here=fileparts(mfilename('fullpath')); base=fileparts(here); addpath(base);
root=fileparts(fileparts(base)); res=fullfile(root,'result','ripple_detection');
c.session='Rat11-20150326'; c.data=getenv('HC14_DATA_ROOT');
c.sleep=fullfile(res,'buz_nrem_extension_20261211_02');
c.run=fullfile(res,'bla_hpc_run_1f_18sessions_20261214_01','run_detection');
c.out=fullfile(res,'wave6_20261214_01'); c.half=.15; c.pad=1; c.order=3;
s=c.session; stem=fullfile(c.data,s(1:5),s,s);
mf=fullfile(base,'session_manifest_20261211.csv');
M=readtable(mf,'TextType','string','Delimiter',',');
sf=char(fullfile(root,M.states_file(M.session==string(s))));
st=readtable(sf); inputs={mf,sf,[stem '.xml']};
xml=xmlread([stem '.xml']);
v=@(k)str2double(char(xml.getElementsByTagName(k).item(0).getTextContent));
fs=v('lfpSamplingRate'); nch=v('nChannels'); assert(fs==1250 && v('nBits')==16);
uv=v('voltageRange')*1e6/v('amplification')/65536;
info=dir([stem '.lfp']); c.bytes=info.bytes; c.date=info.date;
fid=fopen([stem '.lfp'],'r','ieee-le'); assert(fid>=0); closeFile=onCleanup(@()fclose(fid));
assert(~isfolder(c.out)); mkdir(c.out); diary(fullfile(c.out,'run.log')); done=onCleanup(@()diary('off'));
T=table(); W=[]; t=(-fs:fs)'/fs; visible=abs(t)<=c.half;
W=t(visible)*1000;
for reg=["BLA","HPC"]
 for stage=["NREM","REM","RUN"]
    folder=c.sleep; if stage=="RUN", folder=c.run; end
    prefix=fullfile(folder,s,char(reg));
    paths=strcat(prefix,{'_epoch_events.csv','_parameters.json','_artifact_intervals.csv'});
    inputs=[inputs paths]; E=readtable(paths{1}); p=jsondecode(fileread(paths{2})); bad=readtable(paths{3});
    bounds=p.intervals; if stage=="RUN", bounds=reshape(bounds,1,2); end
    center=round(E.peak_s*fs)/fs;
    group=true(height(E),1); valid=group;
    if stage~="RUN"
        code=3+2*(stage=="REM"); group=state_at_peaks(E.peak_s,st)==code;
        valid=group & state_at_peaks(center-c.half,st)==code & state_at_peaks(center+c.half,st)==code;
        other=find(st.buz_state~=code & diff([st.start_s st.end_s],1,2)<2*c.half);
        for h=other', valid=valid & ~(center+c.half>st.start_s(h)&center-c.half<st.end_s(h)); end
    end
    valid=valid & center-c.pad>=bounds(E.epoch,1)&center+c.pad<bounds(E.epoch,2);
    for h=1:height(bad)
        valid=valid & ~(center+c.pad>bad.start_s(h)&center-c.pad<bad.stop_s(h));
    end
    dur=round((E.stop_s-E.start_s)*fs)*1000/fs; power=E.peak_normed_power;
    A=[dur power]; mid=median(A(group,:),1); scale=median(abs(A(group,:)-mid),1);
    score=sum(((A-mid)./scale).^2,2); score(~valid)=Inf;
    [dist,k]=min(score); assert(isfinite(dist));
    assert(fseek(fid,2*(round(center(k)*fs)-fs)*nch,'bof')==0);
    raw=fread(fid,[nch 2*fs+1],'*int16'); assert(size(raw,2)==2*fs+1);
    x=double(raw(p.channel0+1,:)')*uv; band=p.passband_hz(:)';
    [b,a]=butter(c.order,band/(fs/2)); y=filtfilt(b,a,x);
    W=[W x(visible) y(visible)];
    row=table(string(s),reg,stage,p.channel0,band(1),band(2),nnz(group),nnz(valid),k, ...
        E.start_s(k),E.peak_s(k),E.stop_s(k),dur(k),power(k),mid(1),mid(2), ...
        'VariableNames',{'session','region','stage','channel0','low_hz','high_hz','events','eligible','event_row', ...
        'start_s','peak_s','stop_s','duration_ms','power_sd','median_ms','median_sd'});
    T=[T;row];
 end
end
disp(T); writetable(T,fullfile(c.out,'events.csv')); writematrix(W,fullfile(c.out,'traces.csv'));
analysis_provenance(c.out,c,inputs,{which('wave6'),which('state_at_peaks'),fullfile(here,'draw.py')}, ...
    'Minimum squared distance to group duration and power medians scaled by median absolute deviations. Independent events.');
end
