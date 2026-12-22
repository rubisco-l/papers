function check_run1f()
% Test synthetic power laws, planted peaks, RUN detection and table joins.
% Use an isolated test root and no experimental recordings.
c=run1f_config(); addpath(fileparts(c.here));
f=(82:491)'*c.fs/c.nfft;
assert(isnan(corrected_peak(f,f.^-2,c)));
for target=[125 160 218]
    z=f.^-2.*(1+10*exp(-.5*((f-target)/5).^2));
    assert(abs(corrected_peak(f,z,c)-target)<1);
end
root=tempname(fullfile(c.root,'result')); mkdir(root);
fprintf('Synthetic test directory %s\n',root);
c.root=root; c.results=root; c.data=root; c.out=fullfile(root,'test'); c.det=fullfile(c.out,'run_detection');
c.previous=fullfile(root,'previous'); mkdir(c.previous); c.periods=fullfile(root,'epochs.csv');
c.base=root; c.manifests={'mock.csv'}; c.runs={'source'};
c.sessions=["Rat08-test";"Rat10-test";"Rat11-test"]; c.flag=c.sessions(1);
rng(8); fs=c.fs; A=table(); M=table(); L=table();
for i=1:3
    s=c.sessions(i); rat=extractBefore(s,'-');
    mkdir(fullfile(root,rat,s)); stem=fullfile(root,rat,s,s);
    folder=fullfile(root,'source',s); mkdir(folder);
    t=(0:fs*80-1)/fs; raw=20*randn(4,numel(t));
    for time=1:78
        for ch=[1 3]
            raw(ch,:)=raw(ch,:)+300*exp(-.5*((t-time)/.016).^2).*cos(2*pi*(130+ch*9+i)*t);
        end
    end
    raw(:,fs*32)=2000;
    fid=fopen(stem+".lfp",'w','ieee-le'); fwrite(fid,raw,'int16'); fclose(fid);
    writelines("<root><nChannels>4</nChannels><nBits>16</nBits><voltageRange>20</voltageRange>"+ ...
        "<amplification>1000</amplification><lfpSamplingRate>1250</lfpSamplingRate></root>",stem+".xml");
    writelines(["20000 beginning of task-run";"60000 end of task-run"],stem+".cat.evt");
    sf=s+"_states.csv"; writelines(["start_s,end_s,buz_state";"0,20,3";"20,60,1";"60,80,5"],fullfile(root,sf));
    M=[M;table(s,rat,"1","2",sf,'VariableNames',{'session','rat','hpc_shanks','bla_shanks','states_file'})];
    L=[L;table(s,20,60,'VariableNames',{'session','run_start_s','run_end_s'})];
    a=table(s,rat,20/3600,i==1,'VariableNames',{'session','rat','hours','qc_flag'});
    for reg=["BLA","HPC"]
        channel=2*(reg=="HPC"); pre=fullfile(folder,reg);
        p=struct('channel0',channel,'runner_channel0',channel+1,'sample_rate',fs,'detector','buzcode', ...
            'passband_hz',[100 200],'thresholds_sd',[1 4],'duration_ms',[20 130],'merge_ms',30,'intervals',[0 20;60 80]);
        writelines(string(jsonencode(p)),pre+"_parameters.json");
        writelines("epoch,start_s,stop_s",pre+"_artifact_intervals.csv");
        writelines(["epoch,start_s,peak_s,stop_s,peak_normed_power";"1,1.98,2,2.02,6"; ...
            "2,61.98,62,62.02,6"],pre+"_epoch_events.csv");
        a.(reg+"_channel0")=channel; a.(reg+"_events")=1; a.(reg+"_spec_n")=1; a.(reg+"_wave_n")=1;
        for metric=c.metrics, a.(reg+"_"+metric)=i+channel; end
        a.(reg+"_rate_min")=3;
    end
    A=[A;a];
end
for stage=["NREM","REM"]
    for i=1:3
        s=c.sessions(i); stem=fullfile(root,extractBefore(s,'-'),s,s);
        fid=fopen(stem+".lfp",'r'); x=fread(fid,[4 inf],'int16'); fclose(fid);
        idx=(2+60*(stage=="REM"))*fs+1+(-156:156);
        for reg=["BLA","HPC"]
            A.(reg+"_peak_hz")(i)=ripple_peak_frequency(x(1+2*(reg=="HPC"),idx),fs);
        end
    end
    writetable(A,fullfile(c.previous,stage+".csv"));
end
writetable(L,c.periods); writetable(M,fullfile(root,'mock.csv'));
detect_main_run(false,c); extract_run1f(c); test_run1f(c);
disp('PASS synthetic pipeline')
end
