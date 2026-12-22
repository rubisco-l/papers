function test_run1f(cfg)
% Convert completed extraction into paired tables and session signed-rank tests.
if nargin==0, cfg=run1f_config(); end

load(fullfile(cfg.out,'checkpoint.mat'),'T','inputs','c');
addpath(c.base);
if isempty(c.sessions), assert(height(T)==108); else, assert(height(T)==6*numel(c.sessions)); end
diary(fullfile(c.out,'run.log')); cleanup=onCleanup(@()diary('off'));
T=sortrows(T,'session'); R=table();
for stage=["NREM","REM","RUN"]
    B=T(T.stage==stage&T.region=="BLA",:);
    H=T(T.stage==stage&T.region=="HPC",:);
    assert(isequal(B.session,H.session)&&numel(unique(B.session))==height(B));
    P=B(:,{'session','rat','hours'}); P.qc_flag=P.session==c.flag;
    for name=["events","wave_n","spec_n","line_n","peak_n","channel0",c.metrics]
        P.("BLA_"+name)=B.(name); P.("HPC_"+name)=H.(name);
        if ~ismember(name,c.metrics), continue; end
        P.("delta_"+name)=B.(name)-H.(name);
        for mode=["all","exclude_flag"]
            keep=isfinite(P.("delta_"+name)) & (mode=="all"|~P.qc_flag);
            x=B.(name)(keep); y=H.(name)(keep); d=x-y;
            if name=="duration_ms", d=round(d,8); end
            r=tiedrank(abs(d(d~=0)));
            if isempty(r)
                p=1; rb=NaN;
            else
                p=signrank(d,0,'tail','both','method','exact');
                rb=sum(r.*sign(d(d~=0)))/sum(r);
            end
            row=table(stage,name,mode,numel(d),nnz(d),sum(d>0),sum(d<0),median(d),rb,p, ...
                'VariableNames',{'stage','metric','sample','pairs','nonzero','bla_higher','hpc_higher','median_delta','rank_biserial','p'});
            Q=[prctile(x,[25 50 75]),prctile(y,[25 50 75])];
            R=[R;row array2table(Q,'VariableNames',{'BLA_q1','BLA_median','BLA_q3','HPC_q1','HPC_median','HPC_q3'})];
        end
    end
    writetable(P,fullfile(c.out,stage+".csv"));
end
for mode=["all","exclude_flag"]
    idx=find(R.sample==mode);
    [v,order]=sort(R.p(idx)); m=numel(idx);
    R.q(idx(order))=min(1,cummin(v.*m./(1:m)','reverse'));
end
writetable(sortrows(R,'sample'),fullfile(c.out,'statistics.csv'));
qc=T(:,{'session','rat','stage','region','events','spec_n','peak_n','valid_fraction','raw_peak_hz','peak_hz','line_n'});
writetable(qc,fullfile(c.out,'frequency_qc.csv'));
code={which('extract_run1f'),which('corrected_peak'),which('paired8_config'),which('run1f_config'),which('test_run1f'),which('state_at_peaks'), ...
      which('analysis_provenance'),which('file_sha256'),fullfile(c.here,'plot_verify.py')};
analysis_provenance(c.out,c,inputs,code,'Session paired Wilcoxon, no rat clustering. Raw LFP metadata only. Separate BH families by sample.');
disp(R(:,{'stage','metric','sample','median_delta','p','q'})); disp(datetime('now'));
end
