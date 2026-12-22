function report_nrem_selection_results(buzRun,fmaRun,statsRun)
% Inputs: Buzcode run, FMAToolbox run, and Buzcode statistics directories.
% Writes a Markdown report and supplementary CSVs to the FMAToolbox run.
stages = ["sleep","nrem","rem"];
titles = ["总睡眠（NREM + REM）","NREM","REM"];
buz = read_summaries(buzRun,stages);
fma = read_summaries(fmaRun,stages);
selected = buz{1}.session;
paired = readtable(fullfile(fmaRun,'detector_comparison','paired_events.csv'),'TextType','string');
assert(height(paired)==6*numel(selected),'Incomplete detector pairing');
for k = 1:numel(stages)
    assert(isequal(buz{k}.session,fma{k}.session,selected));
    assert(isequal(buz{k}.duration_hours,fma{k}.duration_hours));
    for region = ["hpc","bla"]
        assert(isequal(buz{k}.(region+"_channel0"),fma{k}.(region+"_channel0")));
        r = paired(paired.stage==stages(k)&paired.region==upper(region),:);
        [found,idx] = ismember(selected,r.session);
        assert(all(found)&&height(r)==numel(selected));
        assert(isequal(buz{k}.(region+"_events"),r.buz_events(idx)));
        assert(isequal(fma{k}.(region+"_events"),r.fma_events(idx)));
    end
end

% Compare SDs on the shared clean baseline before reporting event results.
baselineCheck = table();
for session = selected'
    for region = ["HPC","BLA"]
        filename = region+"_parameters.json";
        b = jsondecode(fileread(fullfile(buzRun,session,filename)));
        f = jsondecode(fileread(fullfile(fmaRun,session,filename)));
        assert(isequal(b.intervals,f.intervals)&&b.channel0==f.channel0&&b.runner_channel0==f.runner_channel0);
        bd = b.diagnostics(strcmp({b.diagnostics.baseline},'epoch'));
        fd = f.diagnostics(strcmp({f.diagnostics.baseline},'epoch'));
        assert(isequal([bd.epoch],[fd.epoch]));
        for k = 1:numel(bd)
            bs = bd(k).baseline_sd_smoothed_power;
            fs = fd(k).baseline_sd_smoothed_power;
            assert(abs(bs-fs)<=1e-10*max(1,abs(bs)),'Baseline SD differs');
            baselineCheck = [baselineCheck;table(session,region,bd(k).epoch,bs,fs,fs-bs, ...
                'VariableNames',{'session','region','epoch','buz_sd','fma_sd','fma_minus_buz'})];
        end
    end
end
writetable(baselineCheck,fullfile(fmaRun,'detector_comparison','baseline_sd_check.csv'));

bla = table([selected;"Total"],'VariableNames',{'session'});
for k = 1:numel(stages)
    T = fma{k};
    bla.(stages(k)+"_hours") = [T.duration_hours;sum(T.duration_hours)];
    bla.(stages(k)+"_events") = [T.bla_events;sum(T.bla_events)];
    bla.(stages(k)+"_events_per_hour") = bla.(stages(k)+"_events")./bla.(stages(k)+"_hours");
end
writetable(bla,fullfile(fmaRun,'summary','bla_all_stages.csv'));

stats = readtable(fullfile(statsRun,'paired_tests.csv'),'TextType','string');
fid = fopen(fullfile(fmaRun,'report.md'),'w','n','UTF-8');
assert(fid>=0,'Cannot open report');
cleanup = onCleanup(@()fclose(fid));
fprintf(fid,'# 多窗口 NREM 选通道后的 ripple 结果\n\n');
fprintf(fid,'两种检测器共用同一张多窗口 NREM 通道表和双通道跳变掩码。事件率以完整睡眠分期时长为分母。\n\n');
for k = 1:numel(stages)
    fprintf(fid,'## %s\n\n',titles(k));
    fprintf(fid,'| Session | 时长 (h) | Buzcode HPC 事件 / 小时率 | Buzcode BLA 事件 / 小时率 | FMAToolbox HPC 事件 / 小时率 | FMAToolbox BLA 事件 / 小时率 |\n');
    fprintf(fid,'|---|---:|---:|---:|---:|---:|\n');
    for i = 1:numel(selected)
        fprintf(fid,'| %s | %.2f | %d / %.1f | %d / %.1f | %d / %.1f | %d / %.1f |\n',selected(i),buz{k}.duration_hours(i), ...
            buz{k}.hpc_events(i),buz{k}.hpc_events_per_hour(i),buz{k}.bla_events(i),buz{k}.bla_events_per_hour(i), ...
            fma{k}.hpc_events(i),fma{k}.hpc_events_per_hour(i),fma{k}.bla_events(i),fma{k}.bla_events_per_hour(i));
    end
    fprintf(fid,'\n');
end
fprintf(fid,'## FMAToolbox BLA 分期汇总\n\n');
fprintf(fid,'每格为事件数 / events/h。总计事件率按总事件数除以总时长计算。\n\n');
fprintf(fid,'| Session | 总睡眠 | NREM | REM |\n|---|---:|---:|---:|\n');
for i = 1:height(bla)
    fprintf(fid,'| %s | %d / %.1f | %d / %.1f | %d / %.1f |\n',bla.session(i), ...
        bla.sleep_events(i),bla.sleep_events_per_hour(i),bla.nrem_events(i),bla.nrem_events_per_hour(i),bla.rem_events(i),bla.rem_events_per_hour(i));
end
fprintf(fid,'\n## Buzcode 事件特征\n\n');
fprintf(fid,'每只鼠的三个 session 等权平均。以三只鼠为单位做双侧配对 t 检验，P 值未经多重校正。频谱峰值来自事件附近约 250 ms 的原始 LFP。\n\n');
fprintf(fid,'| 状态 | 指标 | HPC | BLA | t(df) | P |\n|---|---|---:|---:|---:|---:|\n');
names = ["events_per_min","mean_duration_ms","mean_peak_hz"];
labels = ["事件率 (events/min)","平均持续时间 (ms)","平均频谱峰值 (Hz)"];
for i = 1:height(stats)
    fprintf(fid,'| %s | %s | %.2f | %.2f | %.2f (%d) | %.4f |\n',stats.stage(i),labels(names==stats.metric(i)), ...
        stats.hpc_mean(i),stats.bla_mean(i),stats.t_stat(i),stats.df(i),stats.p_value(i));
end
fprintf(fid,'\n通道和掩码的逐脑区比较见 detector_comparison/input_checks.csv。配对按同记录片段、同自动分期和负峰 ±50 ms 计算。\n');
fprintf('PASS: %d state pairing rows reconcile with rate tables and %d baseline SDs agree.\n',height(paired),height(baselineCheck));
end

function summaries = read_summaries(run,stages)
% Load each requested stage table from a completed detector run.
summaries = cell(size(stages));
for k = 1:numel(stages)
    summaries{k} = readtable(fullfile(run,'summary',"epoch_"+stages(k)+"_summary.csv"),'TextType','string');
end
end
