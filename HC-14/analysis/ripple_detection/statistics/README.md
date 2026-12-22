# Buzcode 事件特征统计

`summarize_ripple_characteristics` 读取既有九个 session 的两脑区 Buzcode 事件、睡眠分期、伪迹区间和只读 LFP；不重新检测事件。默认分别统计 Sleep（NREM+REM）、NREM、REM。用 session 内事件率和事件均值，先对每只动物的三个 session 等权取平均，再对动物做 HPC/BLA 配对 t 检验。只有三只动物，推断结果是探索性结果；session 和事件不是独立动物。事件率使用相应睡眠状态在 sleep 记录片段中的完整时间，不扣伪迹时长，与已有汇总一致。

主频估计对两脑区都读取事件负峰前后约 125 ms 的原始 LFP；线性去趋势后使用 Hann 窗周期图，在 50–300 Hz 查最大功率频率。2048 点 FFT 进行频率网格插值，250 ms 窗的实际分辨率约 4 Hz；它反映事件附近原始信号的频谱峰，不一定是事件内部的真实振荡频率。窗口不得跨 sleep 记录片段边界或与对应脑区伪迹掩码重叠。记录接近 50 Hz 及其倍频（±2 Hz）的比例作为潜在电源干扰指标，不自动剔除。HPC/BLA 的检测频段原本不同，统一的事后频谱估计不能消除检测选择偏差；两脑区差异不应直接解释为生理差异。

```sh
export HC14_DATA_ROOT=/path/to/hc-14
export HC14_OUTPUT_DIR="$PWD/result/ripple_detection/<new-run>"
# 指定新的 Buzcode 检测结果批次
export HC14_BUZ_RUN=/path/to/buzcode-run
# 可选，例如 HC14_SESSIONS=Rat11-20150321
matlab -batch "addpath('analysis/ripple_detection/statistics'); summarize_ripple_characteristics"
```

输出 `event_metrics.csv`（睡眠事件的时长、主频及有效性）、`session_metrics.csv`、`animal_metrics.csv`、`paired_tests.csv`、`run.log` 和代码/输入来源记录。每次先用 80、150、250 Hz 合成正弦信号验证频谱峰定位，并逐 session、脑区、状态核对时长和计数与已有结果一致。时间窗受限、睡眠分期及 Rat11 BLA 解剖映射的不确定性应随结果报告。

九个 session 的多窗口 NREM 批次可使用以下顺序复现。先运行选通道流程得到选择目录，设置 `HC14_SELECTION_DIR`，再分别用 `run_unified` 生成 Buzcode 和 FMAToolbox 结果。两次检测各设一个 `HC14_OUTPUT_DIR`。将 Buzcode 结果设为 `HC14_BUZ_RUN` 后，在新的输出目录运行本统计入口。完成两种检测后，可以将同一个九 session Buzcode 目录作为 `compare_unified_detectors(fmaRun,buzRun,buzRun)` 的第二和第三个参数。

最后调用 `report_nrem_selection_results(buzRun,fmaRun,statsRun)`。它核对三个睡眠范围下各脑区的配对计数、检测及辅助通道和基线 SD，生成 `report.md`、FMAToolbox BLA 分期 CSV 和基线 SD 核对表。
