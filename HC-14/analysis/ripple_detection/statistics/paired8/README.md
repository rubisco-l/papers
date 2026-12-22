# BLA 与 HPC 的八项配对比较

在项目根目录执行以下步骤。先在 paired8_config.m 选择新输出目录和 session，空列表表示使用两份配置表中全部有双区数据的记录。完整批次应有 18 个 session。首次提取拒绝覆盖已有目录，统计和绘图步骤可从完成的 checkpoint.mat 重新执行。

```sh
source analysis/hc14_paths.env
matlab -batch "addpath('analysis/ripple_detection/statistics/paired8'); extract8; test8"
python3 analysis/ripple_detection/statistics/paired8/plot_verify.py result/ripple_detection/bla_hpc_8metrics_18sessions_20261213_01
```

MATLAB 需要 Signal Processing 和 Statistics and Machine Learning 工具箱。Python 使用 NumPy、SciPy、Matplotlib 复算统计与绘图。checkpoint.mat 仅含 session 汇总、配置和文件名。provenance.json 记录运行环境和 LFP 元数据，provenance_sha256.csv 记录其他输入及代码哈希。

## 数据与特征

- 合并两批 Buzcode 终筛事件。按负峰所在的半开分期区间赋值，3 为 NREM，5 为 REM。各阶段合并所有 sleep 片段。核对两区事件计数和通道与检测汇总一致。rate_min 为计数除以该阶段全部记录分钟数，包含伪迹时间。其余指标均为本 session、分期、脑区的事件中位数。每列 delta 为 BLA 减 HPC。
- duration_ms 为起止点相隔的采样数换算成毫秒。power_sd 为原检测器按各自基线标准化的平滑平方信号峰值。原检测带宽 HPC 100–200 Hz，BLA 100–300 Hz，共同特征计算无法消除选择差异。
- 从每区选定的零基通道读取小端 int16。按 XML 的 voltageRange × 10⁶ / amplification / 2^nBits 转 μV。波形窗在事件两端各延长 120 ms，三阶 Butterworth 原型 100–200 Hz 带通、双向零相位滤波。原事件起止样点均包含在内，峰峰值为最大值减最小值，完整周期数为内部局部极小值数减一，最低为零。
- 频谱窗为负峰前后各 156 个采样点，共 313 个点。原始信号线性去趋势后乘对称 Hann 窗，2048 点 FFT 取 50–300 Hz，实际分辨率约 4 Hz。用各频点功率占比计算频谱重心及其加权标准差（带宽），归一化 Shannon 熵除以频点数的自然对数。最高功率频点为窗口主频，可受背景活动影响。line_n 标记距离 50 Hz 倍频不超过 2 Hz 的主峰数量，保留在分析内。
- 波形和频谱各自剔除越过 sleep 记录片段或与本区伪迹相交的窗口，分别记录 wave_n、spec_n。按峰值归类，窗口不要求完全处于单一分期。缺失时只排除该指标的不完整配对。

## 推断范围

每个 session 一对。双侧精确 Wilcoxon 符号秩检验剔除零差，绝对差并列时分配平均秩。持续时间差舍入至小数点后 8 位以消除浮点误差。rank_biserial 为正秩和减负秩和再除以总秩和，正数表示 BLA 偏高。四分位数按 MATLAB prctile 计算。箱体直接使用统计表中的四分位数。
主分析和排除自动分期未通过 QC 的 Rat08-20130712 后的敏感性分析各自对 16 项检验做 BH 校正。图中星号使用 q 值。独立复核使用动态规划重建所有非零配对的符号秩零分布。重复记录使同鼠差值可能相关，p 和 q 均未校正该相关性，推断限于这批记录。NREM、REM 分别检验不能证明阶段交互。
