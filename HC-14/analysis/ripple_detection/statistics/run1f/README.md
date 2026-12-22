# NREM、REM 和主 RUN 的八项 BLA/HPC 配对比较

在项目根目录加载 analysis/hc14_paths.env。由 run1f_config.m 继承 paired8_config.m 的两批检测和清单、指定结果目录、主 RUN 时间表和寻峰参数。新批次先改输出目录。默认选择全部双区 session。

```sh
source analysis/hc14_paths.env
matlab -batch "addpath('analysis/ripple_detection/statistics/run1f'); detect_main_run; extract_run1f; test_run1f"
python3 analysis/ripple_detection/statistics/run1f/plot_verify.py result/ripple_detection/bla_hpc_run_1f_18sessions_20261214_01
```

同批次输入与参数未变时，可用 detect_main_run(true) 从上次完整写出汇总的 session 之后继续。extract_run1f 自动使用该批的 checkpoint.mat。单独运行 check_run1f 可生成隔离的模拟测试，检查幂律背景、预设频谱峰、伪迹和表连接。测试数据不进入真实统计。

## 处理规则

1. 逐一匹配上一版配对表和既有 Pre/Post 分界表，核对 .cat.evt 主 RUN 及其与 sleep 记录互不重叠。排除 prerun、postrun 和末尾额外的 run。全程不按速度或行为细分。
2. 复用 Buzcode 睡眠检测选定的本区首选和次选通道、频段、时长与阈值。两个通道同采样点跃变均超过 1000 ADC 则屏蔽前后各 1 秒。每区以自身 RUN 的干净样本独立建基线，过滤事件与伪迹区间的重叠。按整段主 RUN 分钟数计算发生率。标准化功率按本区当段基线定义，不能代表绝对电压。
3. 睡眠复用终筛事件及七个原指标。按原算法独立复算未校正主频的中位数和有效窗口数，核对后再替换主频。RUN 其余特征沿用 [paired8](../paired8/README.md) 的定义，包括 100–200 Hz 峰峰值和周期数以及原始谱带宽和熵。
4. 对每个合格窗口使用负峰前后各 156 个采样点的原始 LFP，线性去趋势、Hann 窗、2048 点 FFT，保留 50–300 Hz。先以约 4 Hz 移动平均平滑功率，再在双对数坐标拟合直线。第一遍用全部频点，随后按残差中位数及 2.5 倍标准化 MAD 排除离群点并重拟合，合计最多三遍。该方法为自实现的稳健幂律背景校正，未使用 FOOOF。
5. 在完整残差谱识别局部极大值，限 100–250 Hz，要求高度和双侧突出程度各至少 0.2 log10 功率单位。取符合者中最高峰，否则记缺失。频率 QC 表的有效比例分母为可计算功率谱的事件数。line_n 是原始谱最大峰在 50 Hz 倍频 ±2 Hz 内的数量。校正和限制寻峰范围同时改变，前后差异不能全归于 1/f。短窗随机谱峰、背景拟合和检测带宽均可能影响结果。
6. 每个 session 一个配对值。使用双侧精确 Wilcoxon 符号秩检验，去掉零差并对并列绝对差使用平均秩。正向差值为 BLA 减 HPC。24 项统一 BH 校正，排除分期标记记录后另做一组 24 项校正。未校正同鼠聚类，结果限于探索性描述，未检验跨状态交互。

## 白噪声特异性检查

在同一 MATLAB 环境执行下列检查。模拟的是未按事件检测条件筛选的白噪声窗，只检验寻峰规则，不估计 Buzcode 的假阳性率。

```matlab
c=run1f_config(); rng(14); f=(82:491)'*1250/2048;
h=nan(1000,1);
for j=1:1000
    z=abs(fft(hann(313).*detrend(randn(313,1)),2048)).^2;
    h(j)=corrected_peak(f,z(83:492),c);
end
disp([nnz(isfinite(h)) median(h,'omitnan')])
```
