# 双向峰值共现与循环时移

## 复现

在项目根目录设置环境变量，分别对两个事件批次执行；输出目录必须不存在。MATLAB 在计算前需能读取现有通用函数路径：

```sh
export HC14_DATA_ROOT=/path/to/hc-14
export HC14_COOCC_INPUT="$PWD/result/ripple_detection/<detector-run>"
export HC14_OUTPUT_DIR="$PWD/result/ripple_detection/<new-result>"
matlab -batch "addpath('analysis/ripple_detection'); addpath('analysis/ripple_detection/peak_cooccurrence'); run_peak_cooccurrence; summarize_peak_cooccurrence(getenv('HC14_OUTPUT_DIR'))"
python3 analysis/ripple_detection/peak_cooccurrence/verify.py "$HC14_OUTPUT_DIR"
MPLCONFIGDIR=/tmp/hc14-mpl python3 analysis/ripple_detection/peak_cooccurrence/plot_results.py "$HC14_OUTPUT_DIR" --method Buzcode
```

输入为两个脑区的 epoch 事件、分期、掩码和原始 `.cat.evt`；不会重新检测 LFP。集中配置在 `config.m`，默认 ±50、±250、±750 ms（半窗，包含边界，数值误差容差 1e-12 s）、1000 次打乱、种子 20261204、最短时移 30 s、0.75 s 边缘余量。HPC、BLA 时间点均为现有检测器输出的滤波信号负峰；不同于 Cox 人类论文的检测与峰值定义。

## 事件与分母

每一 sleep 记录段和自动 NREM 状态分开，减去 HPC 和 BLA 掩码并集，合并连续有效区间。事件负峰需位于有效区间内，且前后各有至少 0.75 s 连续无掩码 NREM 时间。这参考 Cox 对最长 1.5 s 窗口的清洁要求，但要求全窗处于 NREM 是本项目更严格的额外限制。不同于先前按事件完整落入状态片段的 co-ripple 统计，可用事件数会变少。

对于每个分母事件，只要另一脑区至少有一个事件峰位于选定窗口，即计为一次共现；不做一对一配对，同一对侧事件可满足多个分母事件。HPC 和 BLA 两种分母单独报告，分母为该脑区的可用事件数。同一睡眠片段内两个事件还需在同一有效连续时间段。Pre/Post 相对主要 run；多段睡眠分别计算，计数加总。大鼠汇总先在各 session 分别计算比例，再对有完整 Pre/Post 结果的 session 等权平均。

## 时移基线

应用户要求使用既有的循环时移策略，不使用 Cox 论文的随机替代时间点：对每个 sleep 片段的 BLA 负峰，在该片段所有符合 0.75 s 边缘余量的 NREM 时间压缩轴上施加统一循环位移，偏移量在 [30 s, 总时长−30 s] 内均匀采样；HPC 固定。每个片段独立，1000 次；在各次中同时计算两个脑区分母的共现数，每次加总 Pre/Post 内片段后除以对应真实事件总数。位移后 BLA 事件数保持不变；仅允许同一连续有效段中的峰值配对，禁止跨压缩拼接缝的伪共现。单侧 Monte Carlo p=(1+打乱共现数≥真实共现数的次数)/1001。没有超过 60 s 可用时间或分母为零时，零模型结果为空。压缩轴的循环位移不保留跨 NREM 片段的真实时间间隔，依赖片段内压缩时间可交换的假设；新基线也不能与 Cox 的随机替代时间点直接等同。

## 输出与限制

`summary.csv` 是 9 session × Pre/Post × 两分母 × 三窗口的计数、分母、百分比（以小数存储）、零模型均值和单侧 p；`event_flags.csv` 可回溯源 CSV 的 1 起始事件行号；`epoch_details.csv` 记录各段可用时间、事件数和可用性；`null_counts.csv` 保存逐次打乱计数。`rat_summary.csv` 和 `rat_prepost_tests.csv` 是三只大鼠的等权汇总及探索性双侧精确符号翻转，假设动物独立且零分布对称；仅三只鼠的双侧检验最小可能 p=0.25，未多重校正。图展示 ±50 ms；两行是分母方向、三列是大鼠，细线为逐 session 观察比例，粗蓝线及橙虚线为该大鼠的观察及循环时移均值。图中面板纵轴不同。

分子分母、逐事件原始峰值和窗口包含性由 `verify.py` 独立计算；还核对每组 1000 次打乱、p 值和哈希。两种动物脑区的频段、数据、掩码、条件和选通道与 Cox 的人类实验不同，不能把数值当成对论文的直接复现。自动分期及 BLA 事件生理身份尚待验证，Rat11 BLA 映射按日期排序推定；每组仅三个动物，某些 session 的 BLA 事件极少，等权均值易受影响。

## 差值与 p 值图

运行 `python3 analysis/ripple_detection/peak_cooccurrence/plot_excess_and_p.py <existing-result> --output <new-directory> --method <Buzcode-or-FMAToolbox>`，不重新计算峰值或随机化。每个分母方向分别有实际/时移图、实际比例减时移比例图和逐 session p 表；灰线为 session 差值，黑线为三个 session 的大鼠等权均值。差值单位为百分点。表中的 session p 是单侧实际大于时移对照且未经多重校正；差值图标题中的 p 是在三只大鼠水平比较 Pre/Post 差值的双侧精确符号翻转，假设动物独立和零分布对称，不是某一只大鼠的 p 值。标题中同一个跨鼠 p 在三个面板重复显示。两类检验不同；不能将正差值自动当作显著。所有面板纵轴可不同。

## 18 个 session 的全段 NREM 合计

从项目根目录运行，指定一个尚不存在的输出目录：

```sh
matlab -batch "addpath('analysis/ripple_detection'); addpath('analysis/ripple_detection/peak_cooccurrence'); run_pooled_peak_cooccurrence(fullfile(pwd,'result','ripple_detection','<new-run>'))"
python3 analysis/ripple_detection/peak_cooccurrence/verify_pooled.py result/ripple_detection/<new-run>
MPLCONFIGDIR=/tmp/hc14-mpl python3 analysis/ripple_detection/peak_cooccurrence/plot_pooled.py result/ripple_detection/<new-run>
```

两个检测方法分别读入原始九个和追加九个双脑区 session。追加批次的 Rat11-20150309、20150310、20150312 缺少 BLA 事件，输入清单与排除情况见各方法 provenance。使用检测批次记录的分期文件、脑区并集伪迹掩码和记录片段，不读取 LFP 或行为时段标签。保留前后 0.75 s 连续有效 NREM 的峰值。原始观察时间按 ±50/100/150 ms 包含边界计算，0.75 s 边缘限制保证窗口内的两峰在同一有效连续段。每个方向的共现分子按脑区事件去重，另统计窗口内全部事件对。配对文件保留最大窗口内的原始事件表行号与带符号 lag，正值表示 HPC 峰在先。

各片段分别做 1000 次 BLA 循环时移。联合各片段的同一迭代构成合计零分布，固定各方向的合计分母。双脑区均有事件而时长不足以支持 30 s 最短位移的片段只进入观察统计，若存在则以同口径观察值计算 p 值。(p) 为上尾 Monte Carlo p 值，未做多重校正。绘图的阴影表示时移分布中央 95%，柱图是观察到的带符号 lag。合计按事件数加权，适合描述这一批数据，时移 p 值对应这一批记录的条件零模型。18 个 session 来自三只大鼠。

### 18 个 session 分 Pre/Post

向 `run_pooled_peak_cooccurrence(output,dataRoot)` 提供原始数据根目录即可切换至 Pre/Post 模式。读取各 session 的 `.cat.evt`，核对检测记录的每段 sleep 起止时间，并以唯一分隔前后睡眠的主 run 划分时期。每个睡眠片段仍各自生成循环位移，按原顺序消耗固定种子的随机数，再按时期汇总。因此两期逐次加总可与全段 NREM 的时移计数核对。

```sh
matlab -batch "addpath('analysis/ripple_detection'); addpath('analysis/ripple_detection/peak_cooccurrence'); run_pooled_peak_cooccurrence('result/ripple_detection/<new-run>',getenv('HC14_DATA_ROOT'))"
python3 analysis/ripple_detection/peak_cooccurrence/verify_prepost.py result/ripple_detection/<new-run> result/ripple_detection/peak_cooccurrence_18_nrem_20261212_05
python3 analysis/ripple_detection/peak_cooccurrence/plot_prepost.py result/ripple_detection/<new-run>
```

逐 session 与合计分别给出两个方向的分母、共现比例、总对数及各指标的时移均值、中央 95% 区间和单侧未校正 p 值。若某片段时长不足，时移检验使用相同的可时移片段计算观察统计量。每个 p 值比较该时期的实际共现与时移基线。两张图按 Pre/Post 分行，同一方法的同一指标共享纵轴。合计按事件计数加权。

### Buzcode 逐 session 箱线图

`python3 analysis/ripple_detection/peak_cooccurrence/plot_session_boxplots.py <Buzcode/session_summary.csv> <new-output.png>` 使用已有 Pre/Post 表。箱体为四分位间距，横线是中位数，箱须采用 1.5 倍四分位间距。每组绘制全部 18 个 session，包括箱须之外的点。横向错开用于减少遮挡，同一 session 在各组使用相同的偏移，颜色区分大鼠。
