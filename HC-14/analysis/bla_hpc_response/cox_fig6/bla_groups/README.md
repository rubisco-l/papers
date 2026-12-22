# BLA ripple 触发 HPC 响应的三组比较

本项目在 [Cox Fig. 6](../README.md) 的 i、iii、iv 读出上增加分组和组间检验。Cox 原文没有规定本分析的分组、统计窗口或抽样门槛。根据项目既有的最近峰规则，在同一连续双区干净 NREM 片段内，使用 BLA 包络峰作零点。选择包络峰可使触发和分组使用同一时钟。旧匹配放电分析按负峰判序且使用伪事件，本分析直接比较三类实际事件。

## 运行

从仓库根目录运行，先完成双区 Cox 批次。配置入口是 group_config.m，session 由引用批次的 cohort.csv 统一确定。切换批次须同步更换输出目录。用 MATLAB R2025a、Signal Processing Toolbox、Statistics and Machine Learning Toolbox。Python 仅用于独立验证和汇总作图，依赖 NumPy、SciPy、h5py、Matplotlib 和中文字体。

```sh
source analysis/hc14_paths.env
export HC14_COX_OUTPUT="$PWD/result/bla_hpc_response/cox_fig6_all_20261212_01"
export HC14_GROUP_OUTPUT="$PWD/result/bla_hpc_response/cox_bla_groups_$(date +%Y%m%d_%H%M%S)"
G=analysis/bla_hpc_response/cox_fig6/bla_groups
matlab -batch "addpath('$G','-begin'); prepare_groups; run_groups; group_stats"
python3 -B "$G/verify_groups.py" --cache > "$HC14_GROUP_OUTPUT/cache_audit.log"
python3 -B "$G/verify_groups.py" > "$HC14_GROUP_OUTPUT/verification.log"
python3 -B "$G/plot_groups.py"
cp "$G/README.md" "$HC14_GROUP_OUTPUT/METHODS.md"
```

prepare_groups 读取原始 LFP，复用 cox_input 和 cox_prepare。逐条比对重建的干净时间轴、两脑区峰值与参考批次。run_groups 可在 prepare_groups 启动后以另一个 MATLAB 进程运行，等待每个准备文件原子写入后再计算。group_stats 在前两步均完成后运行。不要混用不同参数的检查点。验证结束后可清理该次运行的 _work 目录，常规验证和重画图仍可从 events、maps 和汇总表完成。原始信号直接验算需要在清理前运行 --cache。

## 分组

- 用参考批次所有通过双时钟完整 ±750 ms 窗检查的 BLA 事件，逐条在 1,250 Hz 原始采样点上找到同段内最近的 HPC 包络峰。HPC 事件只需本身完整位于该干净片段，不额外要求以其为中心的 ±750 ms 窗，以免在 BLA 窗边界误判孤立。
- 以 HPC 时间减 BLA 时间定义时差。绝对时差 ≤50 ms（最多 62 个采样点，即 49.6 ms）内无邻峰为 isolated，正时差为 BLA_first，负时差为 HPC_first。同点或异侧等距最近峰标记 ambiguous，单列计数。每个 BLA 事件仅计一次，同一 HPC 峰允许对应多个 BLA 事件。
- events/ 记录原事件序号、原始峰和包络峰、候选数、最近峰及分组。trough_group 在同一候选集合内改用负峰，供检查判序敏感性。任一组名只表示时间先后，孤立仅限此检测窗。

## 读出与控制

- ERP 为 0.3 Hz 高通、1 kHz 重采样的 HPC 单触点信号，逐试次减去整段 ±750 ms 均值，再取平均。由于不同触点的极性和幅度可变，主比较取每次抽样所得 ERP 在 ±100 ms 的均方根后对抽样求均值，单位 ADC。它与先平均 200 条波形再取均方根不同。全记录补充比较使用带符号的窗内均值。
- 复用 cox_wavelets，每个干净片段镜像延拓 5 秒，50 个 Morlet 中心频率覆盖 0.5–200 Hz，计算后以 250 Hz 保存，按最近时间点提取 −748 至 +748 ms。功率为每个频点按整段干净 NREM 标准化的平方模，ITPC 为跨事件单位相位向量均值的模。高频相位受约 2 ms 的网格舍入和峰时抖动影响。没有对三个组各自减去不同伪事件基线。
- maps/ 内含全部事件的 erp、power、itpc、ppc，以及对应等量抽样均值 erp_equal、power_equal、itpc_equal，第一维是孤立、BLA 领先、HPC 领先。draws 是 1 起始的 events 表行序号，维度为每组事件数 × 200 次抽样 × 三组。每次在每组中无放回抽至该 session 的最小组数，各读出共享抽样。ITPC 先在单次抽样内取模，再跨抽样平均。等量抽样控制组间样本量差异，但不消除 ITPC 绝对水平的有限样本偏差。单事件无法估计相位一致性。
- 三组各至少 10 条为主比较。五个主指标取 ±100 ms 内 ERP 均方根、2–8 Hz 和 100–200 Hz 各自的功率与 ITPC。时频指标先按频点和时间点等权平均。补充指标为全部试次的低、高频 PPC = (n × ITPC² − 1)/(n − 1)，以及高频功率后窗减前窗，取可用网格 4–48 ms 与 −48 至 −4 ms。高频功率的时序差异部分由分组规则决定。
- 每只鼠内先等权平均符合条件的 session，再对各鼠等权。以鼠为区组的精确 Friedman 检验枚举每个区组内六种排名排列，用二维卷积合并精确分布。两两比较对每只鼠的组内差做双侧精确符号翻转，统计量为差值均值的绝对值。3 只鼠的配对检验最小双侧 P 为 0.25。另列 session 为区组的相同检验，仅探索，不能消除同鼠相关性。200 次抽样不作为独立重复。
- omnibus.csv 和 pairwise.csv 中 p 为原始 P，holm 为多重校正 P。主指标的 5 个总体检验与 15 个两两检验分别校正，补充指标分别校正 3 和 9 项。不同子集与统计单位各自校正，不在多个子集间择优。primary 为主分析，unflagged 再去除分期警告，min2、min5、min20 为门槛敏感性，all 为全部记录的 ERP 带符号均值和两频段功率，均用全部事件。差值均为 first 减 second。
- 验证覆盖重新分组、无放回抽样、全部试次 ERP、五个频点的小波提取、分组前后的合并回归、精确检验与校正。合并回归包括歧义事件，按原始试次汇总，ITPC 在复向量层面合并后再取模。输入和统计哈希见 input_sha256.csv 与 stats_sha256.csv。
