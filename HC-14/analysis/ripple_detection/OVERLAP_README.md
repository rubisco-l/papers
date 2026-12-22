# HPC–BLA 事件时间重叠

以 `matlab_analysis_config.m` 配置输入、session、基线和阈值；从项目根目录运行：

```sh
export HC14_OUTPUT_DIR="$PWD/result/<new-output-directory>"
matlab -batch "addpath('analysis/ripple_detection'); analyze_overlap"
matlab -batch "addpath('analysis/ripple_detection'); verify_overlap_matlab(getenv('HC14_OUTPUT_DIR'),'result/hpc_bla_overlap_20261120_01')"
```

输出目录必须不存在。读取已完成的双脑区检测事件，不重新处理 LFP。各 session、基线条件分别计算；先将 HPC 与 BLA 的伪迹掩码取并集，剔除任一区间与并集重叠的事件。事件按峰值落入的自动睡眠状态分类，限制同一 sleep 片段和同一状态配对；总睡眠为 NREM 和 REM 各自配对结果之和，不跨状态配对。事件 ID 是原始事件 CSV 的数据行号（从 1 开始）。

主要指标参照 Rat09：事件交集严格大于 25 ms，选择时间顺序一致、总交集最大的双向一对一配对。15 和 35 ms 是敏感性分析。HPC 条件比例为配对数除以可用 HPC 事件数，BLA 条件比例为配对数除以可用 BLA 事件数。峰值距离 ≤50、100、150 ms 的分析则以每个 HPC 事件为中心，BLA 事件允许复用；不能把它和区间一对一配对直接等同。峰值是检测器的滤波信号负谷，不是包络功率最大值。为避免浮点边界误差，阈值比较的容差为 1e-12 秒。

`summary.csv` 是每 session/状态/基线的计数及条件比例，`strata.csv` 是片段、状态层明细；`pairs_overlap25.csv` 包含主要方法的时间和原始行号，sleep 行与其 NREM/REM 行重复展示，切勿相加。`mask_exclusions.csv` 记录并集掩码额外剔除数；`provenance.json` 和哈希表保存配置、来源文件和代码哈希；MATLAB 核心版输出表格，不自动生成原 Python 版的图。验证脚本比较稀疏算法与独立稠密动态规划，并核验配对唯一性和汇总。

BLA 事件采用单个选定接触点，未经过 Rat09 分析使用的多接触点共识确认；频段 HPC 100–200 Hz、BLA 100–300 Hz。自动分期及事件的局部来源尚未独立验证，伪迹掩码和阈值属于探索性方法，没有独立 noise 对照。峰值分期在边界附近可能有误差；两脑区同掩码处理减少不对称暴露，但不能消除共同伪迹或体积传导。未计算随机重叠零模型，故不能据此判断重叠高于偶然水平或存在耦合。Rat08 和 Rat10 各 3 个 session 只来自两只动物，不能视为 6 个独立动物重复。

## 九 session MATLAB 入口（2026-11-30）

`analyze_overlap.m` 和 `shift_overlap.m` 读取 `session_manifest.csv` 中的 session 和各自 `states_file`，默认读取 `result/ripple_detection/unified_nine_sessions_20261130_01/` 的 epoch 基线。`HC14_SESSION_MANIFEST` 可替换清单，`HC14_SESSIONS` 可用逗号指定子集，`HC14_OVERLAP_RUN` 可切换输入批次；默认参数集中在 `matlab_analysis_config.m`。时移的定义及限制见 `SHIFT_README.md`。每个输出目录必须尚不存在：

```sh
export HC14_DATA_ROOT=/path/to/hc-14
export HC14_OUTPUT_DIR=/path/to/new-result/overlap
matlab -batch "addpath('analysis/ripple_detection'); analyze_overlap"
export HC14_OUTPUT_DIR=/path/to/new-result/shift
matlab -batch "addpath('analysis/ripple_detection'); shift_overlap"
python3 analysis/ripple_detection/verify_nine_coripple.py /path/to/new-result
MPLCONFIGDIR=/tmp/hc14-mpl python3 analysis/ripple_detection/report_nine_coripple.py /path/to/new-result
```

MATLAB 完成事件匹配及统计；Python 脚本独立核验结果、生成报告和图片。九个 session 来自三只动物；Rat11 的 BLA session 索引来自日期排序推断，待独立确认。每次输出包含配置及输入/代码 SHA-256，且同一目录不得覆盖。历史 `analyze_overlap.py` 和两基线结果仅用于交叉核对，不是此批主计算流程。

## 按大鼠比较 pre/post NREM 发生率

设置 `HC14_OUTPUT_DIR` 为不存在的新目录，执行 `matlab -batch "addpath('analysis/ripple_detection'); coripple_pre_post"`。默认输入 `coripple_nine_20261130_02`，可用 `HC14_CORIPPLE_SOURCE` 指向兼容的已有 co-ripple 目录；session 和动物对应取自 `HC14_SESSION_MANIFEST` 指定或默认清单。每个 session 的速率为配对数／有效 NREM 小时，先等权平均每只动物的 session，再对动物平均差做精确双侧符号翻转检验，假定动物独立且零分布对称。输出配对图、session 和动物表、检验及来源哈希；各图面板纵轴范围独立。时移零模型判断绝对重叠是否高于偶然，不是 pre/post 差异检验。

## 按大鼠绘制随机时移水平与超额率

运行 `matlab -batch "addpath('analysis/ripple_detection'); coripple_excess_pre_post"`；`HC14_OUTPUT_DIR` 指向不存在的新结果目录，`HC14_CORIPPLE_SOURCE` 可指定已有兼容 co-ripple 目录。使用各 session 的 999 次时移配对数、有效 NREM 时长分别计算实际和偶然率，差值允许为负；先计算各 session 再对每只动物的 session 等权取平均。上排绘制实际率与时移平均率，下排绘制各 session 和大鼠平均差值。各面板采用不同纵轴范围，发生率面板纵轴可从非零值开始。大鼠 Pre/Post 差值比较采用精确符号翻转，假设动物独立且零分布对称；此比较与逐 session 时移显著性检验不同。

## FMAToolbox 事件用于 co-ripple

不重新检测原始 LFP：设置 `HC14_OVERLAP_RUN` 为 `fma_unified_nine_sessions_20261203_01` 等 FMA 双脑区事件批次，按已有 MATLAB `analyze_overlap`、`shift_overlap` 运行；将 `HC14_CORIPPLE_SOURCE` 指向新的 co-ripple 结果后运行 `coripple_excess_pre_post`、`coripple_pre_post`。绘图复用 `plot_coripple_two_rows.py --input <excess-result> --output <new-directory> --title 'FMAToolbox HPC–BLA overlap: observed and shift mean'`。检测器适配版及方法差异见源检测批次，FMA–Buzcode 方法对照事件表不作为跨脑区 co-ripple 输入。
