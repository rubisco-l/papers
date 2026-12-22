# Fig. 3a–b：作者中间数据重绘

`replot.py` 从已解压的 AllRats-Variables 目录（或原始压缩包）读取 AllRats-EVcontribs.mat 的逐对相关系数及细胞索引，重建海马–BLA 锥体细胞相关矩阵，并按作者 EV 公式计算单 session EV/REV。列顺序和身份索引参见作者 ExplainedVariance_PooledCorr.m；EV 公式参见 ExplainedVariance_Ultimate.m。这里使用作者已经计算的结果，并非独立从 spike 和睡眠标注复算。默认 Rat08 session index 2 是可复现示例，尚未证实为论文示例；细胞排序和色阶也可能不同。

运行（Python 需 numpy、scipy、matplotlib）：

```
source analysis/hc14_paths.env
python3 analysis/fig3/replot.py --data-root "$HC14_DATA_ROOT" --rat 8 --session 2
```

每次生成新的 result 目录，保存图、矩阵和含原始路径、身份、参数、相关系数及 Git 版本的摘要。脚本检查细胞对完整性和重复，三个矩阵相关系数分别使用对应两时段均有限的细胞对，与作者代码一致。自编代码是对作者输出的读取和绘图适配，不是作者或 Buzcode 原始实现。独立验证需要作者睡眠逐段标注及相应原始 session；论文示例 session 仍需确认。

## 从 spike 重算（自动睡眠分段）

`from_spikes.py` 读取原始 `.res/.clu` 和 XML 采样率，按 50 ms 统计 spike，重算海马–BLA 锥体细胞的 Pearson 相关矩阵及 EV/REV。细胞身份来自作者的逐对索引，因此分析并非完全独立于作者标注；对照相关矩阵也来自该汇总文件。预处理、分箱、稀疏相关计算和绘图是本项目的 Python 实现，并非 Buzcode 或作者原函数。Pearson 相关是用稀疏矩阵计算的标准相关系数；按两时段分别剔除非有限值后计算矩阵之间的相关系数，参照作者 ExplainedVariance_Ultimate.m。

睡眠分期复用 Fig. 2c 流程输出的 Buzcode 自动状态；与 `.cat.evt` 的睡眠区间相交，并将训练后连续睡眠子记录合并。run 使用首次训练前睡眠后的第一个 run。作者的人工 `States.mat` 和作者用于调用 EV 函数的 pre/post 参数尚未找到；故不能宣称精确复现论文状态边界。分箱采用左闭右开及中心点筛选，尚未和作者 FMAToolbox SpikeTrain 的边界规则核实。状态每 1 秒分辨率，自动分段尚无人工真值验证。Rat10-20140619 只有 5 个 BLA 锥体细胞，不满足论文群体 EV 分析每个结构至少 6 个细胞的门槛，本图仅供检查。

运行（依赖 numpy、scipy、matplotlib；六次分别设置动物和 session 序号）：

```
source analysis/hc14_paths.env
python3 analysis/fig3/from_spikes.py --data-root "$HC14_DATA_ROOT" --rat 8 --session 2
```

默认状态路径指向项目内 Fig. 2c 的 `fig2c_resumed_20261118_101058/sessions`；可用 `--states-root` 指向同格式目录。每次运行创建单独目录，保存图、数值矩阵、事件边界、50 ms bin 数、细胞数和逐时段与作者相关矩阵的配对比较。作者 run 相关矩阵对五个 session 的相似度很高；Rat10-20140622 的相似度较低，且作者 run 矩阵有 29 个缺失对，原因尚未解决。所有结果须视为探索性复算。

## 六个 session 的 NREM 和 REM 配对图

在 `from_spikes.py` 添加 `--state rem`，使用相同的 spike、细胞身份、run 区间与 50 ms 分箱，分别计算训练前后 REM 相关矩阵、EV 和 REV；`--state nrem` 为默认值。REM 训练前后各需超过 180 秒，基于已有 Buzcode 自动状态，而非作者人工标注。各 session 的作者 REM 中间结果、匹配差异和状态时长保存在对应 summary 中。

运行 `python3 analysis/fig3/plot_paired_sessions.py` 读取六个指定的 NREM 和 REM `summary.json`，在同一图中显示 EV（橙色）和 REV（黑色）箱线图、红色中位数、逐 session 点和配对连线，以及各状态下双侧配对 Wilcoxon 检验的精确 P 值。可通过 `--nrem ... --rem ...` 指定其他成对结果。须为 1.5 倍 IQR 内最远观测值，所有 session 显示为点；论文图注未指定阈值，该阈值为本流程约定。图、逐 session 数值、统计与输入来源保存到新 result 目录。

两种睡眠状态中的六个 session 均来自两只动物，因此 session 级统计仅作探索。对 Rat10-20140619，本流程按用户要求保留该 session，但其 BLA 锥体细胞数量为 5，不满足论文群体分析的每脑区至少 6 细胞标准。作者的 REM/NREM 状态人工标注目前不可用；相关的分段、分箱限制同上。

## Fig. 3c：累计 NREM 时间窗口

`from_spikes.py --state nrem --windows --data-root /path/to/hc-14 --rat 8 --session 1` 从 spike 重算训练前 NREM 和 run 相关矩阵，并将训练后 NREM bins 按时间顺序拼接，取前三个各 24,000 个 50 ms bins 的窗口；这代表累计 NREM 的 0–20、20–40、40–60 分钟，而非真实时钟连续时间。每个 session 的 summary 保存窗口首末 bin 位置、细胞数、筛选依据和 EV/REV，矩阵保存于 `matrices.npz`。此入口要求累计训练后 NREM 至少 60 分钟。

六次运行后，`plot_windows.py` 默认读取本次指定的六个 summary，也可传入其他 summary 路径。它依次筛选每脑区至少 1 条 shank 和 6 个锥体细胞，以及首窗口 EV > REV；图只显示通过筛选的 session，CSV 保留所有 session、三个窗口和筛选记录。各窗口显示双侧精确配对 Wilcoxon P 值、各 session 点与配对线；须使用 1.5 IQR。首窗口的筛选基于检验方向，因此首窗口 P 值有选择偏倚，不能当作未经选择的验证性检验；且 session 嵌套于两只动物中。自动状态、时间分箱与作者标注差异同前。
