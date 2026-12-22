# hc-14 Fig. 2c 复现流程

本代码处理 hc-14 中 Rat08 和 Rat10 的 BLA 细胞：调用 Buzcode 自动识别 Wake、NREM 和 REM，使用原始 spike 时间计算放电率，与作者 StatesFR 比较，并画出 Fig. 2c 上方两类散点图。当前支持的动物、脑区和输入格式是针对 hc-14 配置的；扩展到其他动物或数据集需要核对并补充元数据解析，不能直接认为通用于任意记录。

## 文件与调用关系

```text
run_batch.m                    批处理入口，创建新结果目录
├── batch_config.m             路径、动物、通道和 QC 配置
├── build_manifest.m           匹配 BLA 细胞，列出 session 和输入完整性
├── run_one.m                  单个 session 的分段、计数、匹配和 QC
│   ├── Buzcode SleepScoreMaster  慢波、theta 和运动指标自动分段
│   │   └── bz_GetAccelerometerMotion.m  本项目的三轴信号适配器
│   ├── compat/                部分 Buzcode 依赖的 MATLAB 兼容实现
│   └── .res / .clu            spike 时间与 cluster 标签
└── plot_batch.m               汇总绘图和相对误差摘要

resume_batch.m                  续算中断批次，输出到新目录
verify_batch.py                 独立验证细胞匹配、计数和作者数据
plot_sleep_timeline.py          汇总已保存的状态，绘制时间轴与逐段时长
rat08_bla_shanks.csv            从作者 Structures.batch 整理的 Rat08 BLA 映射
```

当前项目里 `analysis/fig2c_statesfr.py` 是仅用作者 StatesFR 绘图的独立脚本，与本批处理互不依赖。

`score_sessions.m` 提供不计算放电率的独立分期入口，默认 session 配置在 `batch_config.m`，也可通过 `HC14_SLEEP_SESSIONS` 指定逗号分隔的 session。Rat11 默认使用 XML 海马第 17–20 组的首个接触点并核对采集配置的 Hippo Left 列表；由于缺失 Rat11 的作者代表通道表，该选择是替代方案。Rat11 暂定零起始 160–162 为运动通道：采样检查显示其 run 阶段的波动大于 sleep 阶段，但通道身份未经独立确认。设置前述三个路径后运行 `matlab -batch "addpath('analysis/fig2c_batch'); score_sessions"`，结果包含逐秒状态、按 session 的 QC、评分中间文件和运行配置。此入口已在三个 Rat11 session 上运行；不应把粗略 QC 通过解释成分期已验证。

## 环境和输入

- MATLAB R2025a，Signal Processing、Statistics and Machine Learning、DSP System 工具箱。
- Buzcode：<https://github.com/buzsakilab/buzcode>，使用提交 `e615663b2b100782d1f378580f6d7aaa35c12937`；请在持久目录中自行安装，Buzcode 及其依赖和许可不包含在本目录中。
- hc-14 原始数据根目录包含 `Rat08/` 和 `Rat10/`，每个 session 子目录包含同名 `.lfp`、`.xml`、`.cat.evt`，以及每条 BLA shank 的 `.res.N` 和 `.clu.N`。原始数据只读。
- info 根目录包含 `Rat08-Info/` 和 `Rat10-Info/`。需要相应 `RatXX-StatesFR.mat`、`RatXX-SpikeParameters.mat`、`ShankChannels.mat`；Rat08 使用 `sessions.mat` 和随代码提供的 BLA 映射，Rat10 使用 `Rat10-SessionList` 和 `Structures/BLA.mat`。Rat08 映射的原始依据是作者 `Batch-Files/Structures.batch` 和 `StructureMapping.ods`。
- 独立验证需要 Python 3 和 NumPy、SciPy。

建议保留 `项目根目录/analysis/fig2c_batch/` 结构：默认输出路径由此推导到项目根目录的 `result/`。若自行指定输出目录，仍应使用一个不存在的新目录。代码中的 LFP 暂存使用 Java 创建符号链接，运行环境须支持符号链接。

## 运行

在项目根目录可先执行 `source analysis/hc14_paths.env`，为当前终端设置 `HC14_DATA_ROOT` 和 `HC14_INFO_ROOT`；Buzcode 路径仍须单独配置：

```sh
source analysis/hc14_paths.env
HC14_BUZCODE_ROOT=/path/to/buzcode \
matlab -batch "addpath('analysis/fig2c_batch'); run_batch"
```

每次运行创建带时间戳的目录，不覆盖已有结果。也可在 MATLAB 中调用 `run_batch('/path/to/new-output')` 指定不存在的输出目录。中断后重新连接数据，在相同环境变量下调用：

```matlab
addpath('analysis/fig2c_batch');
resume_batch('/path/to/previous-run');
```

续算复制已完成 session 的结果，并在 XML、通道和状态索引核对通过后复用保存的中断评分；新结果独立保存。完成后独立验证：

```sh
python3 analysis/fig2c_batch/verify_batch.py result/<run> \
  --data-root /path/to/hc-14 --info-root /path/to/info-parent
```

验证脚本目前假定 spike 采样率为 20 kHz，适用于已检查的六个 session；其他记录必须先核对 XML 采样率，并在需要时扩展验证脚本。

使用已有 `sessions/*/states_1s.csv` 绘制所有 session 的状态时间轴，并导出 REM/NREM 逐段时长表（需要 Python 3 和 Matplotlib，不重新评分）：

```sh
python3 analysis/fig2c_batch/plot_sleep_timeline.py --run result/<run>
```

可选 `--output /path/to/new-output` 指定不存在的输出目录，`--window-minutes` 指定详细图每行的时长（默认 10 分钟）。总览中每条横线是一个独立记录，横轴为自该记录开始后的时间；详细 PDF 的每个标签是完整连续时段的秒数，跨行时只在开始处标注一次。CSV 保留每段的精确起止时间，使用左闭右开区间。图中都是未经独立验证的自动候选状态。

仅用已有逐细胞表重新画图，在 MATLAB 中创建一个新的空输出目录后运行：

```matlab
addpath('analysis/fig2c_batch');
T = readtable('/path/to/qc_pass_cells.csv');
plot_batch(T, '/path/to/new-output');
```

## 计算与结果

1. `build_manifest` 按 session/shank 从脑区映射和 StatesFR 中选择 BLA 细胞，检查数据完整性。
2. `run_one` 从 XML 和 ShankChannels 获取采样率和候选海马通道；`batch_config` 中的加速度通道为零起始索引。Buzcode 在候选通道中选择慢波、theta 通道，并结合运动指标自动分类整个记录。
3. `.cat.evt` 的 run/sleep 时段用于粗略质量检查；它们不是 REM/NREM 真值。状态对应 1 秒区间，边界采用 `[start,end)`；`.res` 的 spike 时间与 `.clu` 的 cluster 标签匹配后，按状态计数，放电率 = spike 数 / 状态总秒数。此处计算使用整个记录中各自动状态，而非仅使用 sleep epoch。
4. 通过 session/shank/cluster 关联作者分类和 StatesFR。绘图包含通过粗略 QC 的 session，显示同一批细胞的作者结果与重算结果。

主要输出：`session_inventory.csv`（输入清单）、`session_status.csv`（运行状态）、`all_computed_cells.csv`（全部已计算细胞）、`qc_pass_cells.csv`（绘图细胞）、`fig2c_author_vs_recomputed.png/.pdf`（图）、`figure_summary.json` 和 `run_summary.json`。每个 session 下保存 `states_1s.csv`、`cell_rates.csv`、`qc.json` 及评分中间产物；失败时记录错误。

## 配置和扩展

`batch_config.m` 集中设置数据路径环境变量、分析动物、QC 阈值、Buzcode 版本和各动物的加速度通道及海马候选 shank。Rat08 为加速度通道 160–162、海马 shank 1–4；Rat10 为 166–168、17–20。每条候选 shank 的代表通道取自 `ShankChannels.mat`。扩展其他动物时，除新增配置外，还必须检查 XML、输入格式和脑区映射，并在 `build_manifest.m` 实现其 session 和 BLA 元数据读取；绘图摘要和独立验证脚本也需相应扩展。不能把当前通道配置直接套到其他动物。

## 方法限制

`bz_GetAccelerometerMotion.m` 是本项目编写的适配器，不是作者提供的函数：每 0.5 秒计算三轴原始 ADC 值的方差之和，再取 `log1p`。它未经物理单位校准，且变换是在第一个试点的 run 阶段检查后选定的，尚无独立验证。自动状态没有作者逐段标签或人工标注作为真值；放电率相近不能证明状态边界正确。

run 阶段 Wake 占比至少 0.8 且 run 运动中位数高于 sleep，是排查明显错误的经验性筛选，不是状态准确率。Buzcode 原始诊断绘图可能在状态保存后报错；仅在该特定错误下记录异常并读取保存结果，校验 IDX 和 intervals 一致后继续，此时 Buzcode 后续 `StatesToEpisodes` 没有运行。`compat/` 是本地兼容实现；详细结果、阈值和实际通道请查看对应 session 的 `qc.json`。

## 逐 session 的睡眠分期通道与统一结果

`score_sessions.m` 的睡眠分期通道现在由 `sleep_session_channels.csv` 按 session 配置；修改 session 时调整该表并使用 `HC14_SLEEP_SESSIONS` 选择运行对象。表中 shank 编号为 1 起始，LFP / 运动通道编号为 0 起始。`resolve_sleep_channels.m` 对每个 session 读取 XML 的 shank 分组、采集 INI 的海马标签，并在有 `ShankChannels.mat` 时核对作者代表通道；有作者 session 级海马映射时也核对其 shank。缺少作者表的 Rat11 使用对应 XML 组首通道作为代理。任一核对不通过即停止该 session。配置中的运动通道是候选，身份尚未独立验证；QC 里的 run/sleep 运动信号及 run 清醒比例只用于发现明显异常，不能证明分期正确。该修改只影响 `score_sessions.m`；原 Fig. 2c 批处理 `run_one.m` 仍使用各动物的旧 profile。

`assemble_sleep_states.m` 从 `sleep_collection_sources.csv` 中逐 session 指定的原运行目录复制 `states_1s.csv` 和 `qc.json` 到一个新建的统一集合；检查状态连续性和复制前后的 SHA-256，记录来源、质量标记与缺失情况。原评分目录中可能还有暂存中间文件和失败诊断，仍保留在原位置。运行 `matlab -batch "addpath('analysis/fig2c_batch'); assemble_sleep_states"`；也可传入不存在的输出目录。集合不是重新分期，历史 session 的通道记录和质量结论沿用其原结果。

当前统一结果为 `result/sleep_states/combined_20261218_01/`，包括 32 条自动分期及数据盘清单；其中 Rat08-20130712、20130713、20130717 未通过粗略 QC。各次运行的状态见 `result/sleep_states/README.md`。

### Buzcode 时间向量兼容与缓存重试

本项目使用固定版本的 `ClusterStates_GetMetrics.m`：`prepare_sleep_metrics_compat.m` 在每次新分期目录生成局部兼容副本，把异常时间点的忽略索引构造改为将慢波、theta 和时间向量按列对应后做逐元素逻辑运算，避免行/列隐式扩展成二维矩阵；增加等长断言，其他计算不变。它复制该版本原函数需要的私有辅助函数，生成的文件和源码快照保存在运行目录内。Rat08-20130712 的缓存能够通过原本出错的状态分类；以相同参数对 Rat08-20130711 比较，21,866 个状态标签与补丁前一致。此验证覆盖指定案例，不等于全部分期准确。

如需重试已有失败运行，可设 `HC14_SLEEP_CACHE_ROOT` 指向原运行目录，再设置 `HC14_SLEEP_SESSIONS`。入口对缓存 XML、逐 session 通道配置、LFP 原路径及已选通道进行核对，复制已保存的 `SleepScoreLFP.LFP.mat` 后复用，不覆盖原运行；运动信号仍从源 LFP 重新计算。生成的每个 session 的 QC 包含缓存来源、兼容补丁标记以及通道配置来源。
