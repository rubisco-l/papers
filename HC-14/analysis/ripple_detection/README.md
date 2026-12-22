# HPC / BLA ripple 工作流程

当前主方案使用 MATLAB 和项目维护的 Buzcode 兼容检测器：每个 sleep **记录片段**分别以整段排除伪迹后的数据为基线。记录片段中可能有 Wake；事件按自动睡眠分期汇总时，仅将 NREM 和 REM 合并为总睡眠。

HPC 检测带为 100–200 Hz，BLA 检测带为 100–300 Hz。BLA 高频事件尚未通过局部来源、多接触点共识或独立生理真值验证；事件计数不应直接视为已确认的 BLA ripple 数。

## 处理顺序

1. **准备输入与睡眠分期。** 读取每个 session 的 `.lfp`、`.xml`、`.cat.evt` 及已有 `states_1s.csv`。状态文件须包含连续的 `start_s,end_s,buz_state` 列，NREM=3、REM=5、Wake=1；可由 `analysis/fig2c_batch/score_sessions.m` 调用 Buzcode `SleepScoreMaster` 生成，自动分期需要人工检查。作者 `.rip.evt` 只用于可选的结果比较。
2. **分别选择脑区通道。** 从已配置的 HPC 和 BLA 候选 shank 的未跳过接触点中，在第一段 sleep 记录中央 120 秒使用 `bz_GetBestRippleChan` 的 140–180 Hz 均值／中位数 RMS 评分。每脑区第一名为检测通道，第二名用于该脑区的跳变掩码。评分可能受伪迹、候选数和电极位置影响；同一 shank 的两个接触点不一定独立。主流程不以作者事件标签数字选通道。
3. **分别标记伪迹。** 两条所选通道在相邻采样间同一时刻均出现大于 1000 ADC 的跳变时，在其前后各排除 1 秒，合并重叠区间。两个脑区分别建立掩码，既不保证清除所有伪迹，也可能排除真实信号。
4. **按记录片段和脑区检测。** 各片段分别使用整段排除本脑区掩码的信号估计均值和 SD；Buzcode 兼容检测器采用 1/4 SD 低／高阈值、30 ms 合并间隔、20–130 ms 持续时间。检测时没有使用独立 noise 对照；与掩码重叠的候选从最终事件中排除。参数与掩码规则是项目工作方案，不是作者已确认的完整原始参数。
5. **分期统计与核对。** 按事件负峰时间分配状态，输出 sleep（NREM+REM）、NREM、REM 的事件数和事件率。分母为相应状态在 sleep 记录段内的完整时间，**未扣除掩码时间**；零时长状态的速率记为 NaN。作者事件可按同一片段、同一状态和 ±50 ms 峰值差进行一对一比较；作者标注不是生理真值。
6. **按需进行跨脑区分析。** `analyze_overlap.m` 和 `shift_overlap.m` 可对已保存事件做时间重叠和随机时移对照；请先检查其配置所指向的输入批次及其专门说明。二者不证明直接连接或因果关系。

## 运行主流程

主入口 `run_unified` 根据 [session_manifest.csv](session_manifest.csv) 读取任意已配置的 session，不在主代码中按鼠号写死。表中每行依次填写 session 名、数据根目录下的动物目录名、两个脑区的候选 shank（1 起始，以分号分隔）、状态文件和映射依据。状态文件可写项目根目录相对路径或绝对路径；也可用 `HC14_STATES_ROOT` 为所有行指定同一个状态目录。新增 session 需要有兼容的 LFP/XML/事件格式、1250 Hz 采样率、有效脑区映射和分期文件；不能仅凭 session 名推断解剖位置。默认九个 session，`HC14_SESSIONS` 选择子集；`HC14_SESSION_MANIFEST` 可指定另一份配置表。

Rat11 的 HPC 候选 shank 17–20 与 `.ini` 中 Hippo Left 标签及 XML 接触点交叉核对。Rat11 BLA 候选来自 `Rat11-Info/Structures.txt` 的 BLA 段，第 11、12、14 行组对应三个目标 session：编号根据 `hc-14/filelist.txt` 中全部 22 个 Rat11 session 的日期排序推断，尚未找到作者明确的 session 编号清单，需进一步核实；它不是依据 Amygdala 标签直接推断 BLA。映射和选通道是两个步骤，后者仍采用本项目一致的自动评分。
在项目根目录设置路径后运行（路径是示例）：

执行 `source analysis/hc14_paths.env` 设置数据和信息根目录；其余依赖仍须单独设置。

```sh
source analysis/hc14_paths.env
export HC14_BUZCODE_ROOT=/path/to/buzcode_minimal
export HC14_SELECTOR_ROOT=/path/to/selector-vendor
export HC14_OUTPUT_DIR="$PWD/result/ripple_detection/<new-run>"
# 可选：只运行配置表中的一个或多个 session
export HC14_SESSIONS=Rat08-20130708,Rat10-20140622
# 可选：使用其他自动或人工审核后的 states_1s.csv 根目录
# export HC14_STATES_ROOT=/path/to/sessions
matlab -batch "addpath('analysis/ripple_detection'); run_unified"
```

`HC14_OUTPUT_DIR` 必须指向尚不存在的目录。`unified_config.m` 集中配置默认 session、路径和参数。默认只运行 `epoch`（整段排伪迹）基线；若专门做敏感性对照，可设置 `HC14_BASELINES=epoch,sleep`。这里的 `sleep` 基线是自动 REM+NREM 排伪迹，不是纯 NREM。两个基线使用同一检测流程和通道，但只应将 `epoch` 当作当前主方案。

九个 session 的多窗口 NREM 分析通过 `HC14_SELECTION_DIR` 读取同一份通道表，供两种检测器共用。在使用 `run_unified` 前设置该变量。窗口规则、选通道入口和旧结果对照见 [选通道说明](channel_selection/README.md)。

如需运行 FMAToolbox 对照，在相同配置下增加：

```sh
export HC14_DETECTOR=fmatoolbox
export HC14_FMAT_ROOT=/path/to/FMAToolbox
# HC14_OUTPUT_DIR 必须换成新的目录，再运行 run_unified
```

默认 `HC14_DETECTOR=buzcode`。FMAToolbox 分支沿用相同选通道、脑区掩码、样本基线、滤波、频段、阈值及分期统计；运行时从官方 `FindRipples.m` 生成仅新增基线逻辑掩码的适配版本，并在合成波形的连续基线上与原函数逐事件比较。官方函数的事件合并和时长规则仍可能与 Buzcode 不同；该适配版不能称为未经修改的官方函数。两者同样采用滤波信号负峰作为事件时刻。

主流程完成后自动生成 `summary/`、`verification.csv` 和来源记录。LFP 原始文件保持只读；大文件仅记录路径、大小和修改时间，不计算哈希。

例如，对其中一个 session 抽取波形预览（输出必须是另一个新目录）：

```sh
matlab -batch "addpath('analysis/ripple_detection'); plot_unified_examples(getenv('HC14_OUTPUT_DIR'),'result/ripple_detection/<new-examples>','Rat08-20130708',[],[],5)"
```

预览按时间均匀选取各脑区 NREM 和 REM 事件，每种最多 5 个；局部补边滤波仅供显示，与全片段检测滤波不完全相同。图和样本不是随机样本，不能用来推断事件形态比例。非默认分期或数据位置可分别传入第 4、5 个参数。

## 输出与核心函数

- `HPC_channel_selection.csv`、`BLA_channel_selection.csv`：全部候选的评分、原始幅度、跳变和数字边界指标。
- `HPC_artifact_intervals.csv`、`BLA_artifact_intervals.csv`：各自脑区的伪迹区间。
- `HPC_epoch_candidates.csv`、`BLA_epoch_candidates.csv`：检测后但未剔除与伪迹重叠事件的候选；对应 `*_epoch_events.csv` 是最终事件。`peak_s` 是滤波信号负峰，不是功率最大时刻。
- `*_parameters.json`、`detection_provenance.json`、`detection_provenance_sha256.csv`：通道、参数、每片段诊断、代码与小型输入文件哈希；`matlab.log` 保存运行日志。
- `summary/epoch_sleep_summary.csv`、`summary/epoch_nrem_summary.csv`、`summary/epoch_rem_summary.csv`：两脑区每个 session 的状态时长、事件数及事件／小时。
- `summary/author_hpc_comparison.csv`：作者文件存在时按状态匹配的 HPC 事件；不存在时 `author_available=false`，匹配数留空。`summary/summary_provenance.json` 记录汇总来源。
- `verification.csv`：检查候选／最终事件分区、通道分数排名、伪迹重叠、事件时序和状态计数。

代码入口与职责：

| 函数 | 作用 |
|---|---|
| `unified_config.m`、`session_manifest.csv` | 集中配置路径、session、脑区候选、状态文件、频段、阈值与基线 |
| `run_unified.m` | 分脑区选通道、建立掩码、调用检测并组织输出 |
| `analysis/fig4c/compat/bz_FindRipples_cleanmask.m` | Buzcode 检测器的项目兼容版，非未经修改的官方函数 |
| `summarize_unified_matlab.m` | 自动分期汇总、每小时事件率及可选作者对照 |
| `verify_unified_matlab.m` | 检查选通道、掩码、事件分区和状态计数 |
| `verify_unified_regression.m` | 与既有批次逐项比较选通道、掩码、事件和状态汇总 |
| `plot_unified_examples.m` | 生成两脑区、NREM/REM 的少量原始与滤波波形，供人工检查 |
| `analysis_provenance.m`、`file_sha256.m` | 记录配置、版本及小文件哈希 |

## 历史对照和验证

`compare_buzcode_three_baselines.m`、`compare_rat11_three_baselines.m` 等脚本保留用于复现 Buzcode／FMAToolbox、不同基线及作者事件的既有对照；Python 脚本只用于既有独立交叉验证或辅助绘图，不是主分析依赖。FMAToolbox 作为作者方法对照保留，不是当前主检测器。不要将作者标签数字直接解释为已确认的零起始检测通道；它在过往对照中只是待核实假设。

现有结果位置及分析目的见 `result/ripple_detection/README.md`。整理和删除记录见本目录 `CLEANUP.md`；更早的脚本内容可从 Git 历史查看。

### 2026-12-11 补跑批次

使用 `HC14_SESSION_MANIFEST=analysis/ripple_detection/session_manifest_20261211.csv` 选取补跑的十二个 session。该清单逐 session 指定解剖 shank 和 `combined_20261211_03` 分期。先运行 `channel_selection/select_nrem_windows` 生成通道表，然后为两种检测器设置同一个 `HC14_SELECTION_DIR`、各自的 `HC14_OUTPUT_DIR`，分别调用 `run_unified`。两步共用 XML 触点及 `.cat.evt` 睡眠记录区间解析。通道数从 XML 读取，60 秒选通道规则继续使用已验证的 1250 Hz 评分。

HPC shank 来自分期的逐 session 通道清单。Rat08 的 BLA shank 取自 Fig. 2c 映射表，Rat10 取自 `Structures/BLA.mat`，Rat11 取自 `Structures.txt` 的 BLA 段。有作者索引的行通过 `AllRats-Variables/sessionindexing.mat` 核对日期。Rat11 的 03-09 不在该索引，03-10 和 03-12 的索引没有 BLA 条目，三个 session 的 BLA 字段显式为 `unavailable`。这三个 session 保留 HPC 输出，沿用相同格式的汇总以 NaN 表示 BLA 未检测。Rat08-20130712 保留最新分期的 QC 警告。

两种检测完成后，在 FMAToolbox 配置下调用 `compare_unified_detectors(fmaRun,buzRun,buzRun)`，检查通道表、伪迹区间和逐状态配对。

外置盘读取较慢时，可以用相同清单和通道表调用 `cache_selected_lfp(cacheDir)`，顺序读取原始记录并将所选 int16 触点按 epoch 缓存在临时本地目录。两种检测共用 `HC14_LFP_CACHE`，入口会核对原 LFP 的文件元数据、epoch 和触点顺序。每个正式输出仍记录原 LFP 路径。缓存是临时可重建的读取副本。
