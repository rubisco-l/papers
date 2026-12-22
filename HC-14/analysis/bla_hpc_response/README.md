# BLA 高频事件触发的背侧海马响应

使用 2026-12-03 多窗口 NREM 选通道后的 Buzcode 九 session 事件、同批通道和两脑区伪迹掩码。该分析使用检测文件中的负峰，不重新检测 ripple。读取现有自动分期、XML 和作者分类单元。两脑区的伪迹掩码取并集，每个观察窗口和时频滤窗完整落在同一连续 clean NREM 片段。Pre/Post 合并估计，匹配本身不跨片段。

Cox et al. 2020 提供跨区 ripple 锁定 LFP 的设计，Shin & Jadhav 2024 提供独立与共现分组的范例，Kajiya et al. 2025 提供 BLA 事件锁定海马单元的范例。本实现复用 HC‑14 的负峰定义和作者细胞标签，匹配规则和时频方法为本项目分析。

- 孤立组。BLA 峰前后 ±50 ms 内无海马 SWR 峰。
- BLA 领先组。同窗内最近海马 SWR 峰在 BLA 峰之后。
- 海马领先组。同窗内最近海马 SWR 峰在 BLA 峰之前。
- 同一采样点或窗内等距离异号的最近峰单独记录为歧义，三个主组均不使用。1250 Hz 下落在窗内的最大可测间隔为 49.6 ms。匹配与绘图均以候选 BLA 峰所在的连续 clean NREM 片段为单位。

伪事件从每个连续片段内的 8 ms 候选网格抽取，网格起点以固定种子随机偏移。每个伪事件距任一 BLA 峰超过 100 ms，距配对真实事件 1.5–60 s，无放回。匹配根据时间距离、事件前 500–250 ms 内海马分类单元的平滑加权 spike 计数差，以及共现组的海马 SWR 时差。事件前的计数按 25 ms 分箱，以向两端衰减的升余弦加权，审计表同时保留原始计数。硬计数对照在匹配窗口边界出现伪事件尖峰，正式分析使用平滑计数。共现组使用另一条海马 SWR，与真事件匹配符号和绝对时差所在的 10 ms 箱。孤立组也匹配无邻近已检出 SWR 的时刻。无法匹配的真实事件只进入分母和审计表，三个读出共用同一批匹配对。伪事件的 SWR 时差与真实值可能有亚箱差异。

PETH 和 SWR CCG 显示 ±500 ms、10 ms 分箱，单位分别为每单元 Hz 和每锚点每秒 SWR 数。CSV 同时给出全部分类单元、锥体细胞和中间神经元。CCG 中央空窗或尖峰受分组与匹配定义约束，可比较的描述性读出包括 ±50 ms 之外的实际与伪事件差。LFP 使用所选海马检测通道。Hann 短时傅里叶谱低段使用约 250 ms 窗，高段使用约 64 ms 窗，中心间隔约 10 ms。频率范围约 5–249 Hz，约 36 Hz 处切换窗口。时频图展示真实与伪事件平均功率的比值，图中颜色限制在 ±4 dB，CSV 保留全值。每只大鼠同组有匹配对的 session 等权，时频汇总等权平均各 session 的 dB。跨 session 单元计数为各 session 计数之和。

第一轮是描述性比较。±50 ms 主读出包含事件之前和之后，支持事件锁定关联。BLA 候选 HFO 的局部生理来源、自动 NREM 分期和 Rat11 的 BLA 映射仍待独立验证。

## 代码目录

- [`shared/`](shared/) 保存事件分组、伪事件匹配和共用的计数函数。
- [`spike_peth/`](spike_peth/) 计算匹配窗口的海马单元放电率。
- [`lfp_time_frequency/`](lfp_time_frequency/) 计算海马 LFP 的事件对齐功率。
- [`swr_ccg/`](swr_ccg/) 计算匹配窗口的海马 SWR 发生率。
- [`unit_modulation/`](unit_modulation/) 分析配对事件的逐单元峰前后放电差。
- [`spike_glm/`](spike_glm/) 比较加入 BLA 事件时序前后的留出区间海马 spike 计数预测。
- [`bla_event_features/`](bla_event_features/) 分析 BLA 事件特征与匹配放电差之间的关系。
- 本目录保留统一入口、配置、汇总绘图及独立核验脚本。新增方法各建一个子目录，复用 `shared/` 的事件处理，在统一入口加载其目录。

## 运行

从项目根目录执行。MATLAB 是核心分析入口。环境变量可覆盖输入检测目录、manifest 或 session 列表。

```sh
source analysis/hc14_paths.env
export HC14_OUTPUT_DIR="$PWD/result/bla_hpc_response/<new-run>"
matlab -batch "addpath('analysis/bla_hpc_response'); run_bla_hpc_response"
python3 analysis/bla_hpc_response/verify_bla_hpc_response.py "$HC14_OUTPUT_DIR"
```

主要文件包括 session 和大鼠的标量汇总、分组和匹配审计、clean NREM 区间、PETH/CCG 与时频 CSV、每个 session 和大鼠的图、LFP 文件元数据、输入和 MATLAB 代码哈希、运行配置及日志。独立验算需 NumPy 和 SciPy，重算分组、匹配约束、PETH/CCG、指定频率的原始 LFP 功率和大鼠等权汇总。

## 放电与事件特征的追加分析

从项目根目录运行。默认使用正式第一轮的同一份逐事件配对和 clean NREM 表，以及同批 BLA 事件谱峰。可以用 `HC14_MATCHED_ROOT`、`HC14_BLA_SPECTRUM` 和 `HC14_SESSIONS` 指定输入和 session。输出按三个方法目录存放。

```sh
source analysis/hc14_paths.env
export HC14_OUTPUT_DIR="$PWD/result/bla_hpc_response/<new-followup-run>"
matlab -batch "addpath('analysis/bla_hpc_response'); run_bla_hpc_followup"
python3 analysis/bla_hpc_response/verify_bla_hpc_followup.py "$HC14_OUTPUT_DIR"
```

逐单元分析计算 0–50 ms 和 −50–0 ms 的放电率差，再减匹配伪事件的同一差值。作者分类区分推定锥体细胞和中间神经元。每只鼠内各 session 的单元均值等权。单元数为各 session 中观察单元的汇总。

Poisson GLM 在 clean NREM 的 20 ms 时间箱上建模背侧海马分类单元的总 spike 数。对照模型含近期 spike 计数、海马 SWR 和检测时段指标，完整模型另加 BLA 时序项。120 s 连续时间块分为五折，边界留出历史窗口。仅使用时间箱起始及以前事件的模型用于预测比较；包含峰前后滞后的模型用于描述事件邻近关联。报告留出 Poisson 对数似然增益。连续 LFP 慢波相位、呼吸和运动未作为模型协变量。

特征分析以匹配对的海马群体变化为响应。分别估计 BLA 检测归一化峰值、持续时间、既有 250 ms 原始 LFP 谱峰及局部分类单元参与比例的斜率。每个特征及响应先减去同一连续 clean NREM 片段的均值，斜率单位为片段内特征每 1 SD 所对应的 Hz/单元。频率估计剔除接近 50 Hz 谐波的事件；谱峰来自全 250 ms 窗。少于 30 对或片段内无变异时不估计斜率。各指标为描述性，动物内的 session 等权。

## 八项顺序分析

八种方法各有独立代码目录和编号结果目录。共同输入来自正式第一轮的匹配事件、同批检测以及相同的 clean NREM 分段。默认处理清单的九个 session。`run_bla_hpc_series` 可接受单项编号或连续范围，按编号写完并检查每一项，再打开下一项。继续未完成的编号时使用同一结果根目录。

```sh
source analysis/hc14_paths.env
export HC14_OUTPUT_DIR="$PWD/result/bla_hpc_response/<new-series>"
matlab -batch "addpath('analysis/bla_hpc_response'); run_bla_hpc_series"
python3 analysis/bla_hpc_response/verify_bla_hpc_series.py "$HC14_OUTPUT_DIR"/0*/
python3 analysis/bla_hpc_response/write_bla_hpc_series_reports.py "$HC14_OUTPUT_DIR"
```

各结果目录统一包含 `sessions.csv`、`rats.csv`、`overview.png`、`report.md`、`provenance.json`、`run.log` 和验证记录。逐事件、逐片段、波形和筛查表随方法单独保存。最上层 `summary.md` 汇总各项主指标、逐鼠效应和有效分母。具备输入但未通过质量检查的 session 会保留排除原因。

第一、二、三项的放电主读出均为推定锥体细胞在 BLA 锚点左右各 50 ms 的匹配前后差。第一项的新版对照专用于孤立事件，使用固定候选网格、同一段 NREM 和平滑加权事件前放电。配对会随孤立窗和对齐定义变化。第四项的伪事件匹配只使用过去的 SWR 历史和放电，实际和伪事件都有至少 200 ms 连续观测时间。第五项同时保留同层电压读出和同样时间窗内的单元招募差值。

相位分析使用同 shank 的双极 BLA 导联。循环数、功率比与最低 spike 数用于筛查；PPC 计算仅使用来自不同事件的 spike 对。Assembly 模板用行为期 PCA 生成，去掉自细胞项，保留留出行为段共活动仍为正的模式。Replay 使用留出行为段检验位置解码质量，睡眠期间只对达到活跃单元数及长度门槛的匹配 SWR 做时间箱置换。Replay 的空间位置由已对齐的 `.whl` 与主跑动时段确定。上述步骤的门槛集中在 `config_bla_hpc_series.m`。

## Cox Fig. 6 双向时频分析

[cox_fig6](cox_fig6/README.md) 使用联合清单内全部双区 session 的 ripple 和干净 NREM LFP，顺序运行原文的 ERP、Welch 频谱、Morlet 功率、ITPC 和 dPAC。每项分别输出 BLA→海马及海马→BLA 的逐 session 和逐鼠表。
