# HC-14 Fig. 1 跑动行为

以 Girardeau、Inema 和 Buzsáki（2017）的 Fig. 1 为参照，分析线性轨道上的逐圈行为和无气流测试中的记忆表现。[原论文](https://doi.org/10.1038/nn.4637) · [CRCNS HC-14](https://doi.org/10.6080/K0MS3QXD)

## 运行与验证

在项目根目录运行。MATLAB 脚本从 `config.m` 读取 session、实际上一训练日、分析阈值和输出路径。若上一训练日的数据存放于另一根目录，设置 `HC14_PREVIOUS_DATA_ROOT`。主与参考数据根目录均使用 `RatXX/RatXX-YYYYMMDD/` 目录结构。每次运行创建新结果目录。

执行 `source analysis/hc14_paths.env` 可以为当前终端设置迁移后的 `HC14_DATA_ROOT`；其他输入路径仍须单独设置。

```sh
source analysis/hc14_paths.env
HC14_PREVIOUS_DATA_ROOT=/path/to/reference_inputs \
matlab -batch "addpath(fullfile(pwd,'analysis','behavior_fig1')); out=run_pilot; verify_pilot(out);"
```

输入是本任务所需的 `.cat.evt`、`.puf.evt`、三个跑动阶段的 `.whl` 和 session `.xml`。当合并 `.whl` 存在时做逐行比较，奖励事件用于独立对齐检查。可选的 `airpuff.mat` 优先提供已标注的位置和方向。读取原始文件无需 LFP、spike 或视频。

## 时间轴和危险区

- 每个跑动阶段使用 `.cat.evt` 的起始时间与 XML 的视频采样率定位分段轨迹。每个事件映射到最近的时间帧，事件表保留追踪坐标、时间残差和基于合并文件连续帧时间轴重算的位置。分段文件和合并文件在候选帧偏移上做逐行比较。奖励记录单列轨迹侧别核对结果。
- `.whl` 每对列对应一组 LED 坐标。取有效 LED 的平均 x，按作者行为代码的 0.43 cm/px 标定。线性插值仅限两端都有有效样本、长度不超过 0.20 秒的缺口。位置用 5 帧中位数平滑，速度采用标准差为 5 帧的 Gaussian 平滑后差分。这里实现了 FMAToolbox `LinearVelocity` 的平滑后差分口径，并在各连续轨迹段内单独运算。
- 缺少作者标注时，相邻事件间隔不超过 6 秒的记录归为同一组。用每组第一事件前 1.0 到 0.15 秒的位置变化判断接近方向，以多数方向事件位置的中位数估计气流点。至少 3 组支持、多数方向比例至少 75%，且使用事件的位置中位绝对偏差不超过 8 cm。位置估计反映事件发生时的大鼠头部位置，区间中心偏移 ±5 cm 纳入敏感性分析。
- 取观察到的轨道 x 范围第 1/99 百分位的中点，定义中央 150 cm 分圈边界。横跨两端为完整穿越，从同一端退出为折返。穿越在追踪缺口或阶段边界中断时标记截断。进入区域但未出远端的尝试保留停留时间和停顿时间。
- 上一训练日按会话目录和 CRCNS 档案清单映射。以两日 x 坐标的第 1/99 百分位差异检查坐标可比性，任一端相差超过 12 cm 时旧危险区记为未验证。两区同向且重叠时计算原比值，同时标记重叠供解释。

## 评分和图

- 主评分 `S_cm_s` 等于气流方向的 pre–post 减速量减去反方向的 pre–post 减速量。反方向使用相同物理区段。先逐圈计算区域帧速度均值，再在各组对最早的等量完整穿越取中位数。每组需 3–5 圈。表里的 `exploratory_S_2_laps_cm_s` 对两天都固定用最早两圈，有效性独立于主评分。正值也可能来自反方向加速较多，因此同时查看两个方向的原始减速量。
- Fig. 1b 的当天和上一训练日危险区速度按完整穿越的有效帧加权。上一训练日危险区依其本身的方向取值，比值计算为（旧区速度 − 当天区速度）/（旧区速度 + 当天区速度）。`delta_R` 是 post-run 与 pre-run 的比值之差。中央 150 cm 是按轨迹估计的自动边界，速度预处理也与原脚本有区别，因此这些图是按照论文定义重新计算的 session 图。
- `score_sensitivity.csv` 包含窗口宽度 10/20/30 cm、中心位置偏移、换用最早 3 圈或全部圈，以及气流方向上游 40 cm 的等长区段作为对照。两圈探索评分也用相同的区域与对照变化进行复核。
- 训练习得比较第一次确认气流后最早和最晚的等量有效完整圈。触发圈只用处理滤波窗完全落在第一次圈内气流事件之前的速度样本。逐圈表同时记录用时、速度、触发次数、追踪有效比例、停顿和折返。

每次运行产生 `session_scores.csv`、`epoch_summary.csv`、敏感性表、评分对照图、每个 session 的 Fig. 1 对照图与对齐检查图、逐圈及对齐表、日志、配置和输入 SHA-256。 `verify_pilot` 从写出的表独立重算两种 S、各阶段速度、R 和 ΔR，并核对事件时钟。

## 九个 session 的汇总

设置 `HC14_BEHAVIOR_SCOPE=nine` 读取现有 ripple session 清单，输出按动物标色的配对图 `behavior_overview.png`、逐 session 的 `behavior_changes.csv` 和每只动物的 `animal_summary.csv`。后者汇报有效 session 数、中位数和范围。另将完整穿越的速度按气流相对位置分箱，默认箱宽 3.75 cm。逐箱速度和帧数保存在 `speed_profiles.csv`，`speed_profile_changes.png` 分别画出两个方向的配对速度变化。同一动物的多个 session 在图上保留各自的配对，不对逐圈样本做组间显著性检验。未设置 scope 时仍运行最初两个 session。

```sh
HC14_BEHAVIOR_SCOPE=nine \
HC14_DATA_ROOT=/path/to/hc-14 \
HC14_PREVIOUS_DATA_ROOT="$PWD/result/behavior_fig1/reference_inputs" \
matlab -batch "addpath(fullfile(pwd,'analysis','behavior_fig1')); out=run_pilot; verify_pilot(out);"
```

汇总以实际单位报告当天危险区和同方向上游等长对照区的速度（cm/s）、完整穿越当天危险区用时的中位数（秒）、可判定是否停顿的接近中至少停顿一次的比例，以及中央 150 cm 完整穿越的速度中位数和每分钟次数。停顿按逐圈速度不高于 5 cm/s 持续至少 0.25 秒定义。折返率和分母也保存在 CSV，比较的变化量统一为 post-run 减 pre-run。

### 相关文献的行为指标

| 研究 | 跑动行为指标 |
|---|---|
| [Okada 等，2017，实体 T 迷宫与气流](https://doi.org/10.3389/fncir.2017.00101) | 位置–速度曲线，迷宫主干及气流点前 10 cm 分箱的平均速度（cm/s），左右路径分别比较。 |
| [Chen 等，2025，实体迷宫中不同威胁概率的路径](https://doi.org/10.1016/j.isci.2025.113009) | 逐位置平均速度、完成圈数和选择低威胁路径的比例。 |
| [Calvin 等，2025，接近伪掠食者的大鼠](https://doi.org/10.1371/journal.pbio.3002954) | 每次接近的停顿数，按去程和回程分别分析，同时记录中途折返。 |
| [Gauthier 与 Tank，2018，虚拟线性轨道](https://doi.org/10.1016/j.neuron.2018.06.008) | 用每只动物的速度阈值定义每圈首次进入最终减速段的位置，并识别奖励前是否发生减速。 |

最接近 HC‑14 的外部行为参照是 Okada 等的速度–位置曲线和按区间报告的速度（cm/s）。对 HC‑14，汇总图把当天危险区和同向上游速度并列。穿越时间与停顿比例用于解释区域平均速度变化，圈数和全程速度用于描述总体活动。
