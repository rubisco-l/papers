# 全部睡眠的 BLA 事件和海马单细胞放电

在项目根目录运行。依赖原有 peth_prepost_29sessions、unit_danger/01_units、peth_sleep_stages/03_rem/cache 的 29 份逐记录 MAT、检测批次、分期及原始 spike 数据。保持原始数据只读。使用新输入或改变算法时必须指定新的输出及缓存路径。当前 extract_units 对已完成的记录直接续跑。

```sh
source analysis/hc14_paths.env
mkdir -p result/bla_hpc_response/sleep_figures/{cache,fig1,fig2,hpc_swr}
/Applications/MATLAB_R2025a.app/bin/matlab -batch "addpath('analysis/bla_hpc_response/sleep_figures'); extract_units; sleep_stats"
MPLCONFIGDIR=/tmp/hcplot python3 -B analysis/bla_hpc_response/sleep_figures/plot.py
```

## 统计口径

- 延用原来的 BLA 检测、匹配成功和孤立条件。两区无伪迹区内 Buzcode 状态 3 和 5 分别处理。检验窗是负峰前后各 50 ms，按左开右闭计数。HPC 峰与 BLA 峰相距至多 50 ms 时排除该 BLA 峰。对照中心同样排除 HPC 峰附近。重新读取 spike，核对 NREM 单元计数和随机状态，复用 NREM 单元的逐轮时移计数。REM 用保存的时移量重新计数，逐轮核对两类细胞总量。
- 备选中心在每个记录时段和睡眠阶段分别拼接，在可用时间轴上整体循环平移，最小距离 30 秒。边界留出约 625 ms。合并 NREM 和 REM 时逐次相加计数，除以总事件数乘 0.1 秒。每条记录两期各至少 20 个孤立事件，保留相同单元。跨 session 等权。类型 1 为锥体、2 为中间神经元。row 为缓存内 MATLAB 行号，细胞由 session、shank、cluster 联合定位。
- 每个单元的效应为真实放电率减时移均值。Z 为该差值除以时移标准差。真实值与 10,000 个时移值比较，双侧 P 取两尾加一修正后的较小值乘 2，封顶 1。每期、每类细胞、每种事件单独 BH 校正。q < 0.05 后按方向标记 −1 或 +1，0 为未显著。change 使用两期真实放电率差与逐轮时移差比较，单独校正。该参照检验偏离随机时移差值的程度，无法单独证明训练因果效应或检验任意相同非零调制。群体 Pre/Post 以原有配对检验为准。
- HPC 自身 SWR 以 HPC 检测负峰为中心，取同样的 100 ms 窗。包含全部合格 SWR，未排除与 BLA 事件重叠的 SWR。对照使用同一分期和时段的完整干净时间轴，可随机命中 SWR。仅分析中间神经元。检验 1 为 Post 下调组各 session 平均 SWR 效应对零，检验 2 为同一 session 下调组与其余中间神经元的平均 SWR 效应差。均为双侧精确 Wilcoxon 符号秩，两项 Holm 校正。全部中间神经元和 Z 差异作为辅助指标。独立补充重叠检验固定各 session 的细胞数、下调数和 SWR 上调数，卷积超几何分布，取距期望至少同样远的双侧概率。
- 画图和复核使用 Python。50 个 10 ms 箱，高斯平滑 σ = 15 ms。曲线用每个时段前 40 轮时移估计参照以降低计算量。图 1 阴影为跨记录 SEM，图 2A 为时移曲线逐点 2.5–97.5 百分位，仅作展示。所有推断使用未平滑计数和全部 10,000 轮。图 2B 为逐箱时移 Z，颜色截断 ±3，保持 session 和原始单元行序。图 2D 使用整个 100 ms 窗的 Z。图 2A 从分期质控通过记录的 Post 下调组中选取 Post Z 最接近组内中位数的单元，等间距取最多 100 个事件，以 10 ms 箱标记有 spike 的位置。不同日期的记录可能重复采到同一细胞。
