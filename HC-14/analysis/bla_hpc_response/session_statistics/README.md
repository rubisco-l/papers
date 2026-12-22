# 12 项 BLA–HPC 分析的 session 统计

[汇总与逐项结果](../../../result/bla_hpc_response/session18_20261214_01/summary.md) · [原始方法](../README.md)

旧版 matched_nine_20261208_03 和 series_nine_20261209_01 使用 9 个 session。合并 session_manifest.csv 与 session_manifest_20261211.csv 中 BLA 可用的记录，将两批检测结果按 session 链接至新批次 inputs。原 9 个排在最前，避免改变随机匹配顺序。两批分别来自 nrem_selection_detection_nine_20261203_01 和 buz_nrem_extension_20261211_02。使用原有的事件、单元类型、自动分期、配对算法和分析参数。

## 统计口径

- 第 1 项描述匹配数量。第 2–4 项在孤立、BLA 领先和 HPC 领先组内分别检验 5 个放电、2 个功率和 2 个 CCG 指标。第 5–11 项分别有 9、1、3、3、4、1、3 个指标。合计 51 个检验。第 12 项 replay 的 4 项指标按可用性纳入扩展校正。未把负效应片段比例、真实和对照各自的 PPC、旋转检验 P 值作为效应。
- 每个 session 每项对比贡献一个效应值。剔除非有限值，绝对值低于 1e-12 视作零，零差不参与排序。绝对值并列用平均秩，枚举符号组合得到双侧 Wilcoxon 符号秩 P 值。至少两个非零值才计算。usable 含零，非零样本量为 negative + positive。缺失原因见各方法 sessions.csv。
- 分别在旧 9、全 18 和排除自动分期 QC 未通过的 Rat08-20130712 后的 17 个 session 内计算 BH 和 Holm。bh51 与 holm51 沿用旧比较范围，bh_all 与 holm_all 覆盖全部可检验指标。17 个 session 只用于敏感性检查。逐鼠表提供鼠内等权 session 均值和中位数。同鼠重复记录可能相关，不能由此确定跨动物显著性或因果关系。

## 复现

在项目根目录加载本机路径。完整重跑需使用空的新输出目录，保留旧版两套汇总表。下列命令中 MATLAB 用本机安装路径。已保留完整输出时可以直接从 session_tests 开始复核统计。仅复核已保存的统计表可运行最后一行。

```sh
source analysis/hc14_paths.env
a=analysis/bla_hpc_response
r=result/bla_hpc_response/session18_20261214_01
/Applications/MATLAB_R2025a.app/bin/matlab -batch "addpath('$a/session_statistics'); run_session18"
python3 -B "$a/verify_bla_hpc_response.py" "$r/matched"
python3 -B "$a/verify_bla_hpc_series.py" "$r"/series/0*/
python3 -B "$a/write_bla_hpc_series_reports.py" "$r/series"
/Applications/MATLAB_R2025a.app/bin/matlab -batch "addpath('$a/session_statistics'); session_tests"
python3 -B "$a/session_statistics/check_report.py"
```

MATLAB 核对旧 session 的全部效应和缺失位置，容差 1e-8。Python 以秩和分布卷积独立核算精确 P 值，用 SciPy 和逐阈值计算复核两种校正，随后生成报告。原始数据、链接、图及大型中间结果留在本地。
