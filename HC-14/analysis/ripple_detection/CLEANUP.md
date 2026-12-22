# 2026-11-30 主流程整理记录

- 整理前快照：Git `558f396`；该提交只有 `AGENT.md`，没有加入数据或结果。
- 主入口保留并整理 `run_unified.m` / `unified_config.m`：默认只使用整段排伪迹基线，支持已核对 session 的子集，添加输出与来源核对；`summarize_unified_matlab.m` 支持新运行目录和可选作者对照。
- 旧的一次性 `plot_rat11_three_baselines.py` 从当前工作树移除。它只绘制先前三个 Rat11 的对比图，没有其他分析脚本依赖；此前生成的结果保留，源文件可从 Git `54c3830` 恢复。九 session 的三基线汇总与图使用 `summarize_three_rats_baselines.m`。
- 移除未跟踪压缩包 `analysis/fig2c_batch.zip`、`analysis/ripple_detection.zip`：逐文件核对其 12 和 18 个非缓存文件，所有对应内容均可从可达 Git 历史恢复；压缩包还含可再生成的缓存和 macOS 元数据。
- 移除项目根目录及 `analysis/` 的 `.DS_Store`、`analysis/fig4c/__pycache__/` 和 `analysis/ripple_detection/__pycache__/`。原始数据与结果目录未删除。
- 保留被历史方法说明、比较脚本、波形抽查、交叉验证或其他研究流程引用的旧文件；不能仅凭某个脚本没有被其他代码 import 就判定为无用。
- 回归：Rat08-20130708 与 Rat10-20140622 单独运行，HPC/BLA 选通道、伪迹掩码、候选和最终事件及三种状态汇总与 `result/unified_ripples_20261119_01` 完全一致；`verify_unified_regression.m` 记录可重复核验方式。此次结果只作为流程回归，并不证明生理事件真实性。
- 验证多 session 参数解析、可选 `epoch,sleep` 基线、历史无参数汇总及作者事件缺失时的显式标记；波形预览入口在 Rat08-20130708 的 HPC/BLA、NREM/REM 各抽取 3 个示例并记录来源。首次配置测试因未设置必须的输出路径而终止，补齐后通过。
