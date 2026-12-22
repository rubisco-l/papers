"""Render method cards and the series index from verified tables."""
import csv
import json
import math
import sys
from pathlib import Path

NOTES = {
    1: ("对齐方式与孤立窗口", "在同一连续 clean NREM 重新匹配孤立组。对齐点取 BLA 起点、滤波负峰、或 100–300 Hz 滤波平方信号约 8 ms 平滑后的局部功率峰。分别使用 ±25/50/100 ms 孤立窗口。读出为锥体细胞的实际事件前后差减伪事件前后差。不同条件允许不同合格配对。", "trough_50ms"),
    2: ("连续 NREM 片段稳定性", "同一 session 内，以整段连续 clean NREM 为重采样单位，保留该段内全部配对，共 1,000 次 bootstrap。报告事件加权的 session 效应及 95% 区间，并记录下降片段比例。区间反映该 session 内的变动。", "pyramidal_bootstrap"),
    3: ("训练前后 NREM", "根据主跑动段切开 Pre 和 Post。沿用同一连续 NREM 内的孤立事件匹配，每侧至少 20 对才计算同 session 的 Post−Pre。", "post_minus_pre"),
    4: ("下一条 SWR 的等待时间", "对全部合格 BLA 事件匹配同一连续 clean NREM 的伪事件。按过去一条海马 SWR 的可见性和时间距离、事件前的放电和记录时间匹配。比较下一条 SWR 在 50/100/200 ms 内出现的概率，匹配不使用未来 SWR。两个锚点均需有完整 200 ms 的观察时间。", "swr_risk_200ms"),
    5: ("海马慢波形与 SWR 招募", "孤立 BLA 组对齐海马检测通道的 2–20 Hz 波形。共现组比较配对的真实及伪事件邻近 SWR，统计 SWR 负峰 ±20 ms 内的活跃单元比例、检测功率和时长。单通道电压反映低频波形，缺少跨层极性验证。", "hpc_swr_active_fraction"),
    6: ("海马 spike 与 BLA 相位", "在孤立事件上使用同 shank 的 BLA 双极 LFP，保留至少 3 个振荡周期且相对伪事件的带内幅度比至少 1.5 的事件。使用跨事件的 spike 对计算 PPC。每个 session 至少 20 个合格事件且每种条件至少 40 个 spike，p 值用 499 次逐事件相位旋转核对。检验在 session 内进行，逐鼠解释依据 PPC 效应。", "between_event_ppc"),
    7: ("海马 assembly 重激活", "由跑动期 25 ms 箱训练 PCA 共活动模板，以分段留出的跑动数据筛掉重现较弱的模板。对角项置零后比较孤立 BLA 或共现事件的表达变化。纳入前要求训练期、NREM 均有足够活动且至少 8 个单元。另报告同等配对 spike 数变化时的线性调整值及逐细胞模板权重。", "assembly_change"),
    8: ("海马 replay 解码", "在跑动期训练基于位置调谐曲线的 Poisson 解码器，留出连续时间块评估。至少 8 个活跃推定锥体单元，留出中位误差至多 30 cm 且优于基线。睡眠 SWR 至少有 4 个短时间箱、4 个活跃细胞，用 199 次时间箱打乱检验序列分数，比较匹配的 SWR。逐事件表保存解码方向和估计位置范围。", "replay_fraction_change"),
}


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def f(value):
    x = float(value)
    return format(x, "+.4g") if math.isfinite(x) else "—"


def render(folder):
    i = int(folder.name[:2])
    title, method, primary = NOTES[i]
    s = [r for r in read(folder/"sessions.csv") if r["metric"] == primary]
    all_rats = [r for r in read(folder/"rats.csv") if r["unit"] != "p-value"]
    a = [r for r in all_rats if r["metric"] == primary]
    audit = json.loads((folder/"independent_verification.json").read_text())
    text = [
        f"# {i:02d} {title}", "", "## 方法", "", method, "",
        "## 主要结果", "",
        f"筛查 {audit['sessions_screened']} 个 session。主指标有 {audit['sessions_usable']} 个 session、"
        f"{audit['animals_usable']} 只大鼠可用。主指标单位为 `{s[0]['unit']}`，动物内对有效 session 等权。"
        "表内效应为描述性。图中空心点为 session，实心点为逐鼠均值。", "",
        "| 大鼠 | 效应量 | 可用 session | 分母 |", "|---|---:|---:|---:|",
    ]
    for r in a:
        text.append(f"| {r['rat']} | {f(r['estimate'])} | {r['sessions_used']}/{r['sessions_screened']} | {r['observations']} |")
    text.extend(["","## 逐 session", "",
                 "| Session | 效应量 | 分母 | 区间 | 筛查结果 |","|---|---:|---:|---|---|"])
    for r in s:
        ci = "—"
        if math.isfinite(float(r["ci_low"])):
            ci = f"{f(r['ci_low'])} 至 {f(r['ci_high'])}"
        text.append(f"| {r['session']} | {f(r['estimate'])} | {r['observations']} | {ci} | {r['reason'] or '可用'} |")
    metrics = dict.fromkeys(r["metric"] for r in all_rats)
    animals = list(dict.fromkeys(r["rat"] for r in all_rats))
    values = {(r["metric"],r["rat"]):r for r in all_rats}
    text.extend(["", "## 逐鼠全指标", "", "| 指标 | 单位 | " + " | ".join(animals) + " |",
                 "|---|---|"+"---:|"*len(animals)])
    for metric in metrics:
        table_rows = [values[metric,rat] for rat in animals]
        figures = [f(r["estimate"]) for r in table_rows]
        text.append(f"| `{metric}` | {table_rows[0]['unit']} | " + " | ".join(figures) + " |")
    text.extend(["","## 图表与核对","",
                 "[主图](overview.png) · [逐 session 全指标](sessions.csv) · [逐鼠全指标](rats.csv) · "
                 "[方法参数和来源](provenance.json) · [独立核对](independent_verification.json)"])
    extras = sorted(p for p in folder.iterdir() if p.name not in {
        "overview.png","sessions.csv","rats.csv","provenance.json","provenance_sha256.csv","independent_verification.json"
    } and p.suffix in {".csv",".png"})
    if extras:
        text.extend([""," · ".join(f"[{p.stem}]({p.name})" for p in extras)])
    (folder/"report.md").write_text("\n".join(text)+"\n")
    return title, a, audit


def main(root):
    folders = sorted(p for p in root.iterdir() if p.is_dir() and (p/"independent_verification.json").exists())
    summary = ["# 八项 BLA–海马分析汇总", "", "数字为各方法主指标的逐鼠描述性效应。", "",
               "| 方法 | 可用 session | 大鼠数 | 主指标单位 | Rat08 | Rat10 | Rat11 |", "|---|---:|---:|---|---:|---:|---:|"]
    for folder in folders:
        title, rats, audit = render(folder)
        a = {r["rat"]: f(r["estimate"]) for r in rats}
        summary.append(f"| [{title}]({folder.name}/report.md) | {audit['sessions_usable']}/{audit['sessions_screened']} | "
                       f"{audit['animals_usable']} | {rats[0]['unit']} | {a.get('Rat08','—')} | {a.get('Rat10','—')} | {a.get('Rat11','—')} |")
    if len(folders)==8:
        (root/"summary.md").write_text("\n".join(summary)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
