"""Independently verify signed ranks and render the paired cohort report."""
import csv
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.stats import false_discovery_control

ROOT = Path(__file__).resolve().parents[3] / "result/bla_hpc_response/session18_20261214_01"


def read(path):
    """Load one result table by its relative path."""
    with (ROOT / path).open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def key(row):
    """Identify the same endpoint across cohorts."""
    return row["analysis"], row["group"], row["metric"]


def exact(values):
    """Compute a signed-rank tail probability by convolution of rank masses."""
    x = np.sort(np.abs(values))
    x = x[x >= 1e-12]
    if len(x) < 2:
        return np.nan
    masses = np.array([1.])
    positive = 0
    for v in values:
        if abs(v) < 1e-12:
            continue
        rank = 1 + int(sum(x < abs(v)-1e-12)) + int(sum(x <= abs(v)+1e-12))
        positive += rank if v > 0 else 0
        masses = (np.pad(masses, (rank, 0)) + np.pad(masses, (0, rank))) / 2
    return min(1, 2 * masses[:min(positive, len(masses)-positive-1)+1].sum())


def verify(stats, effects):
    """Check P values, adjustment families and cohort membership."""
    old = {x["level"] for x in read("../matched_nine_20261208_03/session_summary.csv")}
    assert len(old) == 9
    for cohort in ("9", "18", "17"):
        rows = [r for r in stats if r["cohort"] == cohort]
        assert len(rows) == len(set(map(key, rows))) == 55
        for r in rows:
            subset = [x for x in effects if key(x) == key(r)
                      and (cohort != "9" or x["session"] in old)
                      and (cohort != "17" or x["session"] != "Rat08-20130712")]
            assert len({x["session"] for x in subset}) == int(cohort)
            x = np.array([float(t["effect"]) for t in subset])
            x = x[np.isfinite(x)]
            assert len(x) == int(r["usable"])
            np.testing.assert_allclose(exact(x), float(r["p"]), atol=1e-12)
        for family in ("51", "_all"):
            valid = [r for r in rows if np.isfinite(float(r["p"])) and
                     (family == "_all" or r["analysis"] != "12")]
            p = np.array([float(r["p"]) for r in valid])
            bh = false_discovery_control(p)
            holm = [min(1, max(v * sum(p >= v) for v in p if v <= t)) for t in p]
            for label, expected in (("bh", bh), ("holm", holm)):
                np.testing.assert_allclose(expected, [float(r[label+family]) for r in valid], atol=1e-12)
            print(cohort, family, len(p), "nominal", sum(p < .05), "BH", sum(bh < .05),
                  "Holm", sum(v < .05 for v in holm))


def fmt(v):
    """Display finite results with readable precision."""
    return f"{float(v):.4g}" if np.isfinite(float(v)) else "—"


def report(stats):
    """Render all comparisons and explicit exclusion sensitivity estimates."""
    data = {(r["cohort"], key(r)): r for r in stats}
    full = [r for r in stats if r["cohort"] == "18"]
    full.sort(key=lambda r: float(r["p"]) if np.isfinite(float(r["p"])) else 2)
    total = sum(np.isfinite(float(r["p"])) for r in full)
    pairs = read("matched/session_summary.csv")
    sums = Counter()
    for x in pairs:
        sums[x["group"]] += int(x["matched"])
    lines = ["# 18 个 session 的 BLA–海马分析", "",
             f"Rat08、Rat10、Rat11 各 5、5、8 个 session。第 1 项匹配共 {sum(sums.values()):,} 对，"
             f"其中孤立 {sums['isolated']:,} 对、BLA 领先 {sums['bla_leads']:,} 对、海马领先 {sums['hpc_leads']:,} 对。",
             "", "## 校正结果", "",
             "| 范围 | 检验数 | 原始 P < 0.05 | BH < 0.05 | Holm < 0.05 |",
             "|---|---:|---:|---:|---:|"]
    for cohort in ("9", "18", "17"):
        selected = [r for r in stats if r["cohort"] == cohort]
        for family in ("51", "_all"):
            group = [r for r in selected if np.isfinite(float(r["bh"+family]))]
            if family == "_all" and len(group) == 51:
                continue
            ns = [sum(float(r[k]) < .05 for r in group) for k in ("p","bh"+family,"holm"+family)]
            title = "原固定比较" if family == "51" else "含可检验 replay"
            lines.append(f"| {cohort} session，{title} | {len(group)} | {ns[0]} | {ns[1]} | {ns[2]} |")
    primary = ("8", "overall", "swr_risk_200ms")
    entries = read("series/04_swr_wait_time/pair_times.csv")
    rats = [r for r in read("effects_by_rat.csv") if key(r) == primary and r["cohort"] == "18"]
    lines.extend(["", "## 第 8 项 · 200 ms 内下一条海马 SWR 的出现概率", "",
                  f"此项独立匹配 {len(entries):,} 对。真实事件和伪事件来自同一连续无伪迹 NREM 片段，按前一条 SWR、事件前放电和时间匹配，未用未来 SWR 筛选配对。差值为真实减伪事件。", "",
                  "| 范围 | 下降/持平/上升 | 中位差（百分点） | P | BH 全量 | Holm 全量 |",
                  "|---|---:|---:|---:|---:|---:|"])
    for cohort in ("9", "18", "17"):
        r = data[cohort, primary]
        lines.append(f"| {cohort} session | {r['negative']}/{r['zero']}/{r['positive']} | "
                     f"{100*float(r['median']):+.2f} | {fmt(r['p'])} | {fmt(r['bh_all'])} | {fmt(r['holm_all'])} |")
    lines.extend(["", "18 个 session 中，各鼠的平均概率差为 " +
                  "、".join(f"{r['rat']} {100*float(r['mean']):+.2f} 个百分点" for r in rats) + "。",
                  "", "全量校正后仅此指标显著。排除自动睡眠分期 QC 未通过的 Rat08-20130712 后，方向一致，校正后未达 0.05。结果支持短时概率降低的关联，无法据此判定 BLA 抑制海马。", "",
                  "[第 8 项方法与逐鼠结果](series/04_swr_wait_time/report.md) · [逐 session 数据](series/04_swr_wait_time/sessions.csv)",
                  "", "## 逐指标比较", "",
                  "每个 session 对每项指标贡献一个效应量，组内等权。双侧精确 Wilcoxon 符号秩检验剔除绝对值小于 10⁻¹² 的零差值，"
                  "并列使用平均秩。有效数含零，降/零/升给出各自数量。未达到两个非零值的指标列为不可检验。"
                  f"18 个 session 的全量校正包含 {total} 个可检验比较。17 个 session 为排除分期 QC 标记 Rat08-20130712 后单独重算。"
                  "同鼠重复记录可能相关，统计结果是探索性的 session 水平证据。",
                  "", "| 项 | 组 | 指标 | 有效 | 降/零/升 | 中位数 | 旧9 P | 18 P | BH51 | Holm51 | BH全量 | Holm全量 | 17 BH全量 |",
                  "|---:|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|"])
    for r in full:
        old = data["9",key(r)]
        qc = data["17",key(r)]
        vals = [r["median"],old["p"],r["p"],r["bh51"],r["holm51"],r["bh_all"],r["holm_all"],qc["bh_all"]]
        lines.append(f"| {r['analysis']} | {r['group']} | `{r['metric']}` | {r['usable']} | "
                     f"{r['negative']}/{r['zero']}/{r['positive']} | " + " | ".join(map(fmt,vals)) + " |")
    lines.extend(["", "第 1 项只统计分组与匹配。第 2–4 项按三组共 27 项对比，第 5–11 项共 24 项。"
                  "第 12 项按可用数据加入全量校正。诊断用比例、单独的真实与伪事件 PPC 及旋转检验 P 值不进入校正。",
                  "", "[检验全表](wilcoxon.csv) · [逐鼠](effects_by_rat.csv) · [逐 session](effects_by_session.csv) · "
                  "[分组匹配及前四项](matched/session_summary.csv) · [后八项](series/summary.md)"])
    (ROOT/"summary.md").write_text("\n".join(lines)+"\n")


if __name__ == "__main__":
    results = read("wilcoxon.csv")
    verify(results, read("effects_by_session.csv"))
    report(results)
