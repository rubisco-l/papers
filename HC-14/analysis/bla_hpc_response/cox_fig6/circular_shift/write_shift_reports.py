"""Write the paired circular-shift sensitivity reports from verified MATLAB tables."""

import argparse
import csv
from pathlib import Path


METHODS = [
    ("01_erp", "ERP", "至少一个采样点超出逐点 95% 替代区间"),
    ("02_erp_spectrum", "ERP Welch 频谱", "至少一个频率的单侧名义 Z≥3"),
    ("03_wavelet_power", "Morlet 时频功率", "至少一个时频簇的绝对 Z 值≥5"),
    ("04_itpc", "ITPC", "至少一个时频簇的绝对 Z 值≥5"),
]
DIRECTIONS = {"BLA_to_HPC": "BLA→海马", "HPC_to_BLA": "海马→BLA"}
STATUS = {"retained": "两者达标", "lost": "仅原对照达标", "gained": "仅时移达标", "neither": "均未达标"}


def read_rows(path):
    """Read a MATLAB output table."""
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def write_md(path, lines):
    """Write a Markdown report with one trailing newline."""
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def counts(rows, key):
    """Summarize paired criterion transitions for one direction."""
    pairs = [r for r in rows if r["direction"] == key]
    old = sum(int(r["original_count"]) > 0 for r in pairs)
    new = sum(int(r["shift_count"]) > 0 for r in pairs)
    return f"{old}/{len(pairs)} → {new}/{len(pairs)}"


def rat_lines(rats, is_map):
    """Format paired totals for every rat and direction."""
    lines = [
        "| 大鼠 | 方向 | 原对照 | 循环时移 | 两者达标 | 仅原对照 | 仅时移 | 同号簇重叠 |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for r in rats:
        values = [r["retained"], r["lost"], r["gained"], r["shared_cluster_sessions"] if is_map else "—"]
        lines.append(
            f"| {r['rat']} | {DIRECTIONS[r['direction']]} | {r['original_hits']}/{r['sessions']} | "
            f"{r['shift_hits']}/{r['sessions']} | " + " | ".join(values) + " |"
        )
    return lines


def method_report(out, number, name, criterion, sessions, rats):
    """Write the same comparison layout for each of the four methods."""
    is_map = number >= 3
    lines = [
        f"# {name}的替代事件与循环时移对照",
        "",
        f"判据为{criterion}。真实读出、纳入事件和信号处理与原批次一致。",
        "",
        "## 逐 session",
        "",
        "| Session | 方向 | 事件数 | 原判据计数 | 时移判据计数 | 原峰值 Z | 时移峰值 Z | 状态 | 同号重叠像素 |",
        "|---|---|---:|---:|---:|---:|---:|---|---:|",
    ]
    for r in sessions:
        plot = f"{r['session']}_{r['direction']}.png"
        overlap = r["shared_signed_pixels"] if is_map else "—"
        lines.append(
            f"| [{r['session']}]({plot}) | {DIRECTIONS[r['direction']]} | {r['events']} | "
            f"{r['original_count']} | {r['shift_count']} | {float(r['original_peak_z']):.3g} | "
            f"{float(r['shift_peak_z']):.3g} | {STATUS[r['status']]} | {overlap} |"
        )
    lines.extend(["", "## 逐鼠", ""] + rat_lines(rats, is_map))
    if is_map:
        lines.extend(["", "同号簇重叠指两种对照下至少一对达标簇在同一时间与频率上相交，且 Z 的符号相同。"])
    lines.extend(["", "[逐 session CSV](comparison_by_session.csv) · [逐鼠 CSV](comparison_by_rat.csv)"])
    if is_map:
        lines.extend(["", "[循环时移的簇范围](clusters.csv)"])
    write_md(out / "report.md", lines)


def main():
    """Generate the summary and four method reports from the paired CSV files."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path)
    batch = parser.parse_args().batch
    summary = [
        "# Cox Fig. 6 的 coripple 循环时移对照",
        "",
        "## 两个方向的结果",
        "",
        "| 方法 | 判据 | BLA→海马 原→时移 | 海马→BLA 原→时移 |",
        "|---|---|---:|---:|",
    ]
    focus = []
    for number, (folder, name, criterion) in enumerate(METHODS, start=1):
        out = batch / folder
        sessions = sorted(read_rows(out / "comparison_by_session.csv"), key=lambda row: row["session"])
        rats = read_rows(out / "comparison_by_rat.csv")
        method_report(out, number, name, criterion, sessions, rats)
        by_direction = [counts(sessions, d) for d in DIRECTIONS]
        summary.append(f"| [{name}]({folder}/report.md) | {criterion} | " + " | ".join(by_direction) + " |")
        if number >= 3:
            focus.extend([r for r in sessions if r["direction"] == "BLA_to_HPC"])
    summary.extend([
        "",
        "ERP 和频谱采用逐点或名义阈值。功率与 ITPC 采用本项目的固定 |Z|≥5 簇参考。",
        "",
        "## BLA→海马的功率和 ITPC",
        "",
        "| 方法 | Session | 原→时移簇数 | 状态 | 同号重叠像素 |",
        "|---|---|---:|---|---:|",
    ])
    for r in focus:
        name = METHODS[int(r["method"]) - 1][1]
        summary.append(
            f"| {name} | {r['session']} | {r['original_count']} → {r['shift_count']} | "
            f"{STATUS[r['status']]} | {r['shared_signed_pixels']} |"
        )
    summary.extend([
        "",
        "## 逐鼠对比",
        "",
    ])
    for n, (folder, name, _) in enumerate(METHODS, start=1):
        summary.extend([f"### {name}", ""])
        summary.extend(rat_lines(read_rows(batch / folder / "comparison_by_rat.csv"), n >= 3))
        summary.append("")
    summary.extend([
        "[全部逐 session 对比](comparison_by_session.csv) · [全部逐鼠对比](comparison_by_rat.csv) · "
        "[方法与可复现入口](METHODS.md) · [核验日志](verification.log)",
    ])
    write_md(batch / "summary.md", summary)


if __name__ == "__main__":
    main()
