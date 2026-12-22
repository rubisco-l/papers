"""Format the completed MATLAB session and rat summaries as Chinese Markdown."""

import argparse
import csv
import math
from pathlib import Path


METHODS = [
    ("01_erp", "i. Ripple 触发 ERP", "任一时间点超出替代事件的逐点 95% 区间"),
    ("02_erp_spectrum", "ii. 平均 ERP 的 Welch 频谱", "任一频率达到单侧名义 Z≥3"),
    ("03_wavelet_power", "iii. Morlet 时频功率", "出现一个或以上绝对 Z 值≥5 的时频簇"),
    ("04_itpc", "iv. 试次间相位一致性（ITPC）", "出现一个或以上绝对 Z 值≥5 的时频簇"),
    ("05_dpac", "v. 跨区去偏相位–振幅耦合（dPAC）", "至少一个单侧簇 P<0.05"),
]
DIRECTIONS = {"BLA_to_HPC": "BLA→海马", "HPC_to_BLA": "海马→BLA"}
EFFECT_UNITS = [
    "真实 ERP 减替代平均 ERP（ADC counts）",
    "真实频谱减替代平均频谱（ADC counts²/Hz）",
    "真实试次平均减替代平均（全 NREM 功率标准差单位）",
    "真实 ITPC 减替代平均 ITPC",
    "峰值 t 对应频率对的平均块内 dPAC Z",
]


def records(path):
    """Read one MATLAB result table without changing MATLAB's identifiers."""
    with path.open(encoding="utf-8-sig", newline="") as source:
        return list(csv.DictReader(source))


def finite(row, key):
    """Return a floating result, with missing cells represented as NaN."""
    return float(row[key]) if row[key] else math.nan


def fmt(value, precision=3):
    """Render a finite estimate or an empty-table marker."""
    return f"{value:.{precision}g}" if math.isfinite(value) else "—"


def hit(row, method):
    """Use the method-specific criterion encoded in the original session table."""
    key = "reference_clusters" if method >= 3 else "threshold_points"
    return math.isfinite(finite(row, "peak_stat")) and finite(row, key) > 0


def direction(data):
    """Render the direction labels used in the paper comparison."""
    return DIRECTIONS[data["direction"]]


def method_report(sessions, rats, number, name, criterion):
    """Format one uniformly structured report for both directions."""
    header = [
        f"# {name}",
        "",
        "## 逐 session",
        "",
        f"本表判据为{criterion}。峰值统计量为{'t' if number == 5 else '替代分布 Z'}。"
        f"峰值效应为{EFFECT_UNITS[number - 1]}。",
        "",
        "| Session | 方向 | 事件或 60 秒块 | 干净 NREM（分钟） | 峰值统计量 | 峰值效应 | 峰值时间（ms） | "
        "相位频率（Hz） | 响应频率（Hz） | 判据计数 | 最小簇 P |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for row in sessions:
        n = finite(row, "blocks" if number == 5 else "events")
        count = finite(row, "reference_clusters" if number >= 3 else "threshold_points")
        header.append(
            f"| {row['session']} | {direction(row)} | {fmt(n, 5)} | "
            f"{fmt(finite(row, 'clean_min'), 4)} | {fmt(finite(row, 'peak_stat'))} | "
            f"{fmt(finite(row, 'effect'))} | {fmt(1000 * finite(row, 'peak_time_s'))} | {fmt(finite(row, 'phase_hz'))} | "
            f"{fmt(finite(row, 'response_hz'))} | {fmt(count, 5)} | {fmt(finite(row, 'cluster_p'))} |"
        )
    header.extend(
        [
            "",
            "## 逐鼠",
            "",
            "| 大鼠 | 方向 | 达判据 session / 可用 session | 峰值统计量中位数 | 达判据的 session |",
            "|---|---|---:|---:|---|",
        ]
    )
    for row in rats:
        header.append(
            f"| {row['rat']} | {direction(row)} | "
            f"{row['sessions_meeting_criterion']}/{row['usable_sessions']} | "
            f"{fmt(finite(row, 'median_session_peak_stat'))} | "
            f"{row['session_ids'].replace(';', '、') or '—'} |"
        )
    if number >= 3:
        header.extend(["", "频率、时间跨度和簇统计见 [clusters.csv](clusters.csv)。"])
    header.extend(
        [
            "",
            "每个 session 和方向的 PNG、MAT 与统计表使用相同标识。峰值位置由该 session 自身的统计图确定。"
            "逐鼠表等权汇总各 session，不另做动物总体显著性检验。",
            "",
            "结果判据、原文未指明的实现选项和数据适配见 [方法说明](../METHODS.md)。",
        ]
    )
    return "\n".join(header) + "\n"


def main():
    """Write each completed report and the cross-method overview."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch", type=Path)
    batch = parser.parse_args().batch
    sections = [
        "# HC-14 的 Cox Fig. 6 双向分析",
        "",
        "## 五项结果",
        "",
        "| 方法 | 判据 | BLA→海马 | 海马→BLA |",
        "|---|---|---:|---:|",
    ]
    per_session = {}
    per_rat = {}
    for number, (folder, name, criterion) in enumerate(METHODS, start=1):
        out = batch / folder
        if not (out / "by_session.csv").exists():
            continue
        sessions = sorted(records(out / "by_session.csv"), key=lambda row: row["session"])
        rats = records(out / "by_rat.csv")
        (out / "report.md").write_text(
            method_report(sessions, rats, number, name, criterion), encoding="utf-8"
        )
        direction_cells = []
        for key in DIRECTIONS:
            usable = [
                row for row in sessions
                if row["direction"] == key and math.isfinite(finite(row, "peak_stat"))
            ]
            direction_cells.append(f"{sum(hit(row, number) for row in usable)}/{len(usable)}")
        sections.append(f"| [{name}]({folder}/report.md) | {criterion} | " + " | ".join(direction_cells) + " |")
        for row in sessions:
            key = (row["session"], direction(row))
            marker = "是" if hit(row, number) else "否"
            if not math.isfinite(finite(row, "peak_stat")):
                marker = "—"
            per_session.setdefault(key, {})[number] = marker
        for row in rats:
            key = (row["rat"], direction(row))
            info = f"{row['sessions_meeting_criterion']}/{row['usable_sessions']}"
            per_rat.setdefault(key, {})[number] = info

    sections.extend(
        [
            "",
            "表中的分数是达到本项判据的 session 数／可用 session 数。"
            "ERP 的逐点区间和频谱的名义 Z 阈值不控制整幅图的多重比较。"
            "功率和 ITPC 使用固定 |Z|≥5 参考，dPAC 按原文的簇置换思路检验。",
            "",
        ]
    )
    for heading, label, values in [("逐 session", "Session", per_session), ("逐鼠", "大鼠", per_rat)]:
        sections.extend(
            [
                f"## {heading}",
                "",
                f"| {label} | 方向 | ERP | ERP 频谱 | 功率 | ITPC | dPAC |",
                "|---|---|---:|---:|---:|---:|---:|",
            ]
        )
        for (identifier, label), value in values.items():
            cells = " | ".join(value.get(i, "—") for i in range(1, 6))
            sections.append(f"| {identifier} | {label} | {cells} |")
        sections.append("")
    sections.extend(["## 读波形时需要区分的两个方向", ""])
    erp_path = batch / "01_erp" / "by_session.csv"
    if erp_path.is_file():
        erp = records(erp_path)
        for key, label in DIRECTIONS.items():
            selected = [
                row for row in erp
                if row["direction"] == key and math.isfinite(finite(row, "peak_stat"))
            ]
            if not selected:
                continue
            peaks = [1000 * finite(row, "peak_time_s") for row in selected]
            negative = sum(finite(row, "peak_stat") < 0 for row in selected)
            sections.append(
                f"- {label} 的 ERP 最大绝对 Z 在 {negative}/{len(peaks)} 个 session 中为负，"
                f"峰值时间范围为 {min(peaks):g} 至 {max(peaks):g} ms。"
            )
    sections.extend(["", "同一个方向的事件数和替代时间池可以随 session 变化。"
        "不同方向的峰值 Z 同时受效应与精度影响。", ""])
    pac_path = batch / "05_dpac" / "by_session.csv"
    if pac_path.is_file():
        pac = records(pac_path)
        source = [row for row in pac if row["direction"] == "BLA_to_HPC" and hit(row, 5)]
        if source:
            phase = [finite(row, "phase_hz") for row in source]
            amplitude = [finite(row, "response_hz") for row in source]
            sections.extend([
                f"BLA 相位与海马振幅的 dPAC 在 {len(source)} 个 session 达到簇级判据。"
                f"这些 session 的最大 t 对应 BLA 相位 {min(phase):.2f}–{max(phase):.2f} Hz、"
                f"海马振幅 {min(amplitude):.1f}–{max(amplitude):.1f} Hz。"
                "这些是连续 NREM 的频率对。",
                "",
            ])
    sections.append(
        "逐 session 和逐鼠的全量估计见 [by_session.csv](by_session.csv) 与 [by_rat.csv](by_rat.csv)。"
        "逐鼠以 session 为单位汇总。两方向表示事件锚点或相位–振幅分配。"
        "数据适配和实现细节见 [方法说明](METHODS.md)。"
    )
    (batch / "summary.md").write_text("\n".join(sections) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
