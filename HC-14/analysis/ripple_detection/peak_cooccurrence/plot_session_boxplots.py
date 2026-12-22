"""Plot observed Buzcode co-occurrence values across paired sessions."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("session_summary", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()

    windows = (50, 100, 150)
    periods = ("Pre", "Post")
    with args.session_summary.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    indexed = {(int(r["half_window_ms"]), r["period"], r["session"]): r for r in rows}
    sessions = sorted({r["session"] for r in rows})
    expected = {(w, period, s) for w in windows for period in periods for s in sessions}
    assert len(sessions) == 18 and len(rows) == len(indexed) and set(indexed) == expected

    rat_colors = {"Rat08": "#0072B2", "Rat10": "#C65410", "Rat11": "#00895F"}
    period_colors = {"Pre": "#F2F5F8", "Post": "#D6DEE7"}
    rats = [s.split("-")[0] for s in sessions]
    colors = [rat_colors[rat] for rat in rats]
    # Keep each session's horizontal offset consistent across periods, windows and panels.
    offsets = np.random.default_rng(1212).permutation(np.linspace(-.14, .14, len(sessions)))
    fig, axes = plt.subplots(1, 3, figsize=(14, 5.1))
    fig.subplots_adjust(left=.065, right=.985, bottom=.25, top=.79, wspace=.34)
    panels = [
        ("hpc_pct", "HPC events with a BLA neighbor", "Co-occurrence (%)"),
        ("bla_pct", "BLA events with an HPC neighbor", "Co-occurrence (%)"),
        ("all_pairs", "All HPC–BLA pairs", "Observed pair count"),
    ]
    for ax, (field, title, ylabel) in zip(axes, panels):
        for i, window in enumerate(windows):
            for period, dx in zip(periods, (-.24, .24)):
                x = i + dx
                v = np.array([float(indexed[window, period, s][field]) for s in sessions])
                assert np.isfinite(v).all() and (v >= 0).all()
                ax.boxplot(v, positions=[x], widths=.39, patch_artist=True, showfliers=False,
                           manage_ticks=False, boxprops={"facecolor": period_colors[period],
                                                         "edgecolor": "#627286"},
                           medianprops={"color": "#263647", "linewidth": 1.8},
                           whiskerprops={"color": "#627286"}, capprops={"color": "#627286"})
                ax.scatter(x + offsets, v, c=colors, s=27, alpha=.85, linewidths=.4,
                           edgecolors="white", zorder=3)
                ax.text(x, -.045, period, transform=ax.get_xaxis_transform(),
                        ha="center", va="top", fontsize=9, color="#354454")
            ax.text(i, -.125, f"±{window} ms", transform=ax.get_xaxis_transform(),
                    ha="center", va="top", fontsize=10)
        ax.set(title=title, ylabel=ylabel, xlim=(-.55, 2.55), xticks=[])
        # Leave a little room below zero so that observed zero counts stay visible.
        ax.set_ylim(bottom=-.025*ax.get_ylim()[1])
        ax.grid(axis="y", alpha=.19)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
    handles = [Patch(facecolor=period_colors[p], edgecolor="#627286", label=p) for p in periods]
    handles += [Line2D([], [], marker="o", linestyle="none", color=c, label=r)
                for r, c in rat_colors.items()]
    fig.legend(handles=handles, loc="lower center", ncol=5, frameon=False,
               bbox_to_anchor=(.5, .016))
    fig.suptitle("Buzcode | NREM peak co-occurrence", y=.955, fontsize=17, fontweight="bold")
    fig.text(.5, .875, "18 sessions per group · each dot is one session", ha="center", fontsize=11)
    args.figure.parent.mkdir(parents=True, exist_ok=True)
    with args.figure.open("xb") as output:
        fig.savefig(output, format="png", dpi=210, facecolor="white")
    plt.close(fig)
    print("Plotted 18 sessions per period and window in each of the three panels.")


if __name__ == "__main__":
    main()
