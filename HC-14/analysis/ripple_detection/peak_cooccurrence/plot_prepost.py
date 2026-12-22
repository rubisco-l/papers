"""Plot pooled Pre/Post NREM estimates and upper-tail circular-shift p values."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("run", type=Path)
args = parser.parse_args()

for method in ("Buzcode", "FMAToolbox"):
    folder = args.run / method
    with (folder / "totals.csv").open(newline="") as f:
        totals = list(csv.DictReader(f))
    fig, axes = plt.subplots(2, 3, figsize=(12.5, 7), sharey="col", layout="constrained")
    specs = [
        ("hpc_pct", "hpc_pct", "HPC with BLA neighbor (%)"),
        ("bla_pct", "bla_pct", "BLA with HPC neighbor (%)"),
        ("all_pairs", "sum_all_pairs", "All HPC–BLA pairs"),
    ]
    for i, period in enumerate(("Pre", "Post")):
        rows = sorted((r for r in totals if r["period"] == period),
                      key=lambda r: int(r["half_window_ms"]))
        assert len(rows) == 3
        x = np.arange(len(rows))

        def values(field):
            return np.array([float(r[field]) for r in rows])

        for ax, (metric, observed, title) in zip(axes[i], specs):
            ax.plot(x, values(observed), "o-", color="#005a9c", label="Observed")
            matched = values(metric + "_matched_observed")
            if not np.allclose(matched, values(observed)):
                ax.plot(x, matched, "D:", color="#005a9c", label="Observed, shift-eligible")
            ax.plot(x, values(metric + "_shift_mean"), "s--", color="#ae4d0b", label="Shift mean")
            ax.fill_between(x, values(metric + "_shift_low"), values(metric + "_shift_high"),
                            color="#dc8e57", alpha=.28, label="Central 95% of shifts")
            for pos, p in zip(x, values(metric + "_p_upper")):
                ax.text(pos, .075, f"P = {p:.3f}", transform=ax.get_xaxis_transform(),
                        ha="center", fontsize=9, color="#303030")
            ax.set_xticks(x, [f"±{r['half_window_ms']} ms" for r in rows])
            ax.set(xlim=(-.32, 2.32), ylim=(0, None), title=f"{period} · {title}")
            ax.grid(axis="y", alpha=.18)
            ax.set_axisbelow(True)
            ax.spines[["top", "right"]].set_visible(False)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncol=len(labels), frameon=False)
    fig.suptitle(f"{method} | NREM peak co-occurrence | 18 sessions\n"
                 "P values compare observed to 1,000 circular shifts, one-sided and unadjusted")
    fig.savefig(folder / "prepost_cooccurrence.png", dpi=190)
    plt.close(fig)
