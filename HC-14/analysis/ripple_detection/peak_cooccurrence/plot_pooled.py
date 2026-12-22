"""Plot the saved whole-NREM statistics and draw the observed signed lag histogram."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser()
parser.add_argument("run", type=Path)
args = parser.parse_args()
for name in ("Buzcode", "FMAToolbox"):
    folder = args.run / name
    with (folder / "totals.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    with (folder / "pairs.csv").open(newline="") as f:
        lag = np.array([float(row["lag_ms"]) for row in csv.DictReader(f)])
    x = np.arange(len(rows))
    figure, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
    for axis, key, label in zip(
        axes.flat, ("hpc_pct", "bla_pct", "all_pairs"),
        ("HPC events near BLA (%)", "BLA events near HPC (%)", "All HPC–BLA pairs"),
    ):
        def values(field):
            return np.array([float(row[field]) for row in rows])
        observed = values("sum_all_pairs" if key == "all_pairs" else key)
        mean, low, high = [values(key + "_shift_" + field) for field in ("mean", "low", "high")]
        axis.plot(x, observed, "o-", color="#005a9c", label="Observed")
        matched = values(key + "_matched_observed")
        if not np.allclose(observed, matched):
            axis.plot(x, matched, "D:", color="#005a9c", label="Observed on shift-eligible epochs")
        axis.plot(x, mean, "s--", color="#ae4d0b", label="Circular-shift mean")
        axis.fill_between(x, low, high, color="#dc8e57", alpha=.28, label="Central 95% of shifts")
        axis.set_xticks(x, [f"±{r['half_window_ms']} ms" for r in rows])
        axis.set_ylabel(label)
        axis.set_ylim(bottom=0)
        axis.legend(frameon=False, fontsize=8)
    axis = axes[1, 1]
    axis.hist(lag, bins=np.arange(-150, 151, 5), color="#58768e")
    axis.axvline(0, color="#222222", lw=1)
    axis.set(xlabel="BLA peak − HPC peak (ms)", ylabel="Observed pairs / 5 ms",
             title="Signed lag within ±150 ms", xlim=(-150, 150))
    for axis in axes.flat:
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=.18)
        axis.set_axisbelow(True)
    figure.suptitle(f"{name} | NREM peak co-occurrence | 18 sessions")
    figure.savefig(folder / "pooled_cooccurrence.png", dpi=190)
    plt.close(figure)
