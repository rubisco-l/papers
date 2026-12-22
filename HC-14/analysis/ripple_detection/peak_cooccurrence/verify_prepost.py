"""Verify the Pre/Post split against the whole-NREM results and shift draws."""
import csv
import hashlib
import sys
from pathlib import Path

def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))

run, whole = map(Path, sys.argv[1:])
for method in ("Buzcode", "FMAToolbox"):
    folder, prior = run / method, whole / method
    epochs = read(folder / "epoch_periods.csv")
    sessions = read(folder / "session_summary.csv")
    totals = read(folder / "totals.csv")
    assert len(sessions) == 108 and len(totals) == 6
    assert len({r["session"] for r in sessions}) == 18
    periods = {(r["session"], r["epoch"]): r["period"] for r in epochs}
    assert len(periods) == len(epochs)
    for r in epochs:
        if r["period"] == "Pre":
            assert float(r["end_s"]) <= float(r["run_start_s"]) + 1e-5
        else:
            assert r["period"] == "Post" and float(r["start_s"]) >= float(r["run_end_s"]) - 1e-5
    for r in read(prior / "session_summary.csv"):
        part = [s for s in sessions if all(s[k] == r[k] for k in ("session", "half_window_ms"))]
        assert {s["period"] for s in part} == {"Pre", "Post"} and len(part) == 2
        for key in ("hpc_eligible", "bla_eligible", "hpc_with_bla", "bla_with_hpc", "all_pairs"):
            assert sum(int(s[key]) for s in part) == int(r[key])
    pairs = read(folder / "pairs.csv")
    old_pairs = read(prior / "pairs.csv")
    assert len(pairs) == len(old_pairs)
    for a, b in zip(pairs, old_pairs):
        assert all(a[k] == v for k, v in b.items())
        assert a["period"] == periods[a["session"], a["epoch"]]
    shifts = read(folder / "shift_counts.csv")
    parts = [[r for r in shifts if r["period"] == p] for p in ("Pre", "Post")]
    assert len(shifts) == 2000
    for old, pre, post in zip(read(prior / "shift_counts.csv"), *parts, strict=True):
        assert all(int(pre[k]) + int(post[k]) == int(v) for k, v in old.items())
    for r in totals:
        selected = [s for s in sessions if s["period"] == r["period"] and s["half_window_ms"] == r["half_window_ms"]]
        assert len(selected) == 18
        for key in ("hpc_eligible", "bla_eligible", "hpc_with_bla", "bla_with_hpc", "all_pairs"):
            assert sum(int(s[key]) for s in selected) == int(r["sum_"+key])
        for metric, suffix, factor in (("hpc_pct", "hpc", 100/int(r["null_hpc_eligible"])),
                                       ("bla_pct", "bla", 100/int(r["null_bla_eligible"])),
                                       ("all_pairs", "pairs", 1)):
            draws = [int(s[f"w{r['half_window_ms']}_{suffix}"]) for s in shifts if s["period"] == r["period"]]
            obs = round(float(r[metric+"_matched_observed"])/factor)
            assert len(draws) == 1000
            assert abs(sum(draws)/1000*factor - float(r[metric+"_shift_mean"])) < 1e-8
            assert abs((1+sum(v>=obs for v in draws))/1001 - float(r[metric+"_p_upper"])) < 1e-12
            assert abs(sum(float(s[metric+"_shift_mean"])*(float(s[f"null_{suffix}_eligible"])/100 if suffix!="pairs" else 1)
                           for s in selected if suffix=="pairs" or int(s[f"null_{suffix}_eligible"])>0)
                       - sum(draws)/1000) < 1e-8
    for r in read(folder / "provenance_sha256.csv"):
        assert hashlib.sha256(Path(r["path"]).read_bytes()).hexdigest() == r["sha256"], r["path"]
    print(f"{method}: PASS, 108 session rows, epoch labels, lag pairs, 1000 partitioned draws per window, pooled p values, hashes")
