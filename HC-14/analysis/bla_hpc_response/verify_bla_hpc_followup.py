"""Cross-check unit counts, feature slopes, held-out scores and animal summaries."""
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def col(rows, key):
    return np.array([float(row[key]) for row in rows])


def subset(rows, **keys):
    return [row for row in rows if all(row[k] == str(v) for k, v in keys.items())]


def check_sampled_units(cfg, units):
    """Independently recount raw spikes for a unit of each available type per session."""
    window = cfg["response_s"]
    match = Path(cfg["matched"])
    lfp = {r["session"]: r for r in read(match/"lfp_inputs.csv")}
    verified = 0
    for session in sorted({r["session"] for r in units}):
        per = subset(units, session=session, group=1)
        rat = per[0]["rat"]
        stem = Path(cfg["data"])/rat/session/session
        pairs = [r for r in read(match/"sessions"/session/"event_pairs.csv")
                 if r["group"] == "1" and np.isfinite(float(r["pseudo_s"]))]
        if not pairs:
            continue
        by_type = {}
        for row in per:
            by_type.setdefault(row["cell_type"], row)
        for row in by_type.values():
            shank, cluster = row["shank"], int(row["cluster"])
            label = np.loadtxt(f"{stem}.clu.{shank}", dtype=int, skiprows=1)
            t = np.loadtxt(f"{stem}.res.{shank}")
            t = t[label == cluster] / float(lfp[session]["spike_fs"])
            for role, key in [("actual","bla_s"), ("pseudo","pseudo_s")]:
                query = col(pairs,key)[:,None] + [-window,0,window]
                lower = np.searchsorted(t,query-3e-11,side="right")
                upper = np.searchsorted(t,query+3e-11,side="right")
                divisor = len(pairs)*window
                count_lo = (lower[:,1:]-upper[:,:-1]).sum(axis=0)/divisor
                count_hi = (upper[:,1:]-lower[:,:-1]).sum(axis=0)/divisor
                calculated = [float(row[f"{role}_{part}_hz"]) for part in ("pre","post")]
                assert np.all((calculated>=count_lo-1e-10) & (calculated<=count_hi+1e-10))
            assert int(row["pairs"]) == len(pairs)
            verified += 1
    return verified


def check_features(root, cfg):
    """Recalculate the within-segment effect using independently grouped event rows."""
    path = root/"bla_event_features"
    events = read(path/"events.csv")
    grouped = defaultdict(list)
    for row in events:
        grouped[row["session"],row["group"]].append(row)
        n = float(row["bla_units"])
        f = float(row["bla_active_fraction"])
        assert (n == 0 and np.isnan(f)) or (n > 0 and 0 <= f <= 1 and abs(n*f-round(n*f)) < 1e-9)
    tested = 0
    for row in read(path/"sessions.csv"):
        metric = row["feature"]
        b = [r for r in grouped[row["session"],row["group"]]
             if np.isfinite(float(r[metric]))
             and (metric!="raw_peak_hz" or float(r["near_line"])==0)]
        by_segment = defaultdict(list)
        for r in b:
            by_segment[r["segment"]].append(r)
        assert int(row["pairs"]) == len(b) and int(row["segments"]) == len(by_segment)
        expected = np.nan
        if len(b) >= cfg["feature_min_events"]:
            x, y = [], []
            for records in by_segment.values():
                a = col(records,metric)
                c = col(records,"hpc_post_minus_pre_hz")
                x.extend(a-a.mean())
                y.extend(c-c.mean())
            x = np.asarray(x)
            sd = x.std(ddof=1)
            if sd>1e-11:
                z = x/sd
                expected = np.dot(z,y)/np.dot(z,z)
        np.testing.assert_allclose(float(row["hz_per_within_segment_sd"]),expected,atol=1e-8)
        tested += 1
    return tested


def main(root):
    cfg = json.loads((root/"provenance.json").read_text())["config"]
    units = read(root/"unit_modulation"/"units.csv")
    former = read(Path(cfg["matched"])/"session_summary.csv")
    groups = ["isolated","bla_leads","hpc_leads"]
    for target in read(root/"unit_modulation"/"sessions.csv"):
        prior, = subset(former,level=target["session"],group=groups[int(target["group"])-1])
        if target["cell_type"] == "0":
            h = float(prior["spike_post50_difference_hz_per_unit"])
            pre = float(prior["spike_pre50_difference_hz_per_unit"])
            # The prior plotted histogram uses decimal colon endpoints; exact edge spikes can be binned differently.
            np.testing.assert_allclose(float(target["post_minus_pre_hz"]),h-pre,atol=.05)
    sampled = check_sampled_units(cfg,units)
    folds = read(root/"spike_glm"/"folds.csv")
    glm = read(root/"spike_glm"/"sessions.csv")
    for row in glm:
        x = subset(folds,session=row["session"],mode=row["mode"])
        assert len(x)==len({r["fold"] for r in x}) and len(x)==cfg["glm_folds"]
        delta = (col(x,"full_ll")-col(x,"base_ll")).sum()
        for n in ("spikes","bins"):
            assert col(x,n).sum()==float(row[f"sum_{n}"])
        np.testing.assert_allclose(delta/(col(x,"spikes").sum()*np.log(2)),
                                   float(row["bits_per_spike"]),atol=1e-9)
        other, = [r for r in glm if r["session"]==row["session"] and r["mode"]!=row["mode"]]
        assert row["sum_bins"]==other["sum_bins"] and row["sum_spikes"]==other["sum_spikes"]
    feature = check_features(root,cfg)
    for name, grouping, metric in [
        ("unit_modulation",("group","cell_type"),"post_minus_pre_hz"),
        ("spike_glm",("mode",),"bits_per_spike"),
        ("bla_event_features",("group","feature"),"hz_per_within_segment_sd"),
    ]:
        path = root/name
        sessions = read(path/"sessions.csv")
        for row in read(path/"rats.csv"):
            values = col(subset(sessions,rat=row["rat"],**{k: row[k] for k in grouping}),metric)
            values = values[np.isfinite(values)]
            assert len(values)==int(row["GroupCount"])
            np.testing.assert_allclose(values.mean(),float(row["mean_"+metric]),atol=1e-9)
        assert any(f.stat().st_size>10000 for f in path.glob("*.png"))
    result = {"status":"pass","sessions":len({r["session"] for r in units}),"sampled_raw_units":sampled,
              "checked_feature_rows":feature,"checked_glm_folds":len(folds),"checked_animal_summaries":True}
    (root/"verification.json").write_text(json.dumps(result,indent=2)+"\n")
    print(result)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
