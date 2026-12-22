"""Verify saved per-pair contrasts, reporting gates and session-to-animal summaries."""
import csv
import json
import sys
from pathlib import Path

import numpy as np

PRIMARY = [
    "trough_50ms", "pyramidal_bootstrap", "post_minus_pre", "swr_risk_200ms",
    "hpc_swr_active_fraction", "between_event_ppc", "assembly_change", "replay_fraction_change",
]


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def col(records, key):
    return np.array([float(r[key]) for r in records])


def subset(records, **tags):
    return [r for r in records if all(r[k] == str(value) for k, value in tags.items())]


def close(observed, expected):
    np.testing.assert_allclose(float(observed), expected, rtol=1e-8, atol=1e-9, equal_nan=True)


def mean(values):
    return float(np.mean(values)) if len(values) else np.nan


def ppc(d, prefix):
    n = col(d, prefix+"_spikes")
    phase = col(d, prefix+"_phase_real")+1j*col(d, prefix+"_phase_imag")
    return (abs(sum(phase))**2-sum(abs(phase)**2))/(sum(n)**2-sum(n**2))


def write_rows(path, records):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def audit_matching(step, directory, cfg, focus, saved):
    """Compare the reference cohort or quantify balance in the prospective matching."""
    if step == 1:
        comparison = []
        for s in focus:
            name = s["session"]
            old = rows(Path(cfg["matched"])/"sessions"/name/"event_pairs.csv")
            old = {r["bla_event_row"]: float(r["pseudo_s"]) for r in old
                   if r["group"] == "1" and np.isfinite(float(r["pseudo_s"]))}
            new = {r["event_id"]:float(r["pseudo_s"]) for r in
                   subset(saved["pair_effects"],session=name,metric=PRIMARY[0])}
            shared = old.keys() & new.keys()
            comparison.append(dict(session=name,rat=s["rat"],original_pairs=len(old),new_pairs=len(new),
                                   shared_actual_events=len(shared),unchanged_pseudotimes=sum(
                                       abs(old[i]-new[i])<1e-9 for i in shared)))
        write_rows(directory/"reference_match_overlap.csv",comparison)
    if step == 4:
        balance = []
        for s in focus:
            name = s["session"]
            d = subset(saved["pair_times"],session=name)
            actual = col(d,"actual_prior_s")
            pseudo = col(d,"pseudo_prior_s")
            active = np.isfinite(actual)
            balance.append(dict(session=name,rat=s["rat"],matched_pairs=len(d),observed_prior=sum(active),
                                median_absolute_prior_gap_ms=np.median(np.abs(actual[active]-pseudo[active]))*1000
                                if any(active) else np.nan,
                                prior_200ms_risk_difference=mean((actual<=.2+1e-10).astype(int)-
                                                                (pseudo<=.2+1e-10).astype(int))))
        write_rows(directory/"prior_balance.csv",balance)
    if step in {1, 4}:
        key = "pair_effects" if step == 1 else "pair_times"
        for s in focus:
            name = s["session"]
            d = subset(saved[key],session=name)
            clean = rows(Path(cfg["matched"])/"sessions"/name/"clean_nrem.csv")
            idx = col(d,"segment").astype(int)-1
            start = col(clean,"start_s")[idx]
            stop = col(clean,"stop_s")[idx]
            actual = col(d,"actual_s")
            pseudo = col(d,"pseudo_s")
            assert np.all((actual>=start) & (actual<stop) & (pseudo>=start) & (pseudo<stop))
            assert np.all(abs(actual-pseudo)>=cfg["match_min_offset_s"]-1e-8)
            assert np.all(abs(actual-pseudo)<=cfg["match_max_offset_s"]+1e-8)
            if step == 4:
                assert np.all(np.maximum(actual,pseudo)+max(cfg["wait_bins_s"])<=stop+1e-8)


def check_session(step, session, directory, cfg, saved):
    name = session["session"]
    v = float(session["estimate"])
    outcomes = int(session["observations"])
    if not np.isfinite(v):
        assert session["reason"]
    if step == 1:
        d = subset(saved["pair_effects"], session=name, metric=session["metric"])
        assert len(d) == outcomes
        close(v, mean(col(d,"response")))
        w = float(session["metric"].split("_")[1].removesuffix("ms"))/1000
        for field in ("actual_prior_s","actual_next_s","pseudo_prior_s","pseudo_next_s"):
            assert np.all(col(d,field)>w-1e-10)
        assert len(set(col(d,"pseudo_s"))) == len(d)
    elif step == 2:
        d = subset(saved["segments"], session=name)
        n = col(d,"pairs")
        assert n.sum() == outcomes
        close(v, np.average(col(d,"mean_effect"),weights=n) if len(n) else np.nan)
        lo, hi = float(session["ci_low"]), float(session["ci_high"])
        assert (not np.isfinite(lo) and len(d)<cfg["minimum_segments"]) or (lo<=hi)
    elif step == 3:
        d = subset(saved["pair_effects"],session=name)
        pre = col(subset(d,period="pre"),"response")
        post = col(subset(d,period="post"),"response")
        assert min(len(pre),len(post)) == outcomes
        close(v, mean(post)-mean(pre) if outcomes>=cfg["minimum_task_pairs"] else np.nan)
    elif step == 4:
        d = subset(saved["pair_times"],session=name)
        assert len(d) == outcomes
        assert np.array_equal(np.isfinite(col(d,"actual_prior_s")),np.isfinite(col(d,"pseudo_prior_s")))
        horizon = max(cfg["wait_bins_s"])
        actual = col(d,"actual_next_s")<=horizon+1e-10
        control = col(d,"pseudo_next_s")<=horizon+1e-10
        close(v,mean(actual.astype(int)-control.astype(int)))
    elif step == 5:
        d = subset(saved["swr_pairs"],session=name)
        assert len(d) == outcomes
        assert np.all(col(d,"actual_hpc_row")!=col(d,"pseudo_hpc_row"))
        close(v,mean(col(d,"active_fraction_diff")))
    elif step == 6:
        d = subset(saved["phase_events"],session=name)
        assert len(d) == outcomes and np.all(col(d,"cycles")>=3) and np.all(col(d,"rms_ratio")>=1.5-1e-10)
        if np.isfinite(v):
            assert min(sum(col(d,"actual_spikes")),sum(col(d,"pseudo_spikes")))>=cfg["minimum_phase_spikes"]
            close(v,ppc(d,"actual")-ppc(d,"pseudo"))
    elif step == 7:
        d = subset(saved["assembly_pairs"],session=name,group=1)
        assert len(d) == outcomes
        close(v,mean(col(d,"assembly_difference")))
    elif step == 8:
        d = subset(saved["replay_pairs"],session=name)
        assert len(d) == outcomes
        if np.isfinite(v):
            actual = col(d,"actual_p")<.05
            control = col(d,"pseudo_p")<.05
            close(v,mean(actual.astype(int)-control.astype(int)))
            assert min(col(d,"actual_units"))>=cfg["replay_min_active_units"]


def verify(directory):
    """Return verified exposure counts for one completed method directory."""
    step = int(directory.name[:2])
    cfg = json.loads((directory/"provenance.json").read_text())["config"]
    expected = json.loads((directory/"verification.json").read_text())
    assert expected["status"] == "PASS"
    units = rows(directory/"sessions.csv")
    rats = rows(directory/"rats.csv")
    saved = {f.stem:rows(f) for f in directory.glob("*.csv")
             if f.stem not in {"sessions","rats","provenance_sha256"}}
    focus = subset(units,metric=PRIMARY[step-1])
    assert len(focus)==len({s["session"] for s in focus})==expected["sessions_screened"]
    usable = [s for s in focus if np.isfinite(float(s["estimate"]))]
    assert len(usable)==expected["sessions_usable"] and len({r["rat"] for r in usable})==expected["animals_usable"]
    selected = units if step == 1 else focus
    for s in selected:
        check_session(step,s,directory,cfg,saved)
    for a in rats:
        data = subset(units,rat=a["rat"],metric=a["metric"])
        valid = col(data,"estimate")
        valid = valid[np.isfinite(valid)]
        assert len(valid)==int(a["sessions_used"]) and len(data)==int(a["sessions_screened"])
        close(a["estimate"],mean(valid))
    audit_matching(step,directory,cfg,focus,saved)
    assert (directory/"overview.png").stat().st_size>10000
    verified = {"status":"PASS","step":step,"sessions_screened":len(focus),
                "sessions_usable":len(usable),"animals_usable":len({r["rat"] for r in usable}),
                "metric_checks":len(selected),"animal_rows":len(rats)}
    (directory/"independent_verification.json").write_text(json.dumps(verified,indent=2)+"\n")
    print(directory.name,verified,flush=True)


if __name__ == "__main__":
    for path in map(Path,sys.argv[1:]):
        verify(path)
