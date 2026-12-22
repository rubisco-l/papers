"""Independently audit matching, spike/CCG curves, raw LFP samples and animal weighting."""
import csv
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.io import loadmat


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def column(records, key):
    return np.array([float(r[key]) for r in records])


def nearest(anchor, targets, half):
    if not targets.size:
        return 1, np.nan, None
    j = int(np.searchsorted(targets, anchor))
    sides = [i for i in (j - 1, j) if 0 <= i < len(targets)]
    lags = targets[sides] - anchor
    local = int(np.argmin(abs(lags)))
    lag = lags[local]
    group = 1
    if abs(lag) <= half:
        if lag == 0 or (len(lags) == 2 and abs(lags[0]) == abs(lags[1])):
            group = 0
        else:
            group = 2 if lag > 0 else 3
    return group, lag, sides[local]


def clean_nrem(states, epochs, masks):
    # Keep acquisition boundaries even when two sleep epochs touch.
    if len(epochs) > 1:
        return np.vstack([clean_nrem(states, epoch[None, :], masks) for epoch in epochs])
    points = sorted(set(states[:, :2].ravel().tolist() + epochs.ravel().tolist()
                        + masks.ravel().tolist()))
    points = np.asarray(points)
    centers = (points[:-1] + points[1:]) / 2
    idx = np.searchsorted(states[:, 0], centers, side="right") - 1
    nrem = (idx >= 0) & (centers < states[idx, 1]) & (states[idx, 2] == 3)
    usable = nrem & np.any((centers[:, None] >= epochs[:, 0]) & (centers[:, None] < epochs[:, 1]), axis=1)
    if len(masks):
        usable &= ~np.any((centers[:, None] >= masks[:, 0]) & (centers[:, None] < masks[:, 1]), axis=1)
    boundary = points[np.diff(np.r_[False, usable, False]) != 0]
    return boundary.reshape(-1, 2)


def binned(spikes, anchors, edges):
    return np.diff(np.searchsorted(spikes, anchors[:, None] + edges, side="right"), axis=1)


def group_spikes(stem, selected, rate):
    groups = [[], []]
    for shank in np.unique(selected[:, 2]).astype(int):
        labels = np.loadtxt(f"{stem}.clu.{shank}", dtype=int, skiprows=1)
        seconds = np.loadtxt(f"{stem}.res.{shank}", dtype=float) / rate
        for i in range(2):
            ids = selected[(selected[:, 2] == shank) & (selected[:, 4] == i + 1), 3]
            groups[i].append(seconds[np.isin(labels, ids)])
    pyr, inter = (np.sort(np.concatenate(g)) for g in groups)
    return np.sort(np.r_[pyr, inter]), pyr, inter


def lfp_psd(path, channels, channel0, fs, anchors, window, nfft, frequency):
    radius = int(np.floor(window * fs / 2 + .5))
    taper = np.hanning(2 * radius + 1)
    fft_bin = int(round(frequency / fs * nfft))
    result = []
    with path.open("rb") as handle:
        for anchor in anchors:
            start = int(round(anchor * fs)) - radius
            handle.seek(2 * (start * channels + channel0))
            read = 2 * (2 * radius * channels + 1)
            raw = np.frombuffer(handle.read(read), dtype="<i2")[::channels]
            z = np.fft.rfft((raw - raw.mean()) * taper, n=nfft)
            result.append(abs(z[fft_bin])**2 * 2 / (fs * (taper**2).sum()))
    return np.mean(result)


def check_session(run, entry, lfp, cfg, types, archive, summaries):
    name, rat = entry["session"], entry["rat"]
    roots = Path(cfg["events"]) / name
    out = run / "sessions" / name
    fs, rate = float(lfp["lfp_fs"]), float(lfp["spike_fs"])
    selectors = [rows(roots / f"{area}_epoch_events.csv") for area in ("BLA", "HPC")]
    b0, h0 = (column(r, "peak_s") for r in selectors)
    assert (np.diff(b0) >= 0).all() and (np.diff(h0) >= 0).all()
    # Match MATLAB rounding of nonnegative timestamps to the acquisition grid.
    b, h = (np.floor(x * fs + .5).astype(int) for x in (b0, h0))
    starts, stops = (column(selectors[0], k) for k in ("start_s", "stop_s"))
    statefile = Path(cfg["root"]) / entry["states_file"]
    states = np.loadtxt(statefile, delimiter=",", skiprows=1)
    p = json.loads((roots / "HPC_parameters.json").read_text())
    epochs = np.array(p["intervals"]).reshape(-1, 2)
    masks = []
    for area in ("HPC", "BLA"):
        m = rows(roots / f"{area}_artifact_intervals.csv")
        masks.extend((float(r["start_s"]), float(r["stop_s"])) for r in m)
    clean = clean_nrem(states, epochs, np.array(masks).reshape(-1, 2))
    clean_rows = rows(out / "clean_nrem.csv")
    np.testing.assert_allclose(np.c_[column(clean_rows, "start_s"), column(clean_rows, "stop_s")],
                               clean, atol=1e-9, rtol=0)
    pairs = rows(out / "event_pairs.csv")
    margin = int(np.ceil(fs * (cfg["window_s"] + cfg["low_tf_window_s"] / 2))) + 1
    half = cfg["coincidence_s"] * fs
    guard = cfg["pseudo_bla_guard_s"] * fs
    used = set()
    matched_by_group = [[] for _ in range(3)]
    source_count = np.zeros(4, dtype=int)
    pair_by_id = {int(r["bla_event_row"]) - 1: r for r in pairs}
    expected_rows = 0
    for si, interval in enumerate(clean, 1):
        low, high = np.ceil(interval * fs).astype(int) - [0, 1]
        h_ids = np.flatnonzero((h >= low) & (h <= high))
        b_local = b[(b >= low) & (b <= high)]
        eligible = np.flatnonzero((b >= low + margin) & (b <= high - margin)
                                  & (starts >= interval[0]) & (stops <= interval[1]))
        for i in eligible:
            expected_rows += 1
            record = pair_by_id[i]
            assert int(record["segment"]) == si and abs(float(record["bla_s"]) - b[i]/fs) < 1e-9
            group, lag, hp = nearest(b[i], h[h_ids], half)
            assert int(record["group"]) == group
            source_count[group] += 1
            np.testing.assert_allclose(float(record["hpc_lag_s"]), lag/fs, rtol=0, atol=1e-9)
            if hp is not None and group != 0:
                assert int(record["hpc_event_row"]) == h_ids[hp] + 1
            pt = float(record["pseudo_s"])
            if np.isnan(pt):
                continue
            j = int(round(pt * fs))
            assert j not in used and group > 0
            used.add(j)
            assert low + margin <= j <= high - margin and min(abs(b_local-j)) > guard
            assert cfg["match_min_offset_s"] - 1e-9 <= abs(j-b[i])/fs <= cfg["match_max_offset_s"]+1e-9
            pg, plag, ph = nearest(j, h[h_ids], half)
            assert pg == group
            np.testing.assert_allclose(float(record["pseudo_hpc_lag_s"]), plag/fs, rtol=0, atol=1e-9)
            if group > 1:
                assert hp != ph and (abs(lag)//(cfg["bin_s"]*fs) == abs(plag)//(cfg["bin_s"]*fs))
            matched_by_group[group-1].append(record)
    assert len(pairs) == expected_rows

    stem = Path(cfg["data"]) / rat / name / name
    rat_number = int(rat[3:])
    archive_session = [i for i, pth in enumerate(archive["xmlpath"])
                       if str(pth).rstrip("/").endswith(name)]
    assert len(archive_session) == 1
    archive_id = archive["ratsessionindex"][archive_session[0], 1]
    selected = types[(types[:, 0] == rat_number) & (types[:, 1] == archive_id)
                     & np.isin(types[:, 2], [int(shank) for shank in entry["hpc_shanks"].split(";")])
                     & np.isin(types[:, 4], [1, 2])]
    unit_counts = [len(selected), np.sum(selected[:, 4] == 1), np.sum(selected[:, 4] == 2)]
    spikes = group_spikes(stem, selected, rate)
    curve = rows(out / "spike_swr_curves.csv")
    tf = rows(out / "lfp_time_frequency.csv")
    # MATLAB and NumPy may round in different directions on the exact bin boundaries.
    # Compare integer counts allowing the values of spikes within a few picoseconds of an edge.
    edges = np.linspace(-cfg["window_s"], cfg["window_s"], 101)
    tolerance = 4e-11
    counts = [len(g) for g in matched_by_group]
    chosen = min(((n, i) for i, n in enumerate(counts) if n), default=(0, None))[1]
    raw_checks = 0
    for i, group in enumerate(cfg["group_names"]):
        r = [p for p in curve if p["group"] == group]
        f = [p for p in tf if p["group"] == group]
        summary = summaries[name, group]
        assert int(summary["eligible"]) == source_count[i+1]
        assert int(summary["matched"]) == counts[i]
        assert int(summary["ambiguous_total"]) == source_count[0]
        assert [int(summary[k]) for k in ("units", "pyr_units", "int_units")] == unit_counts
        assert len(r) == 100 and len(f) > 1000
        if not counts[i]:
            assert np.isnan(column(r,"swr_actual_hz")).all()
            continue
        ratio = column(f, "actual_adc2_per_hz") / column(f, "pseudo_adc2_per_hz")
        np.testing.assert_allclose(column(f, "actual_vs_pseudo_db"), 10*np.log10(ratio), atol=1e-7)
        if "spike_post50_difference_hz_per_unit" in summary:
            lag_ms = column(r, "lag_ms")
            fr_difference = column(r, "spike_actual_hz_per_unit") - column(r, "spike_pseudo_hz_per_unit")
            for limits, key in [((-50, 0), "spike_pre50_difference_hz_per_unit"),
                                ((0, 50), "spike_post50_difference_hz_per_unit")]:
                within = (lag_ms > limits[0]) & (lag_ms < limits[1])
                np.testing.assert_allclose(float(summary[key]), fr_difference[within].mean(), atol=1e-8)
        for role, key in [("actual", "bla_s"), ("pseudo", "pseudo_s")]:
            anchors = column(matched_by_group[i], key)
            pre = binned(spikes[0], anchors, np.asarray(cfg["pre_s"])).ravel()
            reported = column(matched_by_group[i], "pre_spikes" if role == "actual" else "pseudo_pre_spikes")
            left = anchors + cfg["pre_s"][0]
            right = anchors + cfg["pre_s"][1]
            possible = sum(np.searchsorted(spikes[0], edge+tolerance) -
                           np.searchsorted(spikes[0], edge-tolerance) for edge in [left, right])
            assert np.all(abs(pre-reported) <= possible)
            if "pre_bins" in cfg:
                k = cfg["pre_bins"]
                pre_edges = np.linspace(*cfg["pre_s"], k+1)
                weight = 1 - np.cos(2*np.pi*(np.arange(k)+.5)/k)
                query = anchors[:, None] + pre_edges
                lo = np.searchsorted(spikes[0], query-tolerance, side="right")
                hi = np.searchsorted(spikes[0], query+tolerance, side="right")
                feature = "pre_weighted_spikes" if role == "actual" else "pseudo_pre_weighted_spikes"
                recorded = column(matched_by_group[i], feature)
                lower = (lo[:,1:]-hi[:,:-1]) @ weight
                upper = (hi[:,1:]-lo[:,:-1]) @ weight
                assert np.all((recorded >= lower-1e-7) & (recorded <= upper+1e-7))
            metrics = [(h0, f"swr_{role}_hz", 1)]
            for cells, prefix, units in zip(spikes, ("spike", "pyr", "int"), unit_counts):
                metrics.append((cells, f"{prefix}_{role}_hz_per_unit", units))
            for t, measure, units in metrics:
                observed = column(r, measure)
                if units == 0:
                    assert np.isnan(observed).all()
                    continue
                query = anchors[:, None] + edges
                lo = np.searchsorted(t, query-tolerance, side="right")
                hi = np.searchsorted(t, query+tolerance, side="right")
                denom = counts[i]*cfg["bin_s"]*units
                lower = (lo[:,1:]-hi[:,:-1]).sum(axis=0)/denom
                upper = (hi[:,1:]-lo[:,:-1]).sum(axis=0)/denom
                assert np.all((observed >= lower-1e-7) & (observed <= upper+1e-7))
            if i == chosen:
                xml = ET.parse(f"{stem}.xml")
                channels = int(xml.findtext("acquisitionSystem/nChannels"))
                for target, window, nfft in [(9.765625, cfg["low_tf_window_s"], 512),
                                             (126.953125, cfg["high_tf_window_s"], 256)]:
                    cell, = [p for p in f if abs(float(p["lag_ms"])) < 1e-8
                             and abs(float(p["frequency_hz"])-target) < 1e-6]
                    value = lfp_psd(Path(lfp["path"]), channels, int(lfp["channel0"]),
                                    fs, anchors, window, nfft, target)
                    np.testing.assert_allclose(float(cell[f"{role}_adc2_per_hz"]), value, rtol=2e-5)
                    raw_checks += 1
    assert (out / "responses.png").stat().st_size > 15000
    return {"session": name, "eligible": source_count.tolist(), "matched": counts,
            "spike_and_ccg_curves": 8*sum(n>0 for n in counts), "raw_lfp_recounts": raw_checks}


def check_animals(run, sessions):
    for rat in sorted({x["session"][:5] for x in sessions}):
        names = [x["session"] for x in sessions if x["session"].startswith(rat)]
        actual = rows(run / "rats" / rat / "spike_swr_curves.csv")
        tf = rows(run / "rats" / rat / "lfp_time_frequency.csv")
        inputs = [rows(run / "sessions" / s / "spike_swr_curves.csv") for s in names]
        powers = [rows(run / "sessions" / s / "lfp_time_frequency.csv") for s in names]
        for key in actual[0].keys() - {"group", "lag_ms"}:
            values = np.array([column(s,key) for s in inputs])
            valid = np.isfinite(values).any(axis=0)
            np.testing.assert_allclose(column(actual,key)[valid], np.nanmean(values[:,valid],axis=0),
                                       rtol=1e-8, atol=1e-8)
        values = np.array([column(s,"actual_vs_pseudo_db") for s in powers])
        valid = np.isfinite(values).any(axis=0)
        np.testing.assert_allclose(column(tf,"actual_vs_pseudo_db")[valid],np.nanmean(values[:,valid],axis=0),
                                   rtol=1e-8,atol=1e-8)
        assert (run / "rats" / rat / "responses.png").stat().st_size > 15000


def main(run):
    cfg = json.loads((run / "provenance.json").read_text())["config"]
    manifest = {e["session"]: e for e in rows(Path(cfg["manifest"]))}
    archive_root = Path(cfg["archive"])
    types = loadmat(archive_root / "AllRats-FinalType.mat")["finalType"]
    archive = loadmat(archive_root / "sessionindexing.mat", simplify_cells=True)
    summary = {(r["level"], r["group"]):r for r in rows(run / "session_summary.csv")}
    sessions = []
    for lfp in rows(run / "lfp_inputs.csv"):
        r = check_session(run, manifest[lfp["session"]], lfp, cfg, types, archive, summary)
        sessions.append(r)
        print(r, flush=True)
    check_animals(run, sessions)
    verification = {"status": "pass", "sessions": sessions, "rats": len({s["session"][:5] for s in sessions})}
    (run / "verification.json").write_text(json.dumps(verification, indent=2) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
