"""Check pooled tables against the session rows, signed lags, and shift draws."""
import csv
import hashlib
import sys
from pathlib import Path

EXPECTED = {
    "Buzcode": [(81264, 21195, 1290, 1291, 1298), (81264, 21195, 2499, 2428, 2588),
                (81264, 21195, 3766, 3558, 4020)],
    "FMAToolbox": [(88051, 26189, 1651, 1657, 1677), (88051, 26189, 3102, 3055, 3309),
                   (88051, 26189, 4593, 4446, 5123)],
}
FIELDS = ["hpc_eligible", "bla_eligible", "hpc_with_bla", "bla_with_hpc", "all_pairs"]

def read(p):
    with p.open(newline="") as f:
        return list(csv.DictReader(f))

for method, expected in EXPECTED.items():
    folder = Path(sys.argv[1]) / method
    sessions = read(folder / "session_summary.csv")
    totals = read(folder / "totals.csv")
    pairs = read(folder / "pairs.csv")
    shifts = read(folder / "shift_counts.csv")
    assert len(sessions) == 54 and len(shifts) == 1000 and len(totals) == 3
    keys = ("session", "epoch", "hpc_id", "bla_id")
    assert len({tuple(p[k] for k in keys) for p in pairs}) == len(pairs)
    for row, known in zip(totals, expected):
        w = row["half_window_ms"]
        ss = [s for s in sessions if s["half_window_ms"] == w]
        assert len({s["session"] for s in ss}) == 18
        assert tuple(sum(int(s[k]) for s in ss) for k in FIELDS) == known
        assert tuple(int(row["sum_" + k]) for k in FIELDS) == known
        for s in ss:
            selected = [p for p in pairs if p["session"] == s["session"] and abs(float(p["lag_ms"])) <= int(w)+1e-7]
            assert len(selected) == int(s["all_pairs"])
            for reg, other in (("hpc", "bla"), ("bla", "hpc")):
                ids = {(p["epoch"], p[reg + "_id"]) for p in selected}
                assert len(ids) == int(s[reg + "_with_" + other])
        for k, tag, scale in (("hpc_pct","hpc",100/int(row["null_hpc_eligible"])),
                              ("bla_pct","bla",100/int(row["null_bla_eligible"])),
                              ("all_pairs","pairs",1)):
            v = [int(s[f"w{w}_{tag}"]) for s in shifts]
            obs = round(float(row[k+"_matched_observed"])/scale)
            assert abs(sum(v)/1000*scale-float(row[k+"_shift_mean"])) < 1e-8
            assert abs((1+sum(z>=obs for z in v))/1001-float(row[k+"_p_upper"])) < 1e-12
    for x in read(folder / "provenance_sha256.csv"):
        assert hashlib.sha256(Path(x["path"]).read_bytes()).hexdigest() == x["sha256"]
    print(method, "PASS: observed count regression, unique pairs and session denominators, shift arithmetic, provenance")
