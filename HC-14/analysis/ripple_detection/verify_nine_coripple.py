#!/usr/bin/env python3
"""Independently verify nine-session pair tables, aggregates, and null p values."""
import csv, math, sys
from collections import Counter
from pathlib import Path

def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def main(root):
    pairs=read(root/'overlap/pairs_overlap25.csv'); summaries=read(root/'overlap/summary.csv'); strata=read(root/'overlap/strata.csv'); shifts=read(root/'shift/summary.csv'); details=read(root/'shift/domain_details.csv'); null=read(root/'shift/null_counts.csv')
    assert len({r['session'] for r in summaries})==9
    keys=('session','baseline','stage','epoch','state'); seen={}
    for p in pairs:
        a,b,c,d=map(float,(p['hpc_start_s'],p['hpc_stop_s'],p['bla_start_s'],p['bla_stop_s'])); overlap=min(b,d)-max(a,c)
        assert overlap>.025+1e-12 and abs(overlap*1000-float(p['overlap_ms']))<1e-6
        k=tuple(p[x] for x in keys); q=seen.setdefault(k,(set(),set())); assert p['hpc_id'] not in q[0] and p['bla_id'] not in q[1]; q[0].add(p['hpc_id']);q[1].add(p['bla_id'])
    counts=Counter(tuple(p[k] for k in ('session','baseline','stage')) for p in pairs)
    for x in summaries:
        selected=[r for r in strata if all(r[k]==x[k] for k in ('session','baseline','stage','method','threshold_ms'))]
        for col in ('hpc','bla','matched_hpc'): assert int(x[col])==sum(int(r[col]) for r in selected)
        if x['method']=='overlap' and float(x['threshold_ms'])==25: assert int(x['matched_hpc'])==counts[tuple(x[k] for k in ('session','baseline','stage'))]
    for x in shifts:
        ds=[r for r in details if all(r[k]==x[k] for k in ('session','baseline','period')) and (x['stage']=='sleep' or int(r['state'])=={'NREM':3,'REM':5}.get(x['stage']))]
        for name,source in [('hpc_events','hpc'),('bla_events','bla'),('observed_pairs','observed')]: assert int(x[name])==sum(int(r[source]) for r in ds)
        assert abs(float(x['clean_hours'])*3600-sum(float(r['clean_seconds']) for r in ds))<1e-6
        ns=[int(r['pairs']) for r in null if all(x[k]==r[k] for k in ('session','baseline','period','stage'))]
        if ns:
            assert len(ns)==999
            assert abs(float(x['null_mean'])-sum(ns)/len(ns))<1e-8
            assert abs(float(x['p_one_sided'])-(1+sum(v>=int(x['observed_pairs']) for v in ns))/(1+len(ns)))<1e-9
    print(f'PASS: {len(pairs)} pairs, {len(summaries)} overlap summaries, {len(shifts)} shift summaries')
if __name__=='__main__':main(Path(sys.argv[1]))
