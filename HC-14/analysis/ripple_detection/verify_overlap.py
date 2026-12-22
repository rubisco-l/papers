#!/usr/bin/env python3
"""Check sparse matching against dense dynamic programming and saved totals."""
import csv, random, sys
from pathlib import Path
from analyze_overlap import matching

def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def dense(h,b,t):
    a=[[0.]*(len(b)+1) for _ in range(len(h)+1)]
    for i,x in enumerate(h,1):
        for j,y in enumerate(b,1):
            ov=min(x['stop_s'],y['stop_s'])-max(x['start_s'],y['start_s'])
            a[i][j]=max(a[i-1][j],a[i][j-1],a[i-1][j-1]+ov if ov>t+1e-12 else 0)
    return a[-1][-1]
rng=random.Random(1234)
for _ in range(1000):
    groups=[]
    for z in range(2):
        pos=0.; events=[]
        for k in range(rng.randrange(15)):
            pos+=rng.random()*.1; duration=.02+rng.random()*.11; events.append({'start_s':pos,'stop_s':pos+duration}); pos+=duration
        groups.append(events)
    for t in (.015,.025,.035):
        actual=sum(v for _,_,v in matching(*groups,t)); expected=dense(*groups,t); assert abs(actual-expected)<1e-9,(actual,expected)
out=Path(sys.argv[1]); summary=read(out/'summary.csv'); strata=read(out/'strata.csv'); pairs=read(out/'pairs_overlap25.csv')
for r in summary:
    ss=[x for x in strata if all(x[k]==r[k] for k in ('session','baseline','stage','method','threshold_ms'))]
    for key in ('hpc','bla','matched_hpc'): assert int(r[key])==sum(int(x[key]) for x in ss)
    assert int(r['matched_hpc'])<=int(r['hpc'])
    if r['method']=='overlap':
        assert int(r['matched_bla'])==int(r['matched_hpc'])<=int(r['bla'])
        if r['threshold_ms']=='25':
            pp=[x for x in pairs if all(x[k]==r[k] for k in ('session','baseline','stage'))]; assert len(pp)==int(r['matched_hpc'])
            assert all(float(x['overlap_ms'])>25+1e-9 for x in pp)
            for key in ('hpc_id','bla_id'): assert len({x[key] for x in pp})==len(pp)
print('PASS: 3000 randomized dense-DP comparisons, pair uniqueness, overlap and aggregate checks')
