#!/usr/bin/env python3
"""Independent arithmetic and boundary checks for the shift results."""
import csv, sys
from pathlib import Path
import numpy as np
from shift_overlap import shifted, count, segments, period_labels

def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
# Synthetic states: gap and mask must prevent cross-boundary event placement.
states=[{'start_s':str(i),'end_s':str(i+1),'buz_state':'3' if i<4 or i>=6 else '5'} for i in range(10)]
s=segments(states,[[0,10]],1,3,[(1.5,2.5)])
assert s==[(0.,1.5),(2.5,4.),(6.,10.)],s
cum=np.array([0.,1.5,3.,7.]); b=[{'start_s':.1,'stop_s':.3,'seg':0},{'start_s':1.3,'stop_s':1.5,'seg':0}]
assert len(shifted(b,cum,.1))==1 # one crosses an artificial join
assert count([{'start_s':1.46,'stop_s':1.5,'seg':0}],[{'start_s':1.46,'stop_s':1.50,'seg':1}],.025)==0
out=Path(sys.argv[1]); summary=read(out/'summary.csv'); null=read(out/'null_counts.csv'); detail=read(out/'domain_details.csv')
for x in summary:
    d=[r for r in detail if all(r[k]==x[k] for k in ('session','baseline','period')) and (x['stage']=='sleep' or int(r['state'])==({'NREM':3,'REM':5}.get(x['stage'])))]
    for field,key in (('hpc_events','hpc'),('bla_events','bla'),('observed_pairs','observed')): assert int(x[field])==sum(int(r[key]) for r in d)
    assert abs(float(x['clean_hours'])*3600-sum(float(r['clean_seconds']) for r in d))<1e-6
    assert int(x['observed_pairs'])<=min(int(x['hpc_events']),int(x['bla_events']))
    z=[int(r['pairs']) for r in null if all(r[k]==x[k] for k in ('session','baseline','period','stage'))]
    if z:
        assert len(z)==999 and abs(float(x['null_mean'])-np.mean(z))<1e-9
        assert abs(float(x['p_one_sided'])-(1+sum(v>=int(x['observed_pairs']) for v in z))/(1+len(z)))<1e-12
print('PASS: simulated state/mask/shift boundaries and all saved exposure, count and Monte Carlo p-value calculations')
