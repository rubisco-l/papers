#!/usr/bin/env python3
"""Cross-check event flags from uncompressed peak times, summaries, and nulls."""
import csv,hashlib,sys
from collections import defaultdict
from pathlib import Path
import numpy as np

def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
out=Path(sys.argv[1]);root=Path(__file__).resolve().parents[3]
import json
meta=json.loads((out/'provenance.json').read_text());source=Path(meta['config']['input_run']);flags=read(out/'event_flags.csv');s=read(out/'summary.csv');null=read(out/'null_counts.csv');group=defaultdict(list)
for x in flags:group[x['session'],x['epoch'],x['region']].append(x)
for session in sorted({x['session'] for x in flags}):
    reg={r:read(source/session/(r+'_epoch_events.csv')) for r in ('HPC','BLA')}
    for ep in {x['epoch'] for x in flags if x['session']==session}:
        t={}
        for r in ('HPC','BLA'):
            f=group[session,ep,r];t[r]=np.array([float(reg[r][int(x['event_id'])-1]['peak_s']) for x in f]);assert all(reg[r][int(x['event_id'])-1]['epoch']==ep for x in f)
        for r,other in [('HPC','BLA'),('BLA','HPC')]:
            b=np.sort(t[other]);i=np.searchsorted(b,t[r]);dist=np.full(len(i),np.inf)
            if len(b):
                dist=np.minimum(np.abs(t[r]-b[np.minimum(i,len(b)-1)]),np.abs(t[r]-b[np.maximum(i-1,0)]))
            for window in (50,250,750):
                actual=np.array([str(x['near_'+str(window)+'ms']).lower() in ('true','1') for x in group[session,ep,r]]);assert np.array_equal(actual,dist<=window/1000+1e-12),(session,ep,r,window)
for x in s:
    selected=[y for y in flags if y['session']==x['session'] and y['period']==x['period'] and y['region']==x['denominator_region']];count=sum(str(y['near_'+x['half_window_ms']+'ms']).lower() in ('true','1') for y in selected);assert len(selected)==int(x['eligible_events']) and count==int(x['cooccurring_events'])
    zz=[int(y['cooccurring_events']) for y in null if all(y[k]==x[k] for k in ('session','period','denominator_region','half_window_ms'))];n=int(x['eligible_events'])
    if zz:
        assert len(zz)==1000 and n>0 and max(zz)<=n
        assert abs(float(x['shift_mean_fraction'])-np.mean(zz)/n)<1e-9
        assert abs(float(x['shift_p_one_sided'])-(1+sum(v>=count for v in zz))/1001)<1e-9
    if n:assert abs(float(x['observed_fraction'])-count/n)<1e-9
for x in read(out/'provenance_sha256.csv'):assert hashlib.sha256(Path(x['path']).read_bytes()).hexdigest()==x['sha256']
print('PASS',len(flags),'event flags against original times,',len(s),'directional summaries and null arithmetic')
