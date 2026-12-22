#!/usr/bin/env python3
"""Independent NumPy/stdlib audit of the MATLAB baseline-rule comparison."""
import argparse, csv, json, os
from pathlib import Path
import numpy as np

def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--source',type=Path);a=p.parse_args()
    root=Path(__file__).resolve().parents[2];old=a.source or Path(os.environ.get('HC14_BASELINE_SOURCE') or root/'result/matlab_core_migration_20261125_04');candidates=rows(old/'candidates.csv');windows=rows(a.run/'selected_windows.csv');methods=['bursts','energy','variation','combined'];expected={}
    for s in sorted(set(x['session'] for x in windows)):
        for ep in (1,2):
            w=[x for x in windows if x['session']==s and int(x['epoch'])==ep];c=[x for x in candidates if x['session']==s and int(x['epoch'])==ep and int(x['eligible'])==1];assert len(w)==4
            vals=np.array([[float(x[k]) for k in ('initial_burst_proxy_count','median_band_power','power_robust_sd')] for x in c]);times=np.array([float(x['start_s']) for x in c]);ranks=np.zeros_like(vals)
            for j in range(3): ranks[np.lexsort((times,vals[:,j])),j]=np.arange(1,len(c)+1)
            score=np.column_stack([vals,ranks.mean(axis=1)])
            for j,method in enumerate(methods):
                win=next(x for x in w if x['method']==method);i=np.lexsort((times,score[:,j]))[0];assert float(win['start_s'])==times[i] and abs(float(win['score'])-score[i,j])<1e-8
        state=rows(root/'result/sleep_states_20261125_114614/sessions'/s/'states_1s.csv');st=np.array([[float(r['start_s']),float(r['end_s']),int(r['buz_state'])] for r in state]);assert np.allclose(st[1:,0],st[:-1,1]);
        def states(t):
            i=np.searchsorted(st[:,0],t,side='right')-1;safe=np.maximum(i,0);return np.where((i>=0)&(t<st[safe,1]),st[safe,2],0)
        stem=a.data_root/s[:5]/s/s
        with Path(str(stem)+'.rip.evt').open() as f: lines=[float(x.split()[0])/1000 for x in f]
        arr=np.array(lines).reshape(-1,3);aw=states(arr[:,1]);maskrows=rows(old/s/'epoch'/'artifact_intervals.csv');params=json.loads((old/s/'epoch'/'detector_parameters.json').read_text());epochs=np.asarray(params['intervals']);
        for detector in ('buz','fma'):
            table=a.run/('comparison.csv' if detector=='buz' else 'comparison_fma.csv')
            if not table.is_file():continue
            for row in [r for r in rows(table) if r['session']==s]:
                method=row['method'];source=row.get('event_source','new');directory=(old/s/source.split(':',1)[1] if source.startswith('reused:') else a.run/s/(method if detector=='buz' else 'fma_'+method));evrows=rows(directory/'detected_events.csv');ev=np.array([[int(r['epoch']),float(r['start_s']),float(r['peak_s']),float(r['stop_s'])] for r in evrows]).reshape(-1,4);dw=states(ev[:,2]);A=D=M=0;codes=[3,5] if row['scope']=='sleep' else [3]
                for ep,(left,right) in enumerate(epochs,1):
                    mask=np.array([[float(z['start_s']),float(z['stop_s'])] for z in maskrows if int(z['epoch'])==ep]).reshape(-1,2);keep=(arr[:,1]>=left)&(arr[:,1]<right)&np.isin(aw,codes);de=(ev[:,0]==ep)&np.isin(dw,codes)
                    for start,stop in mask:keep &= ~((arr[:,0]<stop)&(arr[:,2]>start))
                    for start in set(float(z['start_s']) for z in windows if z['session']==s and int(z['epoch'])==ep):keep &= ~((arr[:,1]>=start)&(arr[:,1]<start+60));de &= ~((ev[:,2]>=start)&(ev[:,2]<start+60))
                    for statecode in codes:
                        aa=arr[keep&(aw==statecode),1];dd=ev[de&(dw==statecode),2];edges=[]
                        for i,t in enumerate(aa):
                            lo=np.searchsorted(dd,t-.05,'left');hi=np.searchsorted(dd,t+.05,'right')
                            edges.extend((abs(dd[j]-t),i,j) for j in range(lo,hi))
                        ua=set();ud=set();matched=0
                        for _,i,j in sorted(edges):
                            if i not in ua and j not in ud:ua.add(i);ud.add(j);matched+=1
                        A+=len(aa);D+=len(dd);M+=matched
                assert (A,D,M)==tuple(int(row[k]) for k in ('author_events','detected_events','matched')),(s,detector,method,row['scope'],A,D,M)
                assert abs(float(row['f1'])-2*M/(A+D))<1e-10
                expected[(s,detector,method,row['scope'])]=(A,D,M)
    print(f'PASS: 24 selection decisions and {len(expected)} heldout comparisons independently recomputed')
if __name__=='__main__':main()
