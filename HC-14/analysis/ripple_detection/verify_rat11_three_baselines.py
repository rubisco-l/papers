#!/usr/bin/env python3
"""Independent audit of matching, artifact partition and one-minute reuse."""
import argparse,csv,json,os,math
from pathlib import Path
import numpy as np

def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--source',type=Path);p.add_argument('--states-root',type=Path);a=p.parse_args();root=Path(__file__).resolve().parents[2];source=a.source or Path(os.environ.get('HC14_BASELINE_SOURCE') or root/'result/matlab_core_migration_20261125_04');states_root=a.states_root or root/'result/sleep_states_20261125_114614/sessions';out=read(a.run/'comparison.csv');diag=read(a.run/'baseline_diagnostics.csv');cand=read(source/'candidates.csv');refs={r['session']:Path(r['reference_run']) for r in read(source/'reference_manifest.csv')};total=0
    for s in sorted({r['session'] for r in out}):
        ref=refs[s];ref=ref if ref.is_absolute() else root/ref;params=json.loads((ref/'detector_parameters.json').read_text());epochs=np.array(params['intervals']);mask=read(ref/'artifact_intervals.csv');w=[r for r in cand if r['session']==s and int(r['selected_rank'])==1];assert len(w)==len(epochs);win={int(r['epoch']):(float(r['start_s']),float(r['end_s'])) for r in w};stem=a.data_root/s[:5]/s/s
        with Path(str(stem)+'.rip.evt').open() as f:author=np.array([float(line.split()[0])/1000 for line in f]).reshape(-1,3)
        st=read(states_root/s/'states_1s.csv');state=np.array([[float(z['start_s']),float(z['end_s']),int(z['buz_state'])] for z in st]);assert np.allclose(state[:-1,1],state[1:,0])
        def label(t):
            ix=np.searchsorted(state[:,0],t,side='right')-1;safe=np.maximum(ix,0);return np.where((ix>=0)&(t<state[safe,1]),state[safe,2],0)
        aw=label(author[:,1]);assert len([d for d in diag if d['session']==s])==len(epochs)*3
        for ep in range(1,len(epochs)+1):
            d={r['condition']:r for r in diag if r['session']==s and int(r['epoch'])==ep};left,right=epochs[ep-1];fs=float(params['fs']);n=round((right-left)*fs);clean=np.ones(n,dtype=bool);nrem=np.zeros(n,dtype=bool)
            def span(x,y):
                first=max(0,math.ceil((x-left)*fs-1e-7));last=min(n,math.ceil((y-left)*fs-1e-7));return slice(first,max(first,last))
            for z in mask:
                if int(z['epoch'])==ep:clean[span(float(z['start_s']),float(z['stop_s']))]=False
            for x,y,code in state:
                if code==3 and y>left and x<right:nrem[span(x,y)]=True
            assert abs(float(d['whole_clean']['baseline_seconds'])-np.count_nonzero(clean)/fs)<1e-6
            assert abs(float(d['nrem_clean']['baseline_seconds'])-np.count_nonzero(nrem&clean)/fs)<1e-6
            assert float(d['whole_clean']['baseline_seconds'])>=float(d['nrem_clean']['baseline_seconds'])>0;assert abs(float(d['one_minute']['baseline_seconds'])-60)<.002
        for mode in ('whole_clean','nrem_clean','one_minute'):
            E=read(a.run/s/mode/'detected_events.csv');events=np.array([[int(z['epoch']),float(z['start_s']),float(z['peak_s']),float(z['stop_s'])] for z in E]).reshape(-1,4);dw=label(events[:,2]);
            if mode=='one_minute':
                old=read(source/s/'fma_one_minute'/'detected_events.csv');assert len(old)==len(E);assert all((int(x['epoch']),float(x['start_s']),float(x['peak_s']),float(x['stop_s']))==(int(y['epoch']),float(y['start_s']),float(y['peak_s']),float(y['stop_s'])) for x,y in zip(old,E))
            else:
                for ep in range(1,len(epochs)+1):
                    C=read(a.run/s/mode/f'epoch{ep}_candidates.csv');kept=[z for z in C if z['artifact_overlap'] in ('0','false','False')];det=[z for z in E if int(z['epoch'])==ep];assert len(kept)==len(det);assert all(float(x['peak_s'])==float(y['peak_s']) for x,y in zip(kept,det))
            for row in [r for r in out if r['session']==s and r['condition']==mode]:
                codes=[3,5] if row['scope']=='sleep' else [3] if row['scope']=='NREM' else [5];A=D=M=0
                for ep,(left,right) in enumerate(epochs,1):
                    bad=np.array([[float(z['start_s']),float(z['stop_s'])] for z in mask if int(z['epoch'])==ep]).reshape(-1,2);aa=(author[:,1]>=left)&(author[:,1]<right);dd=events[:,0]==ep
                    for x,y in bad:aa &= ~((author[:,0]<y)&(author[:,2]>x));assert not np.any(dd&(events[:,1]<y)&(events[:,3]>x))
                    x,y=win[ep];aa &= ~((author[:,1]>=x)&(author[:,1]<y));dd &= ~((events[:,2]>=x)&(events[:,2]<y))
                    for statecode in codes:
                        av=author[aa&(aw==statecode),1];dv=events[dd&(dw==statecode),2];edges=[]
                        for i,t in enumerate(av):
                            lo=np.searchsorted(dv,t-.05,'left');hi=np.searchsorted(dv,t+.05,'right');edges.extend((abs(dv[j]-t),i,j) for j in range(lo,hi))
                        ua=set();ud=set();n=0
                        for _,i,j in sorted(edges):
                            if i not in ua and j not in ud:ua.add(i);ud.add(j);n+=1
                        A+=len(av);D+=len(dv);M+=n
                assert (A,D,M)==tuple(int(row[k]) for k in ('author_events','detected_events','matched')),(s,mode,row['scope'],A,D,M);total+=1
    print(f"PASS: {total} event comparisons; {len(set(r['session'] for r in out))} sessions, candidate/mask partitions, one-minute reuse, and baseline durations")
if __name__=='__main__':main()
