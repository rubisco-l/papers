#!/usr/bin/env python3
"""Independent standard-library/NumPy audit of within-epoch MATLAB results."""
import argparse,csv,json,os
from pathlib import Path
import numpy as np

def read(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))
def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--source',type=Path);p.add_argument('--states-root',type=Path);p.add_argument('--session',default='Rat11-20150321');p.add_argument('--epoch',type=int,default=2);p.add_argument('--quantiles',type=float,nargs='+',default=[0,.25,.5,.75,1]);a=p.parse_args();root=Path(__file__).resolve().parents[2];source=a.source or Path(os.environ.get('HC14_BASELINE_SOURCE') or root/'result/matlab_core_migration_20261125_04');cand=read(a.run/'candidate_baselines.csv');selected=read(a.run/'selected_baselines.csv');table=read(a.run/'comparison.csv');s=a.session;ep=a.epoch
    times=np.array([float(x['start_s']) for x in cand]);sd=np.array([float(x['sd_smoothed_power']) for x in cand]);order=np.lexsort((times,sd));pos=np.floor(1+(len(cand)-1)*np.array(a.quantiles)+.5).astype(int)-1;expected=set(times[order[pos]])|{float(next(x['start_s'] for x in selected if int(x['is_original']))) };assert expected==set(float(x['start_s']) for x in selected)
    stem=a.data_root/s[:5]/s/s
    with Path(str(stem)+'.rip.evt').open() as f:author=np.array([float(x.split()[0])/1000 for x in f]).reshape(-1,3)
    for x in cand:
        count=int(np.sum((author[:,1]>=float(x['start_s']))&(author[:,1]<float(x['end_s']))));assert count==int(x['author_peaks_in_window'])
    states_root=a.states_root or root/'result/sleep_states_20261125_114614/sessions';st=read(states_root/s/'states_1s.csv');states=np.array([[float(z['start_s']),float(z['end_s']),int(z['buz_state'])] for z in st]);assert np.allclose(states[:-1,1],states[1:,0]);
    def label(t):
        ix=np.searchsorted(states[:,0],t,side='right')-1;safe=np.maximum(ix,0);return np.where((ix>=0)&(t<states[safe,1]),states[safe,2],0)
    aw=label(author[:,1]);mask=read(source/s/'epoch'/'artifact_intervals.csv');bad=np.array([[float(x['start_s']),float(x['stop_s'])] for x in mask if int(x['epoch'])==ep]).reshape(-1,2);params=json.loads((source/s/'epoch'/'detector_parameters.json').read_text());left,right=params['intervals'][ep-1];ok=(author[:,1]>=left)&(author[:,1]<right)&np.isin(aw,[3,5])
    for a1,b1 in bad:ok &= ~((author[:,0]<b1)&(author[:,2]>a1))
    for w in selected:ok &= ~((author[:,1]>=float(w['start_s']))&(author[:,1]<float(w['end_s'])))
    for row in table:
        bid=int(row['baseline_id']);events=read(a.run/f'baseline_{bid:02d}_events.csv');e=np.array([[float(x['start_s']),float(x['peak_s']),float(x['stop_s'])] for x in events]).reshape(-1,3);dw=label(e[:,1]);dk=np.isin(dw,[3,5]);
        for w in selected:dk &= ~((e[:,1]>=float(w['start_s']))&(e[:,1]<float(w['end_s'])))
        A=D=M=0
        for state in ([3] if row['scope']=='NREM' else [3,5]):
            aa=author[ok&(aw==state),1];dd=e[dk&(dw==state),1];edges=[]
            for i,t in enumerate(aa):
                l=np.searchsorted(dd,t-.05,'left');r=np.searchsorted(dd,t+.05,'right');edges.extend((abs(dd[j]-t),i,j) for j in range(l,r))
            ua=set();ud=set();m=0
            for _,i,j in sorted(edges):
                if i not in ua and j not in ud:ua.add(i);ud.add(j);m+=1
            A+=len(aa);D+=len(dd);M+=m
        assert (A,D,M)==tuple(int(row[k]) for k in ('author_events','detected_events','matched')),(row['baseline_id'],row['scope'],A,D,M)
    print(f'PASS: {len(cand)} candidate author counts, {len(selected)} prespecified selections and {len(table)} common-heldout comparisons')
if __name__=='__main__':main()
