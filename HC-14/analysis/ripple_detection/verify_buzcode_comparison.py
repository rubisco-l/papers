#!/usr/bin/env python3
"""Independently audit Buzcode vs FMA masks, event partitions and pairing."""
import argparse,csv,json,os,math
from pathlib import Path
import numpy as np

def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def pairs(x,y):
    edges=[]
    for i,t in enumerate(x):
        lo=np.searchsorted(y,t-.05,'left');hi=np.searchsorted(y,t+.05,'right');edges.extend((abs(y[j]-t),i,j) for j in range(lo,hi))
    used_x=set();used_y=set();n=0
    for _,i,j in sorted(edges):
        if i not in used_x and j not in used_y:used_x.add(i);used_y.add(j);n+=1
    return n

def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--fma-run',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--source',type=Path,required=True);p.add_argument('--states-root',type=Path,required=True);a=p.parse_args();root=Path(__file__).resolve().parents[2];out=read(a.run/'comparison.csv');overlap=read(a.run/'detector_overlap.csv');diag=read(a.run/'baseline_diagnostics.csv');fd=read(a.fma_run/'baseline_diagnostics.csv');cand=read(a.source/'candidates.csv');refs={r['session']:Path(r['reference_run']) for r in read(a.source/'reference_manifest.csv')};total=0
    for s in sorted({r['session'] for r in out}):
        ref=refs[s] if refs[s].is_absolute() else root/refs[s];par=json.loads((ref/'detector_parameters.json').read_text());epochs=np.array(par['intervals']);mask=read(ref/'artifact_intervals.csv');w=[r for r in cand if r['session']==s and int(r['selected_rank'])==1];assert len(w)==len(epochs);win={int(r['epoch']):(float(r['start_s']),float(r['end_s'])) for r in w};stem=a.data_root/s[:5]/s/s
        with Path(str(stem)+'.rip.evt').open() as f:author=np.array([float(line.split()[0])/1000 for line in f]).reshape(-1,3)
        st=read(a.states_root/s/'states_1s.csv');state=np.array([[float(z['start_s']),float(z['end_s']),int(z['buz_state'])] for z in st]);assert np.allclose(state[:-1,1],state[1:,0])
        def label(t):
            ix=np.searchsorted(state[:,0],t,side='right')-1;safe=np.maximum(ix,0);return np.where((ix>=0)&(t<state[safe,1]),state[safe,2],0)
        aw=label(author[:,1]);
        for ep in range(1,len(epochs)+1):
            d={r['condition']:r for r in diag if r['session']==s and int(r['epoch'])==ep};f={r['condition']:r for r in fd if r['session']==s and int(r['epoch'])==ep};left,right=epochs[ep-1];fs=float(par['fs']);n=round((right-left)*fs);clean=np.ones(n,dtype=bool);nrem=np.zeros(n,dtype=bool)
            def span(x,y):
                first=max(0,math.ceil((x-left)*fs-1e-7));last=min(n,math.ceil((y-left)*fs-1e-7));return slice(first,max(first,last))
            for z in mask:
                if int(z['epoch'])==ep:clean[span(float(z['start_s']),float(z['stop_s']))]=False
            for x,y,code in state:
                if code==3 and y>left and x<right:nrem[span(x,y)]=True
            assert abs(float(d['whole_clean']['baseline_seconds'])-np.count_nonzero(clean)/fs)<1e-6;assert abs(float(d['nrem_clean']['baseline_seconds'])-np.count_nonzero(nrem&clean)/fs)<1e-6
            for mode in ('whole_clean','nrem_clean','one_minute'):
                assert abs(float(d[mode]['baseline_seconds'])-float(f[mode]['baseline_seconds']))<1e-8
                for key in ('mean_power','sd_power'):
                    assert abs(float(d[mode][key])-float(f[mode][key]))<max(.2,1e-6*abs(float(f[mode][key])))
        for mode in ('whole_clean','nrem_clean','one_minute'):
            er=read(a.run/s/mode/'detected_events.csv');fr=read(a.fma_run/s/mode/'detected_events.csv');E=np.array([[int(z['epoch']),float(z['start_s']),float(z['peak_s']),float(z['stop_s'])] for z in er]).reshape(-1,4);F=np.array([[int(z['epoch']),float(z['start_s']),float(z['peak_s']),float(z['stop_s'])] for z in fr]).reshape(-1,4);dw=label(E[:,2]);fw=label(F[:,2]);
            for ep in range(1,len(epochs)+1):
                C=read(a.run/s/mode/f'epoch{ep}_candidates.csv');kept=[z for z in C if z['artifact_overlap'] in ('0','false','False')];det=[z for z in er if int(z['epoch'])==ep];assert len(kept)==len(det);assert all(float(x['peak_s'])==float(y['peak_s']) for x,y in zip(kept,det))
            for row in [r for r in out if r['session']==s and r['condition']==mode]:
                pairrow=next(r for r in overlap if r['session']==s and r['condition']==mode and r['scope']==row['scope']);codes=[3,5] if row['scope']=='sleep' else [3] if row['scope']=='NREM' else [5];A=D=M=NF=NB=SH=0
                for ep,(left,right) in enumerate(epochs,1):
                    bad=np.array([[float(z['start_s']),float(z['stop_s'])] for z in mask if int(z['epoch'])==ep]).reshape(-1,2);aa=(author[:,1]>=left)&(author[:,1]<right);dd=E[:,0]==ep;ff=F[:,0]==ep
                    for x,y in bad:
                        aa &= ~((author[:,0]<y)&(author[:,2]>x));assert not np.any(dd&(E[:,1]<y)&(E[:,3]>x));assert not np.any(ff&(F[:,1]<y)&(F[:,3]>x))
                    x,y=win[ep];aa &= ~((author[:,1]>=x)&(author[:,1]<y));dd &= ~((E[:,2]>=x)&(E[:,2]<y));ff &= ~((F[:,2]>=x)&(F[:,2]<y))
                    for statecode in codes:
                        av=author[aa&(aw==statecode),1];dv=E[dd&(dw==statecode),2];fv=F[ff&(fw==statecode),2];A+=len(av);D+=len(dv);M+=pairs(av,dv);NF+=len(fv);NB+=len(dv);SH+=pairs(fv,dv)
                assert (A,D,M)==tuple(int(row[k]) for k in ('author_events','detected_events','matched')),(s,mode,row['scope']);assert (NF,NB,SH)==tuple(int(pairrow[k]) for k in ('fma_events','buz_events','matched_between_detectors')),(s,mode,row['scope'],'detector pair');total+=1
    print(f"PASS: {total} author comparisons and detector pairings across {len(set(r['session'] for r in out))} sessions, baseline masks/SD and candidate partitions")
if __name__=='__main__':main()
