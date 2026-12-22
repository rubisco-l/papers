#!/usr/bin/env python3
"""HC-14 cross-region temporal overlap; see overlap README for definitions."""
import argparse, bisect, csv, datetime, hashlib, json, subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p, rows, fields=None):
    if not rows and fields is None: return
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0])); w.writeheader(); w.writerows(rows)
def matching(h,b,threshold):
    """Maximum total overlap, ordered one-to-one, sparse weighted chain DP."""
    stops=[x['stop_s'] for x in b]; tree=[(0.,-1)]*(len(b)+1); nodes=[]
    def query(j):
        best=(0.,-1)
        while j:
            if tree[j][0]>best[0]: best=tree[j]
            j-=j&-j
        return best
    def update(j,v):
        j+=1
        while j<len(tree):
            if v[0]>tree[j][0]: tree[j]=v
            j+=j&-j
    for i,x in enumerate(h):
        pending=[]
        for j in range(bisect.bisect_right(stops,x['start_s']+threshold),len(b)):
            y=b[j]
            if y['start_s']>=x['stop_s']-threshold: break
            ov=min(x['stop_s'],y['stop_s'])-max(x['start_s'],y['start_s'])
            if ov<=threshold+1e-12: continue
            score,prev=query(j); nodes.append((i,j,ov,prev)); pending.append((j,(score+ov,len(nodes)-1)))
        for j,v in pending: update(j,v)
    idx=query(len(b))[1]; pairs=[]
    while idx!=-1:
        i,j,ov,idx=nodes[idx]; pairs.append((i,j,ov))
    return pairs[::-1]
def main():
    p=argparse.ArgumentParser(); p.add_argument('--config',type=Path,default=Path(__file__).with_name('overlap_config.json')); p.add_argument('--output',type=Path,required=True); a=p.parse_args()
    cfg=json.loads(a.config.read_text()); source=ROOT/cfg['input_run']; states=ROOT/cfg['states_dir']; out=a.output
    if out.exists(): raise SystemExit('Output already exists: '+str(out))
    out.mkdir(parents=True); inputs=[a.config,Path(__file__)]; summaries=[]; allpairs=[]; exclusions=[]
    for session in cfg['sessions']:
        d=source/session; sp=states/session/'states_1s.csv'; st=read(sp); inputs.append(sp)
        starts=np.array([float(r['start_s']) for r in st]); ends=np.array([float(r['end_s']) for r in st]); labels=np.array([int(r['buz_state']) for r in st]); assert np.all(starts[1:]>=ends[:-1]-1e-8)
        params=[d/(r+'_parameters.json') for r in ('HPC','BLA')]; q=[json.loads(x.read_text()) for x in params]; inputs+=params; assert q[0]['intervals']==q[1]['intervals']; epochs=q[0]['intervals']
        masks=[]
        for region in ('HPC','BLA'):
            path=d/(region+'_artifact_intervals.csv'); inputs.append(path); masks.extend((float(r['start_s']),float(r['stop_s'])) for r in read(path))
        masks.sort(); merged=[]
        for l,r in masks:
            if merged and l<=merged[-1][1]: merged[-1][1]=max(r,merged[-1][1])
            else: merged.append([l,r])
        ms=[x[1] for x in merged]
        def masked(x):
            i=bisect.bisect_right(ms,x['start_s']); return i<len(merged) and merged[i][0]<x['stop_s']
        for mode in cfg['baselines']:
            data={}
            for region in ('HPC','BLA'):
                path=d/(region+'_'+mode+'_events.csv'); inputs.append(path); events=[]; removed=0
                for k,r in enumerate(read(path),1):
                    x={t:float(r[t]) for t in ('start_s','peak_s','stop_s')}; x['epoch']=int(r['epoch']); x['id']=k
                    assert x['start_s']<=x['peak_s']<=x['stop_s']; ep=x['epoch']-1; assert 0<=ep<len(epochs) and epochs[ep][0]<=x['peak_s']<epochs[ep][1]
                    if masked(x): removed+=1; continue
                    i=int(np.searchsorted(starts,x['peak_s'],side='right')-1); x['state']=int(labels[i]) if i>=0 and x['peak_s']<ends[i] else 0; events.append(x)
                events.sort(key=lambda x:(x['epoch'],x['start_s'])); data[region]=events
                exclusions.append(dict(session=session,baseline=mode,region=region,removed_by_union_mask=removed,retained=len(events)))
            for stage,codes in [('NREM',(3,)),('REM',(5,)),('sleep',(3,5))]:
                for ep in range(1,len(epochs)+1):
                    for state in codes:
                        h=[x for x in data['HPC'] if x['epoch']==ep and x['state']==state]; b=[x for x in data['BLA'] if x['epoch']==ep and x['state']==state]
                        assert all(h[i]['stop_s']<=h[i+1]['stop_s'] for i in range(len(h)-1)); assert all(b[i]['stop_s']<=b[i+1]['stop_s'] for i in range(len(b)-1))
                        for threshold in cfg['overlap_ms']:
                            pairs=matching(h,b,threshold/1000); summaries.append(dict(session=session,baseline=mode,stage=stage,epoch=ep,state=state,method='overlap',threshold_ms=threshold,hpc=len(h),bla=len(b),matched_hpc=len(pairs),matched_bla=len(pairs)))
                            if threshold==25:
                                assert len({i for i,j,v in pairs})==len(pairs)==len({j for i,j,v in pairs})
                                for i,j,ov in pairs:
                                    x,y=h[i],b[j]; allpairs.append(dict(session=session,baseline=mode,stage=stage,epoch=ep,state=state,hpc_id=x['id'],bla_id=y['id'],hpc_start_s=x['start_s'],hpc_peak_s=x['peak_s'],hpc_stop_s=x['stop_s'],bla_start_s=y['start_s'],bla_peak_s=y['peak_s'],bla_stop_s=y['stop_s'],overlap_ms=ov*1000,peak_lag_ms=(y['peak_s']-x['peak_s'])*1000))
                        peaks=sorted(x['peak_s'] for x in b)
                        for window in cfg['peak_windows_ms']:
                            n=0
                            for x in h:
                                j=bisect.bisect_left(peaks,x['peak_s']); near=min((abs(peaks[k]-x['peak_s']) for k in (j-1,j) if 0<=k<len(peaks)),default=float('inf')); n+=near<=window/1000+1e-12
                            summaries.append(dict(session=session,baseline=mode,stage=stage,epoch=ep,state=state,method='peak',threshold_ms=window,hpc=len(h),bla=len(b),matched_hpc=n,matched_bla=''))
        print(session,flush=True)
    grouped={}
    for x in summaries:
        key=tuple(x[k] for k in ('session','baseline','stage','method','threshold_ms'))
        if key not in grouped: grouped[key]=dict(zip(('session','baseline','stage','method','threshold_ms'),key),hpc=0,bla=0,matched_hpc=0,matched_bla=0)
        z=grouped[key]
        for k in ('hpc','bla','matched_hpc'): z[k]+=x[k]
        if x['method']=='overlap': z['matched_bla']+=x['matched_bla']
    table=[]
    for z in grouped.values():
        z['hpc_fraction']=z['matched_hpc']/z['hpc'] if z['hpc'] else ''; z['bla_fraction']=z['matched_bla']/z['bla'] if z['method']=='overlap' and z['bla'] else ''
        if z['method']=='peak': z['matched_bla']=''
        table.append(z)
    write(out/'summary.csv',table); write(out/'strata.csv',summaries); write(out/'pairs_overlap25.csv',allpairs); write(out/'mask_exclusions.csv',exclusions)
    fig,axs=plt.subplots(1,2,figsize=(12,4),sharey=True)
    for ax,stage in zip(axs,['NREM','REM']):
        v=[z for z in table if z['baseline']=='epoch' and z['stage']==stage and z['method']=='overlap' and z['threshold_ms']==25]; ax.bar(range(len(v)),[z['hpc_fraction'] for z in v]); ax.set_xticks(range(len(v)),[z['session'].replace('Rat','R') for z in v],rotation=55,ha='right'); ax.set_title(stage); ax.set_ylim(0,1); ax.set_ylabel('Fraction of HPC events paired');
    fig.suptitle('HPC–BLA interval overlap >25 ms; epoch baseline'); fig.tight_layout(); fig.savefig(out/'overlap_by_session.png',dpi=160); plt.close(fig)
    meta={'created':datetime.datetime.now().astimezone().isoformat(),'config':cfg,'git_head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'inputs_sha256':{str(x.resolve()):sha(x) for x in inputs},'method':'Both events must avoid union of regional masks; same epoch and same state by peak; strict overlap > threshold, ordered maximum total overlap; peak proximity permits reuse. Sleep combines within-state results; no cross-state pairs.','limitations':['BLA single-contact high-frequency events not validated local ripples','automatic states unvalidated','masks and thresholds exploratory','no noise control','peak is filtered signal negative trough','not tested against chance','two animals; sessions not independent']}; (out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__': main()
