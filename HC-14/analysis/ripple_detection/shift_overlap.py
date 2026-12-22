#!/usr/bin/env python3
"""State-restricted circular shifts of BLA events, with pre/post sleep rates."""
import argparse, bisect, csv, datetime, hashlib, json, subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from analyze_overlap import matching
ROOT=Path(__file__).resolve().parents[2]
def read(p):
    with p.open(newline='') as f: return list(csv.DictReader(f))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
def segments(states, epochs, ep, state, masks):
    left,right=epochs[ep-1]; good=[]
    for x in states:
        if int(x['buz_state'])!=state: continue
        a=max(left,float(x['start_s'])); b=min(right,float(x['end_s']))
        if b<=a: continue
        if good and a<=good[-1][1]+1e-8: good[-1][1]=max(good[-1][1],b)
        else: good.append([a,b])
    result=[]
    for a,b in good:
        pos=a
        for l,r in masks:
            if r<=pos: continue
            if l>=b: break
            if l>pos: result.append((pos,min(l,b)))
            pos=max(pos,r)
            if pos>=b: break
        if pos<b: result.append((pos,b))
    return [(a,b) for a,b in result if b>a]
def load_events(path,ep,segs):
    starts=[x[0] for x in segs]; cum=np.r_[0,np.cumsum([b-a for a,b in segs])]; out=[]
    for k,x in enumerate(read(path),1):
        if int(x['epoch'])!=ep: continue
        a,p,b=(float(x[t]) for t in ('start_s','peak_s','stop_s')); i=bisect.bisect_right(starts,a)-1
        if i<0 or b>segs[i][1]+1e-9: continue
        out.append({'start_s':cum[i]+a-segs[i][0],'peak_s':cum[i]+p-segs[i][0],'stop_s':cum[i]+b-segs[i][0],'seg':i,'id':k})
    out.sort(key=lambda x:x['start_s']); return out,cum
def count(h,b,threshold):
    # Compressed time has artificial joins: discard pairs across joins.
    # Events occupy disjoint segments, so ordered matching per segment is exact.
    total=0; hg={}; bg={}
    for x in h: hg.setdefault(x['seg'],[]).append(x)
    for x in b: bg.setdefault(x['seg'],[]).append(x)
    for k in hg.keys() & bg.keys(): total+=len(matching(hg[k],bg[k],threshold))
    return total
def shifted(b,cum,offset):
    total=cum[-1]; ret=[]
    for x in b:
        a=(x['start_s']+offset)%total; duration=x['stop_s']-x['start_s']; stop=a+duration
        if stop>total+1e-9: continue
        i=int(np.searchsorted(cum,a,side='right')-1)
        if i>=len(cum)-1 or stop>cum[i+1]+1e-9: continue
        ret.append({'start_s':a,'stop_s':stop,'seg':i})
    ret.sort(key=lambda x:x['start_s']); return ret
def period_labels(path,epochs):
    lines=path.read_text().splitlines(); parsed=[]
    for k in range(0,len(lines),2):
        a,la=lines[k].split(maxsplit=1); b,lb=lines[k+1].split(maxsplit=1); assert 'beginning' in la.lower() and 'end' in lb.lower(); parsed.append((float(a)/1000,float(b)/1000,la.lower()))
    runs=[(a,b) for a,b,label in parsed if '-run' in label and '-prerun' not in label and '-postrun' not in label and any(y<=a+1e-5 for x,y in epochs) and any(x>=b-1e-5 for x,y in epochs)]; assert len(runs)==1
    labels=[]
    for a,b in epochs:
        hits=[label for x,y,label in parsed if abs(x-a)<1e-5 and abs(y-b)<1e-5]; assert len(hits)==1 and 'sleep' in hits[0]
        label=hits[0]; period='pre' if b<=runs[0][0]+1e-5 else 'post' if a>=runs[0][1]-1e-5 else None; assert period
        assert ('presleep' not in label or period=='pre') and ('postsleep' not in label or period=='post'); labels.append(period)
    return labels

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--config',type=Path,default=Path(__file__).with_name('shift_config.json')); ap.add_argument('--data-root',type=Path,required=True); ap.add_argument('--output',type=Path,required=True); a=ap.parse_args(); cfg=json.loads(a.config.read_text()); out=a.output
    if out.exists(): raise SystemExit('Output already exists')
    out.mkdir(parents=True); rng=np.random.default_rng(cfg['seed']); source=ROOT/cfg['input_run']; statepath=ROOT/cfg['states_dir']; inputs=[a.config,Path(__file__),Path(__file__).with_name('analyze_overlap.py')]; records=[]; nullrows=[]; details=[]
    for session in cfg['sessions']:
        d=source/session; stpath=statepath/session/'states_1s.csv'; states=read(stpath); inputs.append(stpath); ps=[d/(region+'_parameters.json') for region in ('HPC','BLA')]; q=[json.loads(p.read_text()) for p in ps]; inputs+=ps; assert q[0]['intervals']==q[1]['intervals']; epochs=q[0]['intervals']; cat=a.data_root/session[:5]/session/(session+'.cat.evt'); periods=period_labels(cat,epochs); inputs.append(cat)
        masks=[]
        for region in ('HPC','BLA'):
            p=d/(region+'_artifact_intervals.csv'); inputs.append(p); masks.extend((float(x['start_s']),float(x['stop_s'])) for x in read(p))
        masks.sort(); merged=[]
        for l,r in masks:
            if merged and l<=merged[-1][1]: merged[-1][1]=max(r,merged[-1][1])
            else: merged.append([l,r])
        domains={(ep,state):segments(states,epochs,ep,state,merged) for ep in range(1,len(epochs)+1) for state in (3,5)}
        for baseline in cfg['baselines']:
            files=[d/(region+'_'+baseline+'_events.csv') for region in ('HPC','BLA')]; inputs+=files; parts={}
            for (ep,state),segs in domains.items():
                h,cum=load_events(files[0],ep,segs); b,cum2=load_events(files[1],ep,segs); assert np.array_equal(cum,cum2); T=float(cum[-1]); obs=count(h,b,cfg['overlap_ms']/1000); null=np.zeros(cfg['iterations'],dtype=int); retained=np.zeros(cfg['iterations'],dtype=int)
                if T<=2*cfg['minimum_shift_s']:
                    valid=False
                else:
                    valid=True
                    offsets=rng.uniform(cfg['minimum_shift_s'],T-cfg['minimum_shift_s'],cfg['iterations'])
                    for i,offset in enumerate(offsets):
                        bs=shifted(b,cum,offset); retained[i]=len(bs); null[i]=count(h,bs,cfg['overlap_ms']/1000)
                parts[ep,state]={'T':T,'obs':obs,'null':null,'valid':valid,'h':len(h),'b':len(b),'retained':retained}
                details.append(dict(session=session,baseline=baseline,epoch=ep,period=periods[ep-1],state=state,clean_seconds=T,hpc=len(h),bla=len(b),observed=obs,segments=len(segs),null_valid=valid,shifted_bla_mean=float(retained.mean()) if valid else ''))
            for period in ('pre','post'):
                for stage,scodes in [('NREM',(3,)),('REM',(5,)),('sleep',(3,5))]:
                    pp=[parts[ep,state] for ep in range(1,len(epochs)+1) if periods[ep-1]==period for state in scodes]; assert pp
                    n=sum(x['obs'] for x in pp); h=sum(x['h'] for x in pp); b=sum(x['b'] for x in pp); duration=sum(x['T'] for x in pp); valid=all(x['valid'] for x in pp); null=sum((x['null'] for x in pp),np.zeros(cfg['iterations'],dtype=int))
                    row=dict(session=session,baseline=baseline,period=period,stage=stage,clean_hours=duration/3600,hpc_events=h,bla_events=b,observed_pairs=n,pairs_per_hour=n*3600/duration if duration else '',hpc_fraction=n/h if h else '',bla_fraction=n/b if b else '',null_mean=float(null.mean()) if valid else '',null_p95=float(np.quantile(null,.95)) if valid else '',p_one_sided=(1+int(np.count_nonzero(null>=n)))/(1+len(null)) if valid else '',null_mean_bla_retained=sum(float(x['retained'].mean()) for x in pp) if valid else '')
                    records.append(row)
                    if valid:
                        for i,num in enumerate(null): nullrows.append(dict(session=session,baseline=baseline,period=period,stage=stage,iteration=i+1,pairs=int(num)))
        print(session,flush=True)
    write(out/'summary.csv',records); write(out/'domain_details.csv',details); write(out/'null_counts.csv',nullrows)
    fig,ax=plt.subplots(figsize=(10,4)); sel=[x for x in records if x['baseline']=='epoch' and x['stage']=='NREM']; sessions=cfg['sessions']; xs=np.arange(len(sessions));
    for i,period in enumerate(('pre','post')):
        z=[next(x for x in sel if x['session']==s and x['period']==period) for s in sessions]; ax.bar(xs+(i-.5)*.36,[x['pairs_per_hour'] for x in z],.36,label=period)
    ax.set_xticks(xs,sessions,rotation=45,ha='right');ax.set_ylabel('Pairs / clean NREM hour');ax.legend();fig.tight_layout();fig.savefig(out/'pre_post_nrem_rate.png',dpi=160);plt.close(fig)
    meta={'created':datetime.datetime.now().astimezone().isoformat(),'config':cfg,'git_head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'input_sha256':{str(p.resolve()):sha(p) for p in inputs},'null':'Independent random circular shift of BLA on concatenated clean-state time per sleep segment/state; offsets >=30 s from zero; events crossing clean-bout joins or circular seam discarded; observed events likewise fully contained; pair only within original clean bout. Monte Carlo one-sided p=(1+#null>=observed)/(1+iterations).','caveats':['null assumes stationarity within compressed state time; preserves event order but changes real gaps across bouts','boundary losses can reduce shifted BLA counts','BLA events not validated local ripple','automatic scoring unvalidated','six sessions from two animals, no animal-level inference']}; (out/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__':main()
