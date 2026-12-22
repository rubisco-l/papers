#!/usr/bin/env python3
"""Compare per-cell ripple modulation using author events and automatic NREM."""
import argparse,csv,datetime,hashlib,json,subprocess,sys,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from scipy.stats import poisson

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'analysis'))
from author_variables import load_variables, input_hashes

def merge(a):
    a=sorted((float(x),float(y)) for x,y in a if y>x); out=[]
    for x,y in a:
        if out and x<=out[-1][1]: out[-1][1]=max(y,out[-1][1])
        else: out.append([x,y])
    return np.array(out,dtype=float).reshape(-1,2)

def subtract(intervals,excluded):
    out=[];j=0
    for a,b in intervals:
        while j<len(excluded) and excluded[j,1]<=a: j+=1
        cur=a;k=j
        while k<len(excluded) and excluded[k,0]<b:
            x,y=excluded[k]
            if x>cur: out.append([cur,min(x,b)])
            cur=max(cur,y)
            if cur>=b: break
            k+=1
        if cur<b: out.append([cur,b])
    return np.asarray(out,dtype=float).reshape(-1,2)

def contains(times,intervals):
    if len(intervals)==0:return np.zeros(len(times),dtype=bool)
    i=np.searchsorted(intervals[:,0],times,side='right')-1
    ok=i>=0; safe=np.maximum(i,0)
    return ok & (times<intervals[safe,1])

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--data-root',type=Path,required=True);ap.add_argument('--archive',type=Path,required=True);ap.add_argument('--states-root',type=Path,required=True);ap.add_argument('--rat10-info',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);a=ap.parse_args()
    names=('PoissonRippleMod.mat','sessionindexing.mat','AllRats-FinalType.mat')
    objs=load_variables(a.archive,names)
    author=objs['PoissonRippleMod.mat']['poissonripplemod']; author_idx={tuple(map(int,r[:4])):r for r in author}; assert len(author_idx)==len(author)
    typ=objs['AllRats-FinalType.mat']['finalType']; typ_idx={tuple(map(int,r[:4])):int(r[4]) for r in typ}; assert len(typ_idx)==len(typ)
    si=objs['sessionindexing.mat']; session_map={tuple(map(int,k)):Path(str(v).rstrip('/')).name for k,v in zip(si['ratsessionindex'],si['xmlpath'])}
    with (ROOT/'analysis/fig2c_batch/rat08_bla_shanks.csv').open() as f: maps={(8,int(r['session']),int(r['shank'])) for r in csv.DictReader(f)}
    maps.update((10,int(s),int(h)) for s,h in loadmat(a.rat10_info/'Structures/BLA.mat')['BLA'])
    output=a.output.resolve();output.mkdir(parents=True,exist_ok=False)
    sessions=[(rat,sidx) for rat in (8,10) for sidx in (1,2,3)]; rows=[]; summaries=[]; sources={}
    for rat,sidx in sessions:
        name=session_map[rat,sidx]; d=a.data_root/f'Rat{rat:02}'/name; stem=d/name
        state=a.states_root/name/'states_1s.csv'; state_rows=list(csv.DictReader(state.open())); sws=merge((float(r['start_s']),float(r['end_s'])) for r in state_rows if int(r['buz_state'])==3)
        events=[]; current=[]
        with Path(str(stem)+'.rip.evt').open() as f:
            for line in f:
                parts=line.split();t=float(parts[0])/1000; label=parts[2].lower()
                if label=='start': assert not current;current=[t]
                elif label=='peak': assert len(current)==1;current.append(t)
                elif label=='stop':
                    assert len(current)==2 and current[0]<=current[1]<=t;events.append([*current,t]);current=[]
                else:raise ValueError(line)
        assert not current
        ev=np.asarray(events); ev=ev[contains(ev[:,0],sws)]; assert len(ev)>0
        # Match author code: events selected by start, spikes restricted to SWS;
        # total ripple duration is summed over complete selected events.
        rip=merge(ev[:,[0,2]]); baseline=subtract(sws,merge(np.column_stack((ev[:,0]-.1,ev[:,2]+.1))))
        Tbase=float(np.diff(baseline,axis=1).sum()); Trip=float(np.sum(ev[:,2]-ev[:,0])); assert Tbase>0 and Trip>0
        sample=float(ET.parse(Path(str(stem)+'.xml')).findtext('./acquisitionSystem/samplingRate'));assert sample>0
        inputpaths=[state,Path(str(stem)+'.xml'),Path(str(stem)+'.rip.evt')]
        selected=[(key,r) for key,r in author_idx.items() if key[:2]==(rat,sidx) and (rat,sidx,key[2]) in maps]
        for sh in sorted({key[2] for key,_ in selected}):
            resfile=Path(str(stem)+f'.res.{sh}');clufile=Path(str(stem)+f'.clu.{sh}');inputpaths.extend([resfile,clufile]);res=np.loadtxt(resfile,dtype=np.int64,ndmin=1);clu=np.loadtxt(clufile,dtype=np.int64,ndmin=1)[1:];assert len(res)==len(clu) and np.all(np.diff(res)>=0)
            sec=res/sample; inbase=contains(sec,baseline); inrip=contains(sec,sws)&contains(sec,rip)
            for key,ar in selected:
                if key[2]!=sh: continue
                cluster=key[3]; nbase=int(np.sum(inbase & (clu==cluster)));nrip=int(np.sum(inrip & (clu==cluster))); rate=nbase/Tbase; mu=rate*Trip
                # Explicit approximation: inclusive tails. Author poissonTest unavailable.
                pi=float(poisson.sf(nrip-1,mu)) if nbase and nrip else float('nan');pd=float(poisson.cdf(nrip,mu)) if nbase and nrip else float('nan')
                classify=lambda x,y: 'untestable' if not np.isfinite(x) or not np.isfinite(y) else 'up' if x<.0005 else 'down' if y<.0005 else 'none'
                rows.append(dict(rat=rat,session=name,session_index=sidx,shank=sh,cluster=cluster,cell_type=typ_idx.get(key,''),baseline_seconds=Tbase,baseline_spikes=nbase,baseline_hz=rate,ripple_count=len(ev),ripple_seconds=Trip,ripple_spikes=nrip,expected_spikes=mu,p_increase=pi,p_decrease=pd,classification=classify(pi,pd),author_p_increase=float(ar[5]),author_p_decrease=float(ar[6]),author_classification=classify(ar[5],ar[6])))
        for path in inputpaths:sources[str(path.resolve())]=sha(path)
        summaries.append(dict(session=name,nrem_seconds=float(np.diff(sws,axis=1).sum()),events_selected=len(ev),baseline_seconds=Tbase,ripple_seconds=Trip,cells=len(selected)))
    with (output/'cell_comparison.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    categories=['up','down','none','untestable'];matrix={x:{y:sum(r['author_classification']==x and r['classification']==y for r in rows) for y in categories} for x in categories}
    info={'time':datetime.datetime.now().astimezone().isoformat(),'git_head_before_run':subprocess.run(['git','rev-parse','HEAD'],cwd=ROOT,capture_output=True,text=True).stdout.strip(),'inputs_sha256':sources,'archive_sha256':sha(a.archive) if a.archive.is_file() else None,'author_input_sha256':input_hashes(a.archive,names),'rat10_mapping_sha256':sha(a.rat10_info/'Structures/BLA.mat'),'rat08_mapping_sha256':sha(ROOT/'analysis/fig2c_batch/rat08_bla_shanks.csv'),'sessions':summaries,'confusion_author_rows_recomputed_columns':matrix,'limitations':['Automatic NREM from earlier SleepScoreMaster run, not author SWS','poissonTest missing: inclusive scipy Poisson tails assumed','start-selected events, half-open intervals; author Restrict edge semantics unverified','not a validation of ripple detection']}
    (output/'summary.json').write_text(json.dumps(info,indent=2,ensure_ascii=False)+'\n');print(json.dumps({'sessions':summaries,'confusion_author_rows_recomputed_columns':matrix},indent=2))
if __name__=='__main__':main()
