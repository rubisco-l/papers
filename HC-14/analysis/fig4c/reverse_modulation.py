#!/usr/bin/env python3
"""Exploratory reciprocal event-locked firing analysis; see README."""
import argparse,csv,datetime,hashlib,json,os,subprocess,sys,xml.etree.ElementTree as ET
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat
from scipy.stats import poisson
from recompute_modulation import merge,subtract,contains,sha
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'analysis'))
from author_variables import load_variables, input_hashes
def readcsv(p):
    with p.open() as f:return list(csv.DictReader(f))
def savecsv(p,rows):
    if rows:
        with p.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def intersect(a,b):
    return merge((max(x,u),min(y,v)) for x,y in a for u,v in b if min(y,v)>max(x,u))
def main():
    p=argparse.ArgumentParser();p.add_argument('--data-root',type=Path,required=True);p.add_argument('--info-root',type=Path,required=True);p.add_argument('--archive',type=Path,required=True);p.add_argument('--events',type=Path,required=True);p.add_argument('--states',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    author_names=('AllRats-FinalType.mat','sessionindexing.mat')
    d=load_variables(a.archive,author_names)
    types=d['AllRats-FinalType.mat']['finalType'];si=d['sessionindexing.mat']; names={tuple(map(int,k)):Path(str(v).rstrip('/')).name for k,v in zip(si['ratsessionindex'],si['xmlpath'])}
    bla={(8,int(r['session']),int(r['shank'])) for r in readcsv(ROOT/'analysis/fig2c_batch/rat08_bla_shanks.csv')};bla.update((10,int(s),int(h)) for s,h in loadmat(a.info_root/'Rat10-Info/Structures/BLA.mat')['BLA'])
    hpc={(8,s,h) for s in (1,2,3) for h in range(1,5)};hpc.update((10,int(s),int(h)) for s,h in loadmat(a.info_root/'Rat10-Info/Structures/Hpc.mat')['Hpc'])
    out=a.output.resolve();out.mkdir(parents=True,exist_ok=False); rows=[];sessions=[];curves={};sources={}
    for rat in (8,10):
      for sess in (1,2,3):
        name=names[rat,sess];stem=a.data_root/f'Rat{rat:02}'/name/name; root=a.events/name; state=a.states/name/'states_1s.csv'; cat=Path(str(stem)+'.cat.evt');xml=Path(str(stem)+'.xml'); paths=[state,cat,xml]
        sr=readcsv(state); nrem=merge((float(r['start_s']),float(r['end_s'])) for r in sr if int(r['buz_state'])==3)
        ls=cat.read_text().splitlines();sleep=[]
        for i in range(0,len(ls),2):
            x,y=ls[i].split(),ls[i+1].split();assert x[1]=='beginning' and y[1]=='end' and x[-1]==y[-1]
            if x[-1].endswith('sleep'):sleep.append((float(x[0])/1000,float(y[0])/1000))
        nrem=intersect(nrem,merge(sleep)); rate=float(ET.parse(xml).findtext('./acquisitionSystem/samplingRate'))
        masks=[]
        for region in ('BLA','HPC'):
            mp=root/f'{region}_artifact_intervals.csv';paths.append(mp);masks += [(float(x['start_s']),float(x['stop_s'])) for x in readcsv(mp)]
        clean=subtract(nrem,merge(masks))
        for anchor,target,mapping in [('BLA','HPC',hpc),('HPC','BLA',bla)]:
            ep=root/f'{anchor}_sleep_events.csv';paths.append(ep);er=readcsv(ep);ev=np.array([[float(x[k]) for k in ('start_s','peak_s','stop_s')] for x in er]).reshape(-1,3)
            ev=ev[contains(ev[:,0],clean)&contains(np.nextafter(ev[:,2],-np.inf),clean)]
            rip=merge(ev[:,[0,2]]);baseline=subtract(clean,merge((x-.1,y+.1) for x,_,y in ev));tb=np.diff(baseline,axis=1).sum();tr=np.diff(rip,axis=1).sum()
            peaks=ev[:,1]; valid=contains(peaks-.5,clean)&contains(np.nextafter(peaks+.5,-np.inf),clean);peaks=peaks[valid]
            selected=[r for r in types if tuple(map(int,r[:2]))==(rat,sess) and (rat,sess,int(r[2])) in mapping and int(r[4]) in (1,2)]
            sessions.append(dict(session=name,anchor=anchor,target=target,events=len(ev),peth_events=len(peaks),clean_nrem_seconds=float(np.diff(clean,axis=1).sum()),baseline_seconds=float(tb),event_seconds=float(tr),cells=len(selected)))
            for sh in sorted({int(r[2]) for r in selected}):
                rf=Path(str(stem)+f'.res.{sh}');cf=Path(str(stem)+f'.clu.{sh}');paths.extend([rf,cf]);res=np.loadtxt(rf,dtype=np.int64,ndmin=1)/rate;clu=np.loadtxt(cf,dtype=np.int64,ndmin=1)[1:];assert len(res)==len(clu)
                for r in selected:
                    if int(r[2])!=sh:continue
                    sp=res[clu==int(r[3])]; nb=int(contains(sp,baseline).sum());nr=int(contains(sp,rip).sum());mu=nb/tb*tr
                    pi=float(poisson.sf(nr-1,mu)) if nb and nr else np.nan;pd=float(poisson.cdf(nr,mu)) if nb and nr else np.nan
                    label='untestable' if not np.isfinite(pi) else 'up' if pi<.0005 else 'down' if pd<.0005 else 'none'
                    rec=dict(rat=rat,session=name,session_index=sess,anchor=anchor,target=target,shank=sh,cluster=int(r[3]),cell_type=int(r[4]),baseline_spikes=nb,event_spikes=nr,baseline_hz=nb/tb,event_hz=nr/tr,p_increase=pi,p_decrease=pd,classification=label)
                    rows.append(rec)
                    if len(peaks) and nb:
                        edges=np.linspace(-.5,.5,101);hist=np.zeros(100)
                        for t in peaks:
                            seg=sp[np.searchsorted(sp,t-.5):np.searchsorted(sp,t+.5)];hist+=np.histogram(seg-t,bins=edges)[0]
                        curves[(name,anchor,sh,int(r[3]))]=hist/(len(peaks)*.01)/(nb/tb)
        for path in set(paths):sources[str(path.resolve())]=sha(path)
    savecsv(out/'cells.csv',rows);savecsv(out/'sessions.csv',sessions)
    fig,axes=plt.subplots(2,4,figsize=(13,8),layout='constrained',sharex=True)
    for i,anchor in enumerate(('BLA','HPC')):
      for j,(typ,cl) in enumerate(((1,'up'),(1,'down'),(2,'up'),(2,'down'))):
        rr=[r for r in rows if r['anchor']==anchor and r['cell_type']==typ and r['classification']==cl]; traces=[]
        for r in rr:
            v=curves.get((r['session'],anchor,r['shank'],r['cluster']))
            if v is not None and np.ptp(v)>0:traces.append((v-v.min())/np.ptp(v))
        ax=axes[i,j]
        if traces:
            mat=np.asarray(traces);mat=mat[np.argsort(np.argmax(mat,axis=1))];im=ax.imshow(mat,aspect='auto',interpolation='nearest',extent=[-.5,.5,len(mat),0],cmap='turbo',vmin=0,vmax=1)
        ax.axvline(0,color='white',alpha=.5,lw=.5);ax.set_title(f'{anchor} → {"HPC" if anchor=="BLA" else "BLA"} · {"Pyr" if typ==1 else "Int"} {cl}\nn={len(traces)}');ax.set_xlabel('Time from event trough (s)');ax.set_ylabel('Cells')
    fig.colorbar(im,ax=axes,shrink=.7,label='Per-cell min–max normalized gain');fig.savefig(out/'reciprocal_heatmaps.png',dpi=180);plt.close(fig)
    counts={}
    for anchor in ('BLA','HPC'):
      for typ in (1,2):
        rr=[r for r in rows if r['anchor']==anchor and r['cell_type']==typ];counts[f'{anchor}_{typ}']={k:sum(r['classification']==k for r in rr) for k in ('up','down','none','untestable')}
    meta=dict(created=datetime.datetime.now().astimezone().isoformat(),git_head=subprocess.run(['git','rev-parse','HEAD'],cwd=ROOT,capture_output=True,text=True).stdout.strip(),code_sha256=sha(Path(__file__)),archive_sha256=sha(a.archive) if a.archive.is_file() else None,author_input_sha256=input_hashes(a.archive,author_names),input_sha256=sources,mapping_sha256={str(p):sha(p) for p in [ROOT/'analysis/fig2c_batch/rat08_bla_shanks.csv',a.info_root/'Rat10-Info/Structures/BLA.mat',a.info_root/'Rat10-Info/Structures/Hpc.mat']},counts=counts,limitations=['Exploratory BLA high-frequency events are not validated local ripples','automatic NREM, not author SWS','inclusive Poisson tails approximate missing author poissonTest; counts need not be independent','sleep-baseline events, BLA 100–300 Hz vs HPC 100–200 Hz; independent detector masks combined for both analyses','cells and sessions are not independent animal replicates','heatmaps normalize and sort within displayed ±0.5 s, not exact published procedure'])
    (out/'summary.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(counts,indent=2))
if __name__=='__main__':main()
