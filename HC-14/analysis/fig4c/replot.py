#!/usr/bin/env python3
"""Replot author-saved ripple gains for BLA cells; see README for assumptions."""
import argparse, csv, datetime, hashlib, json, os, subprocess, sys
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR', '/tmp/hc14-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'analysis'))
from author_variables import load_variables, input_hashes

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--archive', required=True, type=Path, help='AllRats-Variables directory or original tar.gz')
    p.add_argument('--rat08-map', type=Path, default=ROOT/'analysis/fig2c_batch/rat08_bla_shanks.csv')
    p.add_argument('--rat10-info', required=True, type=Path, help='Rat10-Info directory containing Structures/BLA.mat and Rat10-SessionList')
    p.add_argument('--output', required=True, type=Path, help='New output directory')
    a = p.parse_args()
    names = ('AllRats-FinalType.mat','AllRats-AllRippleCCGs.mat','PoissonRippleMod.mat','sessionindexing.mat')
    data = load_variables(a.archive, names)
    if set(data) != set(names): raise ValueError('Missing archive variables')
    idx=data[names[1]]['idxall']['all']; c=data[names[1]]['allccg']; poisson=data[names[2]]['poissonripplemod']; types=data[names[0]]['finalType']
    def index_unique(arr):
        d={}
        for row in arr:
            key=tuple(map(int,row[:4]))
            if key in d: raise ValueError(f'duplicate key {key}')
            d[key]=row
        return d
    ps=index_unique(poisson); ts=index_unique(types); index_unique(idx)
    sd=data[names[3]]; sessions={tuple(map(int,k)):Path(str(v).rstrip('/')).name for k,v in zip(sd['ratsessionindex'],sd['xmlpath'])}
    with a.rat08_map.open(newline='') as f: mapping={(8,int(r['session']),int(r['shank'])) for r in csv.DictReader(f)}
    rat10map=a.rat10_info/'Structures/BLA.mat'; rat10list=a.rat10_info/'Rat10-SessionList'
    mapping.update((10,int(s),int(sh)) for s,sh in loadmat(rat10map)['BLA'])
    listed=[Path(line.strip()).name for line in rat10list.read_text().splitlines() if line.strip()]
    for session in {s for rat,s,_ in mapping if rat==10}:
        if session>len(listed) or sessions.get((10,session))!=listed[session-1]: raise ValueError(f'Rat10 session mismatch: {session}')
    out=a.output.resolve(); out.mkdir(parents=True,exist_ok=False)
    gain=np.asarray(c['gain2']); t=np.asarray(c['t2']); assert gain.shape==(len(idx),len(t))
    groups={(typ,mod):[] for typ in (1,2) for mod in ('up','down')}; records=[]; excluded=[]
    for i,row in enumerate(idx):
        key=tuple(map(int,row[:4])); rat,sess,shank,cluster=key
        if (rat,sess,shank) not in mapping: continue
        if key not in ps or key not in ts: raise ValueError(f'missing identity {key}')
        stat=ps[key]; typ=int(ts[key][4]); inc=float(stat[5]); dec=float(stat[6]);
        if typ not in (1,2): continue
        if inc<.0005 and dec<.0005: raise ValueError(f'both tails significant {key}')
        mod='up' if inc<.0005 else 'down' if dec<.0005 else 'none'
        record={'rat':rat,'session_index':sess,'session':sessions[(rat,sess)],'shank':shank,'cluster':cluster,'cell_type':typ,'modulation':mod,'p_increase':inc,'p_decrease':dec,'ccg_row':i}
        records.append(record)
        if mod=='none': continue
        trace=gain[i,:]
        if not np.isfinite(trace).all() or np.ptp(trace)==0:
            excluded.append({**record,'reason':'nonfinite or constant gain'}); continue
        normalized=(trace-trace.min())/np.ptp(trace)
        groups[(typ,mod)].append((record,normalized))
    fig,axes=plt.subplots(2,2,figsize=(8,7.5),sharex=True,layout='constrained')
    ordered=[]
    for ax,(typ,mod) in zip(axes.flat,[(1,'up'),(1,'down'),(2,'up'),(2,'down')]):
        entries=groups[(typ,mod)]
        # Author OrderedImagesc default: order by time of maximum after row normalization.
        entries=sorted(entries,key=lambda item:int(np.argmax(item[1])))
        matrix=np.array([x[1] for x in entries]);
        if len(entries): im=ax.imshow(matrix,aspect='auto',interpolation='nearest',extent=[t[0]-.005,t[-1]+.005,len(entries)+.5,.5],vmin=0,vmax=1,cmap='turbo')
        for order,(rec,_) in enumerate(entries,1): ordered.append({**rec,'panel_row':order})
        ax.set_xlim(-.5,.5); ax.axvline(0,color='white',alpha=.45,lw=.6)
        ax.set_title(f'{"Pyramidal" if typ==1 else "Interneuron"} · {mod} (n={len(entries)})',fontsize=10)
        ax.set_ylabel('Cells'); ax.set_xlabel('Time from ripple peak (s)')
    fig.colorbar(im,ax=axes,shrink=.7,label='Normalized gain (0–1)')
    fig.suptitle('Fig. 4c reconstruction · Rat08 + Rat10 · author-saved gains',fontsize=12)
    fig.savefig(out/'fig4c_rat08_rat10.png',dpi=220); fig.savefig(out/'fig4c_rat08_rat10.pdf'); plt.close(fig)
    def savecsv(name,rows):
        if not rows: return
        with (out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    savecsv('cells.csv',records);savecsv('plotted_cells.csv',ordered);savecsv('excluded.csv',excluded)
    summary={'created':datetime.datetime.now().astimezone().isoformat(),'archive':str(a.archive.resolve()),'archive_sha256':hashlib.sha256(a.archive.read_bytes()).hexdigest() if a.archive.is_file() else None,'author_input_sha256':input_hashes(a.archive,names),'mapping':str(a.rat08_map.resolve()),'mapping_sha256':hashlib.sha256(a.rat08_map.read_bytes()).hexdigest(),'git_head':subprocess.run(['git','rev-parse','HEAD'],cwd=ROOT,capture_output=True,text=True).stdout.strip(),'rat10_mapping':str(rat10map.resolve()),'rat10_mapping_sha256':hashlib.sha256(rat10map.read_bytes()).hexdigest(),'rat10_session_list':str(rat10list.resolve()),'rat10_session_list_sha256':hashlib.sha256(rat10list.read_bytes()).hexdigest(),'rats':[8,10],'threshold_each_tail':.0005,'time_bin_seconds':float(c['binSize2']) if 'binSize2' in c else .01,'normalization':'min-max over full 4 s author gain2, display +/-0.5 s','ordering':'ascending time of maximum over full 4 s; assumed OrderedImagesc default','counts':{f'{typ}_{mod}':len(groups[(typ,mod)]) for typ in (1,2) for mod in ('up','down')},'selected_cells':len(records),'excluded':len(excluded),'limitations':['Rat11 BLA mapping unavailable','Fig 4c exact normalization window and sorting not established','example LFP traces not included','author saved values; not recomputed']}
    (out/'provenance.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__': main()
