#!/usr/bin/env python3
"""Plot author-provided firing rates for Rat08 and Rat10 BLA cells."""
import argparse, csv, datetime, hashlib, json, os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR', '/tmp/hc14-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--info-root', type=Path, required=True, help='Directory containing Rat08-Info and Rat10-Info')
    parser.add_argument('--output', type=Path, required=True, help='New output directory')
    args = parser.parse_args()
    root = args.info_root.resolve()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    # Rat08 mapping is the author's Structures.batch (session, BLA shanks).
    rat08 = {1:[7],2:[6,7,8,16,17,18],3:[5,6,7,8,16,17,18,19],4:[5,6,7,8,16,17,18,19],5:[5,6,7,8,14,15,16,17,18,19],6:[5,6,7,8,13,14,15,16,17,18,19],7:[5,6,7,13,14,15,16,17,18,19],8:list(range(13,20)),9:list(range(13,19))}
    rows=[]; inputs=[]; checks={}
    for rat in (8,10):
        d=root / f'Rat{rat:02d}-Info'
        frpath=d/f'Rat{rat:02d}-StatesFR.mat'; parpath=d/f'Rat{rat:02d}-SpikeParameters.mat'
        fr=loadmat(frpath)['StatesFR']; par=loadmat(parpath)['SpikeParameters']
        inputs.extend([frpath,parpath])
        if rat==8:
            pairs={(s,sh) for s,shanks in rat08.items() for sh in shanks}
            sessionpath=d/'sessions.mat'; sessions=[Path(str(x)).name for x in np.ravel(loadmat(sessionpath, simplify_cells=True)['sessions'])]
        else:
            structure=d/'Structures/BLA.mat'; pairs={tuple(map(int,x)) for x in loadmat(structure)['BLA']}; inputs.append(structure)
            sessionpath=d/'Rat10-SessionList'; sessions=[Path(s.strip()).name for s in sessionpath.read_text().splitlines() if s.strip()]
        inputs.append(sessionpath)
        index={}
        for item in par:
            key=tuple(map(int,item[:3]))
            if key in index: raise ValueError(f'duplicate classification key {rat} {key}')
            index[key]=int(item[-1])
        selected=0
        for item in fr:
            s,sh,cell=map(int,item[1:4]); key=(s,sh,cell)
            if (s,sh) not in pairs: continue
            if key not in index: raise ValueError(f'missing classification {rat} {key}')
            if index[key] not in (0,1,2): raise ValueError(f'unknown cell type {key}')
            rows.append(dict(rat=rat,session=s,session_name=sessions[s-1],shank=sh,cluster=cell,ccg_type=index[key],rem_hz=float(item[5]),nrem_hz=float(item[6]),wake_hz=float(item[7])))
            selected+=1
        checks[str(rat)]={'selected_cells':selected,'types':{str(t):sum(x['rat']==rat and x['ccg_type']==t for x in rows) for t in (0,1,2)}}
    with (out/'bla_cells.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    colors={0:'#a5a5a5',1:'#e96830',2:'#2855b3'}; names={0:'Other',1:'Pyramidal',2:'Interneuron'}
    fig=plt.figure(figsize=(12,5.7),constrained_layout=True)
    outer=fig.add_gridspec(1,2)
    panels=[]
    for i in range(2):
        grid=outer[i].subgridspec(2,2,width_ratios=[4,1],height_ratios=[1,4],hspace=0.04,wspace=0.04)
        ax=fig.add_subplot(grid[1,0]); top=fig.add_subplot(grid[0,0],sharex=ax); right=fig.add_subplot(grid[1,1],sharey=ax)
        panels.append((ax,top,right))
    for (ax,top,right),(col,title) in zip(panels,[('nrem_hz','NREM / SWS'),('rem_hz','REM')]):
        for typ in (0,1,2):
            data=[r for r in rows if r['ccg_type']==typ and np.isfinite(r['wake_hz']) and np.isfinite(r[col]) and r['wake_hz']>0 and r[col]>0]
            ax.scatter([r['wake_hz'] for r in data],[r[col] for r in data],s=13,color=colors[typ],alpha=.65,label=f'{names[typ]} (n={len(data)})',rasterized=True)
            bins=np.logspace(-3,2,51)
            top.hist([r['wake_hz'] for r in data],bins=bins,histtype='step',color=colors[typ],lw=1)
            right.hist([r[col] for r in data],bins=bins,histtype='step',orientation='horizontal',color=colors[typ],lw=1)
        ax.plot([.001,100],[.001,100],color='#9c3434',lw=1)
        ax.set(xscale='log',yscale='log',xlim=(.001,100),ylim=(.001,100),xlabel='Wake firing rate (Hz)',ylabel=f'{title} firing rate (Hz)',title=title)
        top.tick_params(labelbottom=False); right.tick_params(labelleft=False); top.set_ylabel('Cells',fontsize=8); right.set_xlabel('Cells',fontsize=8)
        ax.set_aspect('equal'); ax.legend(frameon=False,fontsize=8,loc='upper left')
        checks[col]={'finite_positive':sum(np.isfinite(r['wake_hz']) and np.isfinite(r[col]) and r['wake_hz']>0 and r[col]>0 for r in rows),'excluded_nonpositive_or_nonfinite':sum(not(np.isfinite(r['wake_hz']) and np.isfinite(r[col]) and r['wake_hz']>0 and r[col]>0) for r in rows),'outside_plot_limits':sum(np.isfinite(r['wake_hz']) and np.isfinite(r[col]) and r['wake_hz']>0 and r[col]>0 and (not .001<=r['wake_hz']<=100 or not .001<=r[col]<=100) for r in rows)}
    fig.suptitle('BLA firing rates · Rat08 and Rat10 · author-provided data')
    fig.savefig(out/'fig2c_rat08_rat10.png',dpi=220);fig.savefig(out/'fig2c_rat08_rat10.pdf');plt.close(fig)
    metadata={'created_at':datetime.datetime.now().astimezone().isoformat(),'command_info_root':str(root),'output':str(out),'source_rat08_mapping':'Rat_09/Batch-Files/Structures.batch; Rat08 Info StructureMapping.ods','source_files_sha256':{str(p):sha(p) for p in inputs},'checks':checks,'interpretation':'Type 0/1/2 from SpikeParameters last column: unidentified / monosynaptic excitatory / monosynaptic inhibitory. NREM uses SWS. Log axes exclude nonpositive or nonfinite rates.'}
    (out/'provenance.json').write_text(json.dumps(metadata,indent=2,ensure_ascii=False)+'\n')
    print(json.dumps(checks,indent=2))

if __name__=='__main__':main()
