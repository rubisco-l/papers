#!/usr/bin/env python3
"""Visualize MATLAB-computed event percentages; no re-estimation."""
import argparse,csv,hashlib,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('--method',required=True);a=p.parse_args();src=a.run/'summary.csv';ratfile=a.run/'rat_summary.csv';raw=read(src);rat=read(ratfile);animals=list(dict.fromkeys(x['rat'] for x in rat));fig,axes=plt.subplots(2,3,figsize=(15,8),layout='constrained');checked=[]
for row,region in enumerate(('HPC','BLA')):
 for col,animal in enumerate(animals):
  ax=axes[row,col];data=[x for x in raw if x['rat']==animal and x['denominator_region']==region and x['half_window_ms']=='50'];ids=list(dict.fromkeys(x['session'] for x in data));vals=[]
  for session in ids:
   q=[next(x for x in data if x['session']==session and x['period']==t) for t in ('pre','post')];v=[float(x['observed_fraction'])*100 for x in q];vals.append(v);ax.plot([0,1],v,'-o',color='#a1cfe4',lw=1.4,ms=4,zorder=1)
  q=[next(x for x in rat if x['rat']==animal and x['period']==t and x['denominator_region']==region and x['half_window_ms']=='50') for t in ('pre','post')];obs=[float(x['observed_fraction'])*100 for x in q];sh=[float(x['shift_mean_fraction'])*100 for x in q];assert np.allclose(np.mean(vals,axis=0),obs);checked.append([animal,region,obs,sh]);ax.plot([0,1],obs,'-o',color='#005aaf',lw=2.8,ms=7);ax.plot([0,1],sh,'--s',color='#c7520d',lw=2.8,ms=6);ax.set_ylim(bottom=0);ax.set_xlim(-.15,1.15);ax.set_xticks([0,1],['Pre','Post']);ax.set_title(animal,fontsize=13,fontweight='bold');ax.set_ylabel(('HPC events near BLA' if region=='HPC' else 'BLA events near HPC')+' (%)');ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
fig.suptitle(a.method+' | NREM peak co-occurrence within ±50 ms',fontsize=16,fontweight='bold');fig.legend(handles=[Line2D([0],[0],color='#a1cfe4',marker='o',label='Session observed'),Line2D([0],[0],color='#005aaf',marker='o',lw=2.8,label='Rat observed mean'),Line2D([0],[0],color='#c7520d',marker='s',ls='--',lw=2.8,label='Rat circular-shift mean')],loc='outside lower center',ncol=3,frameon=False);path=a.run/'peak_cooccurrence_50ms.png';assert not path.exists();fig.savefig(path,dpi=180,facecolor='white');plt.close(fig);sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();(a.run/'plot_provenance.json').write_text(json.dumps({'input_sha256':{str(x):sha(x) for x in (src,ratfile,Path(__file__))},'method':a.method,'half_window_ms':50,'rat_mean':'equal session weight','different_y_axes':True,'checked':checked},indent=2)+'\n');print('Plot complete; session means checked')
