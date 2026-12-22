#!/usr/bin/env python3
"""Reconstruct a Fig 3a-b-like example from authors' pooled pair correlations.
Input: extracted AllRats-Variables directory or archive; output: new result directory.
This is not raw-spike recomputation.
Pair identities and epoch columns follow ExplainedVariance_PooledCorr.m.
"""
import argparse, json, datetime, subprocess, sys
from pathlib import Path
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'analysis'))
from author_variables import load_variables
def main():
 p=argparse.ArgumentParser(); p.add_argument('--data-root',required=True,type=Path); p.add_argument('--rat',type=int,default=8); p.add_argument('--session',type=int,default=2); a=p.parse_args()
 archive=a.data_root/'AllRats-Variables'
 if not archive.is_dir(): archive=a.data_root/'AllRats-Variables.tar.gz'
 variables=load_variables(archive, ('AllRats-EVcontribs.mat','sessionindexing.mat'))
 d=variables['AllRats-EVcontribs.mat']; si=variables['sessionindexing.mat']
 idx=d['Index']['Cells']; typ=d['Index']['Type']; corr=d['Allcorr']['sws']; select=(idx[:,0]==a.rat)&(idx[:,1]==a.session)&np.all(typ==1,axis=1)
 cells=idx[select]; values=corr[select]; assert len(cells)>0, 'No pyramidal pairs found'
 hp=np.unique(cells[:,2:4],axis=0); bla=np.unique(cells[:,4:6],axis=0)
 mats=np.full((3,len(hp),len(bla)),np.nan); seen=set(); hi={tuple(x):i for i,x in enumerate(hp)}; bi={tuple(x):i for i,x in enumerate(bla)}
 for row,val in zip(cells,values):
  key=(hi[tuple(row[2:4])],bi[tuple(row[4:6])]); assert key not in seen, 'Duplicate pair'; seen.add(key); mats[:,key[0],key[1]]=val
 assert len(seen)==len(hp)*len(bla), 'Incomplete pair matrix'
 valid=np.all(np.isfinite(values),axis=1); v=values[valid]; assert len(v)>2
 def paircorr(i,j):
  mask=np.isfinite(values[:,i]) & np.isfinite(values[:,j]); assert mask.sum()>2
  return float(np.corrcoef(values[mask,i], values[mask,j])[0,1])
 pre_run=paircorr(0,1); run_post=paircorr(1,2); pre_post=paircorr(0,2)
 ev=((run_post-pre_run*pre_post)**2)/((1-pre_run**2)*(1-pre_post**2)); rev=((pre_run-run_post*pre_post)**2)/((1-run_post**2)*(1-pre_post**2))
 matches=np.where(np.all(si['ratsessionindex']==[a.rat,a.session],axis=1))[0]; sessionpath=str(np.atleast_1d(si['xmlpath'])[matches[0]]) if len(matches)==1 else 'unresolved'
 out=ROOT/'result'/('fig3ab_author_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f')); out.mkdir(parents=True,exist_ok=False)
 fig,ax=plt.subplots(1,4,figsize=(12,4),gridspec_kw={'width_ratios':[1,1,1,.75]},constrained_layout=True)
 lim=max(.05,float(np.nanpercentile(np.abs(mats),99))); 
 for i,title in enumerate(['Pre NREM','Run','Post NREM']):
  im=ax[i].imshow(mats[i],aspect='auto',interpolation='nearest',cmap='RdBu_r',vmin=-lim,vmax=lim); ax[i].set_title(title); ax[i].set_xlabel('BLA pyramidal cell'); ax[i].set_ylabel('Hippocampal pyramidal cell')
 fig.colorbar(im,ax=ax[:3],label='Pearson correlation',shrink=.75); ax[3].bar(['EV','REV'],[ev,rev],color=['#bf4338','#777777']); ax[3].set_ylabel('Explained variance'); ax[3].set_title('Single session'); fig.suptitle(f'Author-derived example: Rat {a.rat}, session {a.session} (not identified as paper example)'); fig.savefig(out/'fig3ab_author_example.png',dpi=200); plt.close(fig)
 info={'source_archive':str(archive),'source_member':'AllRats-Variables/AllRats-EVcontribs.mat','rat':a.rat,'session_index':a.session,'author_session_path':sessionpath,'hippocampal_pyramidal_cells':len(hp),'bla_pyramidal_cells':len(bla),'pairs':len(cells),'finite_pairs':len(v),'r_pre_run':pre_run,'r_run_post':run_post,'r_pre_post':pre_post,'EV':ev,'REV':rev,'color_limit_99_percentile':lim,'git_revision':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'limitation':'Author pooled intermediate correlations; example identity unverified; no raw-spike recomputation.'}
 (out/'summary.json').write_text(json.dumps(info,indent=2)+'\n'); np.savez_compressed(out/'matrices.npz',matrices=mats,hp=hp,bla=bla); print(json.dumps({'output':str(out),**info},indent=2))
if __name__=='__main__': main()
