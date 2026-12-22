#!/usr/bin/env python3
"""Independent spike-bin correlations with existing Buzcode automatic sleep states.
Cell identities and author comparator come from the authors' pooled pair index;
counts and Pearson correlations are recomputed from .res/.clu. See README.
"""
import argparse, csv, datetime, json, subprocess, sys, xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from scipy.sparse import coo_matrix
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'analysis'))
from author_variables import load_variables
def paircorr(a,b):
 m=np.isfinite(a)&np.isfinite(b)
 return float(np.corrcoef(a[m],b[m])[0,1]) if m.sum()>2 else float('nan')
def evrev(x):
 a,b,c=paircorr(x[0],x[1]),paircorr(x[1],x[2]),paircorr(x[0],x[2])
 return ((b-a*c)**2/((1-a*a)*(1-c*c)),(a-b*c)**2/((1-b*b)*(1-c*c)))
def main():
 p=argparse.ArgumentParser();p.add_argument('--data-root',type=Path,required=True);p.add_argument('--state', choices=['nrem','rem'], default='nrem');p.add_argument('--windows', action='store_true', help='Calculate cumulative 20-minute post-NREM windows');p.add_argument('--rat',type=int,required=True,choices=[8,10]);p.add_argument('--session',type=int,required=True,choices=[1,2,3]);p.add_argument('--states-root',type=Path,default=ROOT/'result/fig2c_resumed_20261118_101058/sessions');a=p.parse_args()
 archive=a.data_root/'AllRats-Variables'
 if not archive.is_dir(): archive=a.data_root/'AllRats-Variables.tar.gz'
 variables=load_variables(archive, ('AllRats-EVcontribs.mat','sessionindexing.mat'))
 d=variables['AllRats-EVcontribs.mat']; s=variables['sessionindexing.mat']
 match=np.where(np.all(s['ratsessionindex']==[a.rat,a.session],axis=1))[0];assert len(match)==1
 name=Path(str(s['xmlpath'][match[0]]).rstrip('/')).name; source=a.data_root/f'Rat{a.rat:02d}'/name; stem=source/name
 cells=d['Index']['Cells']; types=d['Index']['Type']; keep=(cells[:,0]==a.rat)&(cells[:,1]==a.session)&np.all(types==1,axis=1); cells=cells[keep]; ref=d['Allcorr']['sws' if a.state=='nrem' else 'rem'][keep];assert len(cells)>0
 hp=np.unique(cells[:,2:4],axis=0);bla=np.unique(cells[:,4:6],axis=0);allcells=np.vstack((hp,bla)).astype(int); assert len(np.unique(allcells,axis=0))==len(allcells)
 tree=ET.parse(str(stem)+'.xml'); fs=float(tree.findtext('./acquisitionSystem/samplingRate')); assert fs>0
 lines=Path(str(stem)+'.cat.evt').read_text().splitlines();events=[]
 for i in range(0,len(lines),2):
  x=lines[i].split(maxsplit=1);y=lines[i+1].split(maxsplit=1);events.append((float(x[0])/1000,float(y[0])/1000,x[1].lower()))
 runs=[i for i,x in enumerate(events) if 'run' in x[2] and 'prerun' not in x[2] and 'postrun' not in x[2] and any('sleep' in z[2] for z in events[:i])];assert runs
 k=runs[0];pre=[x for x in events[:k] if 'sleep' in x[2]];post=[]
 for x in events[k+1:]:
  if 'sleep' not in x[2]: break
  post.append(x)
 assert pre and post; end=post[-1][1];binwidth=.05;n=int(np.ceil(end/binwidth)); centers=(np.arange(n)+.5)*binwidth
 stfile=a.states_root/name/'states_1s.csv'; st=np.genfromtxt(stfile,delimiter=',',names=True); pos=np.searchsorted(st['start_s'],centers,side='right')-1; ok=pos>=0; pos=np.maximum(pos,0); sleepmask=ok&(centers<st['end_s'][pos])&(st['buz_state'][pos]==(3 if a.state=='nrem' else 5))
 def inside(intervals):
  z=np.zeros(n,bool)
  for start,end,_ in intervals:z|=(centers>=start)&(centers<end)
  return z
 masks=[inside(pre)&sleepmask,inside([events[k]]),inside(post)&sleepmask];assert min(map(np.sum,masks))>2
 if a.state=='rem': assert min(np.sum(masks[0]),np.sum(masks[2]))*binwidth>180, 'REM duration must exceed 180 seconds in pre and post'
 if a.windows and a.state!='nrem': raise ValueError('--windows requires NREM')
 rows=[];cols=[]; mapping={tuple(c):i for i,c in enumerate(allcells)}
 for sh in np.unique(allcells[:,0]):
  res=np.loadtxt(str(stem)+f'.res.{sh}',dtype=np.int64);clu=np.loadtxt(str(stem)+f'.clu.{sh}',dtype=np.int64)[1:];assert len(res)==len(clu)
  for cluster in allcells[allcells[:,0]==sh,1]:
   bins=np.floor(res[clu==cluster]/fs/binwidth).astype(np.int64);bins=bins[(bins>=0)&(bins<n)];rows.append(bins);cols.append(np.full(len(bins),mapping[(sh,cluster)],dtype=np.int32))
 X=coo_matrix((np.ones(sum(map(len,rows)),dtype=np.float64),(np.concatenate(rows),np.concatenate(cols))),shape=(n,len(allcells))).tocsr(); nh=len(hp); mats=[]
 if a.windows:
  def corr_matrix(indices):
   z=X[indices]; num=z.shape[0]; assert num>2
   sums=np.asarray(z.sum(axis=0)).ravel(); ss=np.asarray(z.power(2).sum(axis=0)).ravel()
   cross=(z[:,:nh].T@z[:,nh:]).toarray();den=np.sqrt(np.outer(ss[:nh]-sums[:nh]**2/num,ss[nh:]-sums[nh:]**2/num))
   with np.errstate(invalid='ignore',divide='ignore'): return (cross-np.outer(sums[:nh],sums[nh:])/num)/den
  post_indices=np.flatnonzero(masks[2]); window_bins=int(round(1200/binwidth)); assert len(post_indices)>=3*window_bins, 'Less than 60 minutes of cumulative post-NREM'
  pre_corr=corr_matrix(np.flatnonzero(masks[0]));run_corr=corr_matrix(np.flatnonzero(masks[1])); entries=[]; window_mats=[]
  for i in range(3):
   inds=post_indices[i*window_bins:(i+1)*window_bins];post_corr=corr_matrix(inds);ev,rev=evrev(np.array([pre_corr.ravel(),run_corr.ravel(),post_corr.ravel()])); assert np.isfinite(ev) and np.isfinite(rev)
   entries.append({'window_min':[i*20,(i+1)*20], 'n_bins':len(inds),'nrem_seconds':len(inds)*binwidth,'first_bin_center_s':float(centers[inds[0]]),'last_bin_center_s':float(centers[inds[-1]]),'EV':float(ev),'REV':float(rev)})
   window_mats.append(post_corr)
  out=ROOT/'result'/('fig3c_windows_'+name+'_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f'));out.mkdir(parents=True)
  summary={'session':name,'state':'nrem','state_source':str(stfile),'automatic_state_not_author_manual':True,'source_session':str(source),'pre_events':pre,'run_event':events[k],'post_events':post,'bin_s':binwidth,'bin_method':'[start,end), center labels; FMAToolbox SpikeTrain boundaries not verified','window_definition':'consecutive 20 minutes of accumulated post-NREM bins, not elapsed clock time','hp_pyr_cells':len(hp),'bla_pyr_cells':len(bla),'hp_shanks':len(np.unique(hp[:,0])),'bla_shanks':len(np.unique(bla[:,0])),'meets_cell_criterion':bool(len(hp)>=6 and len(bla)>=6 and len(np.unique(hp[:,0]))>=1 and len(np.unique(bla[:,0]))>=1),'first_window_EV_gt_REV':bool(entries[0]['EV']>entries[0]['REV']),'windows':entries,'git_revision':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()}
  (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');np.savez_compressed(out/'matrices.npz',pre=pre_corr,run=run_corr,post_windows=np.array(window_mats),hp=hp,bla=bla);print(json.dumps({'output':str(out),**summary},indent=2),flush=True);return
 for m in masks:
  z=X[m];num=z.shape[0];sums=np.asarray(z.sum(axis=0)).ravel();ss=np.asarray(z.power(2).sum(axis=0)).ravel(); cross=(z[:,:nh].T@z[:,nh:]).toarray();den=np.sqrt(np.outer(ss[:nh]-sums[:nh]**2/num,ss[nh:]-sums[nh:]**2/num));
  with np.errstate(invalid='ignore',divide='ignore'): mats.append((cross-np.outer(sums[:nh],sums[nh:])/num)/den)
 mats=np.array(mats); hi={tuple(x):i for i,x in enumerate(hp)};bi={tuple(x):i for i,x in enumerate(bla)}; vals=np.array([mats[:,hi[tuple(row[2:4])],bi[tuple(row[4:6])]] for row in cells]).T;assert len({tuple(x[2:]) for x in cells})==len(hp)*len(bla)
 ev,rev=evrev(vals); author_ev,author_rev=evrev(ref.T)
 stats=[]
 for i in range(3):
  good=np.isfinite(vals[i])&np.isfinite(ref[:,i]);diff=vals[i,good]-ref[good,i];stats.append({'matched_pairs':int(good.sum()),'mae':float(np.mean(np.abs(diff))),'correlation':paircorr(vals[i],ref[:,i])})
 out=ROOT/'result'/('fig3ab_spikes_'+a.state+'_'+datetime.datetime.now().strftime('%Y%m%d_%H%M%S_%f'));out.mkdir(parents=True)
 fig,ax=plt.subplots(1,4,figsize=(12,4),constrained_layout=True,gridspec_kw={'width_ratios':[1,1,1,.75]});
 for i,title in enumerate(['Pre '+a.state.upper(),'Run','Post '+a.state.upper()]):
  im=ax[i].imshow(mats[i],aspect='auto',interpolation='nearest',cmap='RdBu_r',vmin=-.05,vmax=.05);ax[i].set_title(title);ax[i].set_xlabel('BLA pyramidal cell');ax[i].set_ylabel('Hippocampal pyramidal cell')
 fig.colorbar(im,ax=ax[:3],label='Pearson correlation',shrink=.75);ax[3].bar(['EV','REV'],[ev,rev],color=['#bf4338','#777']);ax[3].set_title('Automatic '+a.state.upper());fig.suptitle(f'{name} — spike recomputation; automatic sleep scoring');fig.savefig(out/'fig3ab_spikes.png',dpi=180);plt.close(fig)
 summary={'session':name,'spike_fs_hz':fs,'bin_s':binwidth,'bin_method':'[start,end), center labels; not verified against FMAToolbox SpikeTrain','pre_events':pre,'run_event':events[k],'post_events':post,'states_file':str(stfile),'state':a.state,'states':'Buzcode automatic, not author manual','bin_counts':[int(np.sum(m)) for m in masks],'hp_cells':len(hp),'bla_cells':len(bla),'EV':ev,'REV':rev,'author_EV':author_ev,'author_REV':author_rev,'author_comparison_pre_run_post':stats,'git_revision':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()}
 (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');np.savez_compressed(out/'matrices.npz',computed=mats,author_pair_values=ref,pair_index=cells,hp=hp,bla=bla);print(json.dumps({'output':str(out),**summary},indent=2),flush=True)
if __name__=='__main__':main()
