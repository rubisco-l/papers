#!/usr/bin/env python3
"""Plot cumulative post-NREM 20-min EV/REV after paper's session filters."""
import argparse,csv,datetime as dt,json,subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import wilcoxon
ROOT=Path(__file__).resolve().parents[2]
DEFAULT_INPUTS=[
 'result/fig3c_windows_Rat08-20130708_20261118_171903_319610/summary.json',
 'result/fig3c_windows_Rat08-20130709_20261118_171905_411440/summary.json',
 'result/fig3c_windows_Rat08-20130710_20261118_171908_186854/summary.json',
 'result/fig3c_windows_Rat10-20140619_20261118_171909_700134/summary.json',
 'result/fig3c_windows_Rat10-20140620_20261118_171911_543744/summary.json',
 'result/fig3c_windows_Rat10-20140622_20261118_171913_935926/summary.json',
]
def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('inputs',nargs='*',type=Path);args=p.parse_args();paths=args.inputs or [ROOT/x for x in DEFAULT_INPUTS]; records=[]
 for path in paths:
  d=json.loads(path.read_text()); assert d['state']=='nrem' and len(d['windows'])==3
  assert all(w['n_bins']==24000 and w['nrem_seconds']==1200 for w in d['windows'])
  d['source_summary']=str(path.resolve());d['included']=d['meets_cell_criterion'] and d['first_window_EV_gt_REV'];records.append(d)
 records.sort(key=lambda d:d['session']);assert len({d['session'] for d in records})==len(records)
 included=[d for d in records if d['included']];assert len(included)>=2, 'Too few eligible sessions for comparison'
 values=np.array([[[w['EV'],w['REV']] for w in d['windows']] for d in included]); assert np.isfinite(values).all()
 tests=[wilcoxon(values[:,i,0],values[:,i,1],alternative='two-sided',method='exact') for i in range(3)]
 out=ROOT/'result'/('fig3c_nrem_time_'+dt.datetime.now().strftime('%Y%m%d_%H%M%S_%f'));out.mkdir(parents=True,exist_ok=False)
 fig,ax=plt.subplots(figsize=(5.8,5.6),layout='constrained');positions=[[0,.45],[1.18,1.63],[2.36,2.81]];colors={'Rat08':'#376b9d','Rat10':'#c27a42'};offsets=np.linspace(.08,.17,len(included));mx=float(values.max())*100
 for i,pos in enumerate(positions):
  pct=values[:,i,:]*100
  boxes=ax.boxplot(pct,positions=pos,widths=.16,patch_artist=True,whis=1.5,showfliers=False,manage_ticks=False,medianprops={'color':'red','linewidth':1.2},whiskerprops={'linestyle':'--','color':'#333'},capprops={'color':'#333'},boxprops={'linewidth':.8})
  for box,color in zip(boxes['boxes'],['#ffa500','#222']):box.set_facecolor(color);box.set_edgecolor(color)
  for j,d in enumerate(included):
   x=np.array(pos)+offsets[j];c=colors.get(d['session'][:5],'#777');ax.plot(x,pct[j],color=c,alpha=.5,lw=.8,zorder=3);ax.scatter(x,pct[j],s=25,color=c,edgecolor='white',linewidth=.5,zorder=4,clip_on=False)
  height=max(float(pct.max())+mx*.09,mx*.22);ax.plot([pos[0],pos[0],pos[1],pos[1]],[height-mx*.018,height,height,height-mx*.018],color='#222',lw=.9);ax.text(np.mean(pos),height+mx*.018,f'P = {tests[i].pvalue:.4f}',ha='center',fontsize=8)
 ax.set_xticks(np.array(positions).mean(axis=1),['0–20 min','20–40 min','40–60 min']);ax.set_xlim(-.24,3.17);ax.set_ylim(0,mx*1.28);ax.set_ylabel('Explained variance (%)');ax.set_xlabel('Cumulative post-training NREM');ax.set_title(f'Hippocampus–BLA reactivation (n = {len(included)} sessions)',fontsize=11);ax.spines[['top','right']].set_visible(False)
 ax.legend(handles=[Patch(facecolor='#ffa500',label='EV'),Patch(facecolor='#222',label='REV'),Line2D([0],[0],color='red',label='Median'),Line2D([0],[0],marker='o',color=colors['Rat08'],lw=.7,label='Rat08'),Line2D([0],[0],marker='o',color=colors['Rat10'],lw=.7,label='Rat10')],frameon=False,loc='upper right',fontsize=8)
 fig.savefig(out/'fig3c_nrem_time.png',dpi=220,bbox_inches='tight');fig.savefig(out/'fig3c_nrem_time.svg',bbox_inches='tight');plt.close(fig)
 with (out/'all_session_windows.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['session','window','EV','REV','hp_pyr_cells','bla_pyr_cells','meets_cell_criterion','first_window_EV_gt_REV','included','source']);w.writeheader()
  for d in records:
   for t in d['windows']:w.writerow({'session':d['session'],'window':f"{t['window_min'][0]}–{t['window_min'][1]}",'EV':t['EV'],'REV':t['REV'],'hp_pyr_cells':d['hp_pyr_cells'],'bla_pyr_cells':d['bla_pyr_cells'],'meets_cell_criterion':d['meets_cell_criterion'],'first_window_EV_gt_REV':d['first_window_EV_gt_REV'],'included':d['included'],'source':d['source_summary']})
 summary={'included_sessions':[d['session'] for d in included],'excluded_sessions':[{'session':d['session'],'meets_cell_criterion':d['meets_cell_criterion'],'first_window_EV_gt_REV':d['first_window_EV_gt_REV']} for d in records if not d['included']],'selection':'at least 6 pyramidal cells and 1 shank per structure; first 20-minute EV > REV','state':'Buzcode automatic NREM; not author manual','window_definition':'accumulated NREM time, 20 minutes per window','test':'two-sided exact paired Wilcoxon; exploratory, first window selected based on direction','p_values':[float(t.pvalue) for t in tests],'test_statistics':[float(t.statistic) for t in tests],'box_whiskers':'1.5 IQR; all session points shown','sources':[d['source_summary'] for d in records],'git_revision':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()}
 (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({'output':str(out),**summary},indent=2))
if __name__=='__main__':main()
