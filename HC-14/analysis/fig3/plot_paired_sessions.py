#!/usr/bin/env python3
"""Plot paired EV/REV for the same sessions in NREM and REM."""
import argparse, csv, datetime as dt, json, subprocess
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.cbook import boxplot_stats
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.stats import wilcoxon

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_NREM = [
 'result/fig3ab_spikes_20261118_151325_389097/summary.json',
 'result/fig3ab_spikes_20261118_151301_528811/summary.json',
 'result/fig3ab_spikes_20261118_151328_459464/summary.json',
 'result/fig3ab_spikes_20261118_151330_237942/summary.json',
 'result/fig3ab_spikes_20261118_151332_324271/summary.json',
 'result/fig3ab_spikes_20261118_151334_911285/summary.json',
]
DEFAULT_REM = [
 'result/fig3ab_spikes_rem_20261118_163952_625192/summary.json',
 'result/fig3ab_spikes_rem_20261118_163954_955019/summary.json',
 'result/fig3ab_spikes_rem_20261118_163957_907381/summary.json',
 'result/fig3ab_spikes_rem_20261118_163959_623567/summary.json',
 'result/fig3ab_spikes_rem_20261118_164001_721047/summary.json',
 'result/fig3ab_spikes_rem_20261118_164004_472325/summary.json',
]

def load_records(paths, expected_state):
 result={}
 for path in paths:
  data=json.loads(path.read_text()); name=data['session']
  if name in result: raise ValueError(f'Duplicate session: {name}')
  if data.get('state','nrem')!=expected_state: raise ValueError(f'Incorrect state: {path}')
  vals=np.array([data['EV'],data['REV']],float)
  if not np.isfinite(vals).all(): raise ValueError(f'Nonfinite values: {path}')
  result[name]={'values':vals,'source':str(path.resolve())}
 return result

def main():
 p=argparse.ArgumentParser(description=__doc__)
 p.add_argument('--nrem',type=Path,nargs='+',help='NREM session summary JSON files')
 p.add_argument('--rem',type=Path,nargs='+',help='REM session summary JSON files')
 a=p.parse_args()
 nrem=load_records(a.nrem or [ROOT/x for x in DEFAULT_NREM],'nrem')
 rem=load_records(a.rem or [ROOT/x for x in DEFAULT_REM],'rem')
 if set(nrem)!=set(rem) or len(nrem)<2: raise ValueError('NREM and REM must have the same distinct sessions')
 names=sorted(nrem); states={'NREM':nrem,'REM':rem}; colors={'Rat08':'#376b9d','Rat10':'#c27a42'}
 data={state:np.array([rec[name]['values'] for name in names]) for state,rec in states.items()}
 tests={state:wilcoxon(v[:,0],v[:,1],alternative='two-sided',method='exact') for state,v in data.items()}
 out=ROOT/'result'/('fig3c_nrem_rem_'+dt.datetime.now().strftime('%Y%m%d_%H%M%S_%f'));out.mkdir(parents=True,exist_ok=False)
 fig,ax=plt.subplots(figsize=(5.2,5.8),layout='constrained')
 positions={'NREM':[0,.55],'REM':[1.5,2.05]}; offsets=np.linspace(.08,.18,len(names));maximum=max(float(np.max(v)) for v in data.values())*100
 for state,v in data.items():
  x=positions[state];percent=v*100
  boxes=ax.boxplot(percent,positions=x,widths=.17,patch_artist=True,whis=1.5,showfliers=False,manage_ticks=False,
    boxprops={'linewidth':.8},medianprops={'color':'red','linewidth':1.25},whiskerprops={'linestyle':'--','color':'#333'},capprops={'color':'#333'},zorder=2)
  for box,color in zip(boxes['boxes'],['#ffa500','#222222']):box.set_facecolor(color);box.set_edgecolor(color)
  for i,name in enumerate(names):
   xx=np.array(x)+offsets[i];color=colors.get(name[:5],'#777777')
   ax.plot(xx,percent[i],color=color,alpha=.48,lw=.75,zorder=3)
   ax.scatter(xx,percent[i],s=22,color=color,edgecolor='white',linewidth=.5,zorder=4,clip_on=False)
  height=maximum*(1.08 if state=='NREM' else .21)
  height=max(height,float(percent.max())+maximum*.065)
  ax.plot([x[0],x[0],x[1],x[1]],[height-maximum*.015,height,height,height-maximum*.015],color='#222',lw=1)
  ax.text(np.mean(x),height+maximum*.012,f'P = {tests[state].pvalue:.5f}',ha='center',va='bottom',fontsize=9)
 ax.set_xticks([0,.55,1.5,2.05],['EV','REV','EV','REV']);ax.set_xlim(-.27,2.43);ax.set_ylim(0,maximum*1.25)
 ax.set_ylabel('Explained variance (%)');ax.set_title('Hippocampus–BLA reactivation',fontsize=12)
 ax.text(.275,-.105,'NREM',transform=ax.get_xaxis_transform(),ha='center',va='top')
 ax.text(1.775,-.105,'REM',transform=ax.get_xaxis_transform(),ha='center',va='top')
 ax.spines[['top','right']].set_visible(False)
 ax.legend(handles=[Patch(facecolor='#ffa500',label='EV'),Patch(facecolor='#222',label='REV'),Line2D([0],[0],color='red',label='Median'),Line2D([0],[0],marker='o',color=colors['Rat08'],lw=.8,label='Rat08'),Line2D([0],[0],marker='o',color=colors['Rat10'],lw=.8,label='Rat10')],frameon=False,loc='upper right',fontsize=8)
 fig.savefig(out/'fig3c_nrem_rem.png',dpi=220,bbox_inches='tight');fig.savefig(out/'fig3c_nrem_rem.svg',bbox_inches='tight');plt.close(fig)
 with (out/'session_values.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['session','state','EV','REV','source']);w.writeheader()
  for state,records in states.items():
   for name in names:w.writerow({'session':name,'state':state,'EV':records[name]['values'][0],'REV':records[name]['values'][1],'source':records[name]['source']})
 def box_info(v):
  return [{k:(x.tolist() if hasattr(x,'tolist') else float(x)) for k,x in item.items() if k in ('q1','med','q3','whislo','whishi','fliers')} for item in boxplot_stats(v*100,whis=1.5)]
 summary={'n_sessions':len(names),'sessions':names,'states':{state:{'mean':np.mean(v,axis=0).tolist(),'boxplot_percent':box_info(v),'wilcoxon':{'alternative':'two-sided','method':'exact','statistic':float(tests[state].statistic),'p_value':float(tests[state].pvalue)},'sources':[states[state][name]['source'] for name in names]} for state,v in data.items()},'whiskers':'observations within 1.5 IQR; all points shown','state_scoring':'Buzcode automatic, not author manual','git_revision':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'created_at':dt.datetime.now().astimezone().isoformat()}
 (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({'output':str(out),**summary},indent=2))
if __name__=='__main__':main()
