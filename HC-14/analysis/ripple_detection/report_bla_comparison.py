#!/usr/bin/env python3
"""Create consolidated band and baseline comparison with QC provenance."""
import argparse,csv,json,os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def read(path):
 with path.open(newline='') as f:return list(csv.DictReader(f))
def main():
 p=argparse.ArgumentParser();p.add_argument('--old',required=True,type=Path);p.add_argument('--wide',required=True,type=Path);p.add_argument('--sleep-baseline',required=True,type=Path);a=p.parse_args();rows=[]
 for stage in ['sleep','rem','nrem']:
  data=[{r['session']:r for r in read(path/(stage+'_summary.csv'))} for path in (a.old,a.wide,a.sleep_baseline)];assert all(set(d)==set(data[0]) for d in data)
  for s in sorted(data[0]):
   x,y,z=(d[s] for d in data);assert float(x['duration_hours'])==float(y['duration_hours'])==float(z['duration_hours']);rows.append({'session':s,'stage':stage,'duration_hours':x['duration_hours'],'old_100_200_count':x['bla_events'],'old_100_200_rate':x['bla_events_per_hour'],'wide_100_300_count':y['bla_events'],'wide_100_300_rate':y['bla_events_per_hour'],'wide_sleep_baseline_count':z['bla_events'],'wide_sleep_baseline_rate':z['bla_events_per_hour']})
 with (a.wide/'comparison_all_stages.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 fig,axes=plt.subplots(3,1,figsize=(12,9),layout='constrained');colors=['#9f8b6d','#3d7296','#ce8446'];sessions=sorted(set(x['session'] for x in rows));xx=np.arange(len(sessions));width=.25
 for ax,stage in zip(axes,['sleep','nrem','rem']):
  subset={r['session']:r for r in rows if r['stage']==stage}
  for i,(col,label) in enumerate([('old_100_200_rate','100–200 Hz, whole-epoch baseline'),('wide_100_300_rate','100–300 Hz, whole-epoch baseline'),('wide_sleep_baseline_rate','100–300 Hz, REM + NREM baseline')]):
   ax.bar(xx+(i-1)*width,[float(subset[s][col]) for s in sessions],width,label=label,color=colors[i])
  ax.set_title(stage.upper());ax.set_ylabel('BLA candidates / h');ax.set_xticks(xx,[s.replace('Rat','R') for s in sessions],rotation=0,fontsize=8);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
 axes[0].legend(frameon=False,ncol=3,fontsize=8);fig.suptitle('BLA candidate rates: frequency band and baseline sensitivity');fig.savefig(a.wide/'band_baseline_comparison.png',dpi=170);plt.close(fig)
 print('Wrote',a.wide/'comparison_all_stages.csv')
if __name__=='__main__':main()
