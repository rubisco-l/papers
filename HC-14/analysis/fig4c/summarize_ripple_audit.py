#!/usr/bin/env python3
"""Compare controlled detector conditions to author post-sleep peaks."""
import argparse,csv,json,hashlib,datetime,subprocess,os
os.environ.setdefault("MPLCONFIGDIR", "/tmp/hc14-matplotlib")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
import numpy as np

def main():
 p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--event-file',type=Path,required=True);a=p.parse_args();author=[]
 for line in a.event_file.read_text().splitlines():
  x=line.split();t=float(x[0])/1000
  if x[2].lower()=='peak' and 13492.6<=t<24156.8:author.append(t)
 out=[]
 for f in sorted(a.run.glob('*_events.csv')):
  name=f.name.removesuffix('_events.csv');e=list(csv.DictReader(f.open()));det=np.array([float(r['peak_s']) for r in e]);edges=[]
  for i,t in enumerate(author):
   for j in range(np.searchsorted(det,t-.05),np.searchsorted(det,t+.05,side='right')):edges.append((abs(det[j]-t),i,j))
  useda=set();usedd=set()
  for _,i,j in sorted(edges):
   if i not in useda and j not in usedd:useda.add(i);usedd.add(j)
  meta=json.loads((a.run/(name+'_diagnostics.json')).read_text());out.append({'condition':name,'author_events':len(author),'detected':len(det),'matched':len(useda),'author_match_pct':100*len(useda)/len(author),'detected_match_pct':100*len(usedd)/len(det) if len(det) else 0,'baseline_mean_power':meta['baseline_mean_smoothed_power'],'baseline_sd_power':meta['baseline_sd_smoothed_power'],'high_threshold_power':meta['high_threshold_raw_power']})
 with (a.run/'condition_summary.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=out[0]);w.writeheader();w.writerows(out)
 minute=list(csv.DictReader((a.run/'ch7_minute_power.csv').open())); sd=np.array([float(x['sd_power']) for x in minute]); means=np.array([float(x['mean_power']) for x in minute]); times=np.array([float(x['start_s']) for x in minute]); selected=np.array([bool(int(x['selected_for_baseline'])) for x in minute]); v=sd**2+(means-means.mean())**2
 stats={'minutes':len(sd),'selected_minute_start_s':times[selected].tolist(),'sd_quantiles_0_50_90_95_99_100':np.percentile(sd,[0,50,90,95,99,100]).tolist(),'top_1_minute_fraction_of_variance':float(np.sort(v)[-1:].sum()/v.sum()),'top_3_minutes_fraction_of_variance':float(np.sort(v)[-3:].sum()/v.sum()),'variance_note':'Equal length full 60 s blocks only, within- and between-block variance; final partial minute omitted','matched_scope':'post-sleep; one-to-one ascending peak difference <= 50 ms; author is reference','limitations':['median-SD minute chosen from same data, exploratory not independent validation','detector has no non-HPC artifact rejection','unknown author detector channel and normalization']}
 (a.run/'minute_summary.json').write_text(json.dumps(stats,indent=2)+'\n')
 fig,ax=plt.subplots(figsize=(11,3.8),layout='constrained');ax.plot((times-13492.6)/60,sd,lw=1,color='#315a90');ax.scatter((times[selected]-13492.6)/60,sd[selected],color='#ec6a40',zorder=4,label='Selected median-SD minute');ax.axhline(out[[x['condition'] for x in out].index('ch7_full')]['baseline_sd_power'],color='#a72c29',ls='--',label='Whole-epoch SD');ax.set_yscale('log');ax.set(xlabel='Minutes from second sleep start',ylabel='60-second power SD (log scale)',title='Channel 7: ripple-band power variability');ax.legend(frameon=False);fig.savefig(a.run/'minute_power_sd.png',dpi=180);plt.close(fig)
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
