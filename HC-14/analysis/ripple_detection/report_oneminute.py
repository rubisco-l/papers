#!/usr/bin/env python3
"""Render held-out results and quantitative threshold diagnostics."""
import argparse,csv,json,os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--run',type=Path,required=True);a=ap.parse_args();r=[x for x in read(a.run/'comparison.csv') if x['scope']=='sleep_heldout'];sessions=sorted(set(x['session'] for x in r));conditions=['epoch','one_minute','one_minute_rank2','one_minute_rank3','fma_one_minute'];lines=['# One-minute NREM baseline pilot','','Exploratory automatic selection; Buzcode/FMAToolbox use matching project parameters, not established author parameters. Labels interpreted as channel zero-based hypothesis only. Automatic REM/NREM states unvalidated. Sleep held-out excludes every chosen baseline interval from all conditions by peak.','','| Session | Channel | Method | Author eligible | Detected | Matched | Author match % | Detection match % |','|---|---:|---|---:|---:|---:|---:|---:|']
 for s in sessions:
  for cond in conditions:
   v=next(x for x in r if x['session']==s and x['condition']==cond);lines.append(f"| {s} | {v['channel0']} | {cond} | {int(v['author_eligible']):,} | {int(v['detected']):,} | {int(v['matched']):,} | {float(v['author_match_pct']):.1f} | {float(v['detected_match_pct']):.1f} |")
 lines+=['','States, matched author reference and denominator are identical between conditions for each session; no independent physiological truth. Wake and all candidate baselines excluded by event peak.',''];(a.run/'report.md').write_text('\n'.join(lines)+'\n')
 fig,axes=plt.subplots(2,1,figsize=(12,8),layout='constrained');x=np.arange(len(sessions));w=.15;col=['#58636f','#1c829c','#4da787','#b6a060','#d87d42'];names=['Long baseline (Buzcode)','60 s rank 1 (Buzcode)','60 s rank 2 (Buzcode)','60 s rank 3 (Buzcode)','60 s rank 1 (FMAToolbox)']
 for i,(condition,name) in enumerate(zip(conditions,names)):
  v=[next(t for t in r if t['session']==s and t['condition']==condition) for s in sessions]
  for ax,key in zip(axes,['author_match_pct','detected_match_pct']):ax.bar(x+(i-2)*w,[float(t[key]) for t in v],w,color=col[i],label=name)
 for ax,label in zip(axes,['Matched / author events (%)','Matched / detected events (%)']):ax.set_xticks(x,sessions,fontsize=8);ax.set_ylabel(label);ax.set_ylim(0,105);ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True)
 axes[0].legend(ncol=3,fontsize=7,frameon=False);fig.suptitle('Held-out automatically scored sleep: baseline and detector comparison');fig.savefig(a.run/'heldout_comparison.png',dpi=160);plt.close(fig)
 print(a.run/'report.md')
if __name__=='__main__':main()
