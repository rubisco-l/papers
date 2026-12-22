#!/usr/bin/env python3
"""Match each session's artifact-cleaned ripples against author events."""
import argparse,csv,json,hashlib,datetime,subprocess
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from compare_clean_baseline import author_read,convert,match,read

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for chunk in iter(lambda:f.read(2**20),b''):h.update(chunk)
 return h.hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',required=True,type=Path);p.add_argument('--data-root',required=True,type=Path);p.add_argument('--info-root',required=True,type=Path);a=p.parse_args();summaries=[];missing=[]
 for d in sorted(a.run.glob('Rat*-20*')):
  if not (d/'detector_parameters.json').exists():missing.append(d.name);continue
  meta=json.loads((d/'detector_parameters.json').read_text());name=d.name;rat=name[:5];author_file=a.data_root/rat/name/(name+'.rip.evt');auth=author_read(author_file);detect=convert(read(d/'detected_events.csv'));masks=read(d/'artifact_intervals.csv');out=[];counts=[]
  for ep,(start,end) in enumerate(meta['intervals'],1):
   mask=np.array([[float(r['start_s']),float(r['stop_s'])] for r in masks if int(r['epoch'])==ep]).reshape(-1,2)
   def inside(r):return start<=r['peak_s']<end
   def overlap(r):return bool(np.any((r['start_s']<mask[:,1])&(r['stop_s']>mask[:,0])))
   allref=[x for x in auth if inside(x)];ref=[x for x in allref if not overlap(x)];det=[x for x in detect if inside(x)];assert not any(overlap(x) for x in det)
   ai,di,pairs=match(ref,det);dp=np.array([r['peak_s'] for r in det]);ii=[];jj=[]
   for i,r in enumerate(ref):
    t=r['peak_s']
    for j in range(np.searchsorted(dp,t-.05),np.searchsorted(dp,t+.05,side='right')):ii.append(i);jj.append(j)
   graph=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(ref),len(det)));maxmatch=int((maximum_bipartite_matching(graph,perm_type='column')>=0).sum()) if len(ref) and len(det) else 0
   for i,j in pairs:out.append(dict(epoch=ep,status='matched',author_start_s=ref[i]['start_s'],author_peak_s=ref[i]['peak_s'],author_stop_s=ref[i]['stop_s'],detected_start_s=det[j]['start_s'],detected_peak_s=det[j]['peak_s'],detected_stop_s=det[j]['stop_s'],delta_ms=1000*(det[j]['peak_s']-ref[i]['peak_s'])))
   for i,r in enumerate(ref):
    if i not in ai:out.append(dict(epoch=ep,status='author_only',author_start_s=r['start_s'],author_peak_s=r['peak_s'],author_stop_s=r['stop_s']))
   for j,r in enumerate(det):
    if j not in di:out.append(dict(epoch=ep,status='detected_only',detected_start_s=r['start_s'],detected_peak_s=r['peak_s'],detected_stop_s=r['stop_s']))
   diag=meta['diagnostics'][ep-1];counts.append(dict(epoch=ep,start_s=start,stop_s=end,mask_seconds=diag['mask_seconds'],baseline_sd=diag['baseline_sd_smoothed_power'],author_total=len(allref),author_excluded=len(allref)-len(ref),author_eligible=len(ref),detected=len(det),matched=len(pairs),maximum_cardinality=maxmatch))
  fields=['epoch','status','author_start_s','author_peak_s','author_stop_s','detected_start_s','detected_peak_s','detected_stop_s','delta_ms']
  with (d/'event_comparison.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(out)
  A=sum(x['author_eligible'] for x in counts);D=sum(x['detected'] for x in counts);M=sum(x['matched'] for x in counts);sec=sum(x['mask_seconds'] for x in counts);total=sum(x['stop_s']-x['start_s'] for x in counts)
  stats={'session':name,'selected_channel0':meta['selected_channel0'],'mask_channels0':meta['jump_channel0'],'epochs':counts,'sleep_hours':total/3600,'mask_seconds':sec,'mask_percent':100*sec/total,'author_total':sum(x['author_total'] for x in counts),'author_excluded':sum(x['author_excluded'] for x in counts),'author_eligible':A,'detected':D,'matched':M,'author_match_percent':100*M/A if A else None,'detected_match_percent':100*M/D if D else None,'source_sha256':{'author_evt':sha(author_file),'xml':sha(a.data_root/rat/name/(name+'.xml')),'cat_evt':sha(a.data_root/rat/name/(name+'.cat.evt')),'shank_channels':sha(a.info_root/(rat+'-Info')/'ShankChannels.mat'),'detected_events':sha(d/'detected_events.csv'),'mask':sha(d/'artifact_intervals.csv')},'limitations':['1000 ADC, 1-second margin exploratory','artifact mask uses selected and second-ranked HPC channels','SD estimated separately per .cat.evt sleep sub-epoch','no non-HPC control','matching author events is not ground truth']}
  (d/'comparison_summary.json').write_text(json.dumps(stats,indent=2)+'\n');summaries.append(stats)
 cols=['session','selected_channel0','mask_channels0','sleep_hours','mask_seconds','mask_percent','author_total','author_excluded','author_eligible','detected','matched','author_match_percent','detected_match_percent'];
 if summaries:
  with (a.run/'session_summary.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows(summaries)
 root=Path(__file__).resolve().parents[2];provenance={'timestamp':datetime.datetime.now().astimezone().isoformat(),'git_head_before_run':subprocess.run(['git','rev-parse','HEAD'],cwd=root,capture_output=True,text=True).stdout.strip(),'scripts_sha256':{str(p):sha(p) for p in [root/'analysis/fig4c/detect_clean_baseline.m',root/'analysis/fig4c/run_clean_baseline_batch.m',root/'analysis/fig4c/compare_clean_batch.py',root/'analysis/fig4c/compat/bz_FindRipples_cleanmask.m']},'missing_or_failed':missing,'scope':'only listed sleep intervals; remove events overlapping mask on both sides','matching':'greedy one-to-one nearest peak <=50ms, max cardinality audited per epoch','important':'adjacent separately annotated sleep epochs normalized separately, not concatenated'};(a.run/'batch_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n');print(json.dumps({'sessions':[{k:s[k] for k in cols} for s in summaries],'missing':missing},indent=2))
if __name__=='__main__':main()
