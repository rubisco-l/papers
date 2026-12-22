#!/usr/bin/env python3
"""Compare SD scaling with author ripple annotations in the same clean masks."""
import argparse,csv,datetime,hashlib,json,subprocess
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from compare_clean_baseline import author_read,convert,match,read

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',required=True,type=Path);p.add_argument('--batch',required=True,type=Path);p.add_argument('--pilot',required=True,type=Path);p.add_argument('--data-root',required=True,type=Path);a=p.parse_args();rows=[];epochrows=[];inputhash={};incomplete=[];details=[]
 for d in sorted(a.run.glob('Rat*-20*')):
  name=d.name;ref=a.pilot if name=='Rat08-20130708' else a.batch/name
  if not (d/'diagnostics.json').exists():incomplete.append(name);continue
  meta=json.loads((ref/'detector_parameters.json').read_text());masks=read(ref/'artifact_intervals.csv');authorfile=a.data_root/name[:5]/name/(name+'.rip.evt');author=author_read(authorfile)
  files={'0.75':d/'sd_075_events.csv','1.00':ref/'detected_events.csv','1.25':d/'sd_125_events.csv'}
  for x in [authorfile,ref/'detector_parameters.json',ref/'artifact_intervals.csv',d/'diagnostics.json',*files.values()]:inputhash[str(x.resolve())]=sha(x)
  for scale,path in files.items():
   detected=convert(read(path));counter={'author':0,'detected':0,'matched':0,'author_excluded':0,'maxcard':0};durations=[]
   for ep,(start,end) in enumerate(meta['intervals'],1):
    bad=np.array([[float(r['start_s']),float(r['stop_s'])] for r in masks if int(r['epoch'])==ep]).reshape(-1,2)
    def inside(r):return start<=r['peak_s']<end
    def overlap(r):return bool(np.any((r['start_s']<bad[:,1])&(r['stop_s']>bad[:,0])))
    allref=[r for r in author if inside(r)];refevents=[r for r in allref if not overlap(r)];detevents=[r for r in detected if inside(r)];assert not any(overlap(r) for r in detevents);ai,di,pairs=match(refevents,detevents);dp=np.array([r['peak_s'] for r in detevents]);ii=[];jj=[]
    for i,x in enumerate(refevents):
     for j in range(np.searchsorted(dp,x['peak_s']-.05),np.searchsorted(dp,x['peak_s']+.05,side='right')):ii.append(i);jj.append(j)
    graph=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(refevents),len(detevents)));mx=int((maximum_bipartite_matching(graph,perm_type='column')>=0).sum()) if len(refevents) and len(detevents) else 0
    counter['author']+=len(refevents);counter['detected']+=len(detevents);counter['matched']+=len(pairs);counter['author_excluded']+=len(allref)-len(refevents);counter['maxcard']+=mx
    durations.extend(1000*(r['stop_s']-r['start_s']) for r in detevents)
    epochrows.append(dict(session=name,epoch=ep,sd_factor=scale,channel0=meta['selected_channel0'],baseline_sd=meta['diagnostics'][ep-1]['baseline_sd_smoothed_power'],author_eligible=len(refevents),author_excluded=len(allref)-len(refevents),detected=len(detevents),matched=len(pairs),maximum_cardinality=mx))
    for i,j in pairs:details.append(dict(session=name,epoch=ep,sd_factor=scale,status='matched',author_peak_s=refevents[i]['peak_s'],detected_peak_s=detevents[j]['peak_s']))
    for i,x in enumerate(refevents):
     if i not in ai:details.append(dict(session=name,epoch=ep,sd_factor=scale,status='author_only',author_peak_s=x['peak_s'],detected_peak_s=''))
    for j,x in enumerate(detevents):
     if j not in di:details.append(dict(session=name,epoch=ep,sd_factor=scale,status='detected_only',author_peak_s='',detected_peak_s=x['peak_s']))
   A=counter['author'];D=counter['detected'];M=counter['matched'];rows.append(dict(session=name,sd_factor=scale,channel0=meta['selected_channel0'],author_eligible=A,author_excluded=counter['author_excluded'],detected=D,matched=M,author_only=A-M,detected_only=D-M,author_match_pct=100*M/A if A else None,detected_match_pct=100*M/D if D else None,median_duration_ms=float(np.median(durations)) if durations else None,maxcard_matches=counter['maxcard']))
 for name,tab in [('session_by_scale.csv',rows),('epoch_by_scale.csv',epochrows),('event_comparison_by_scale.csv',details)]:
  with (a.run/name).open('w',newline='') as f:
   w=csv.DictWriter(f,fieldnames=tab[0]);w.writeheader();w.writerows(tab)
 totals=[]
 for scale in ('0.75','1.00','1.25'):
  rr=[r for r in rows if r['sd_factor']==scale];A=sum(r['author_eligible'] for r in rr);D=sum(r['detected'] for r in rr);M=sum(r['matched'] for r in rr);totals.append(dict(sd_factor=scale,sessions=len(rr),author_eligible=A,detected=D,matched=M,author_only=A-M,detected_only=D-M,author_match_pct=100*M/A,detected_match_pct=100*M/D))
 with (a.run/'pooled_summary.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=totals[0]);w.writeheader();w.writerows(totals)
 root=Path(__file__).resolve().parents[2];source=[root/'analysis/fig4c/sd_sensitivity_batch.m',root/'analysis/fig4c/compare_sd_sensitivity.py',root/'analysis/fig4c/compat/bz_FindRipples_cleanmask.m',root/'analysis/fig2c_batch/compat/FindInInterval.m'];info={'timestamp':datetime.datetime.now().astimezone().isoformat(),'git_head_before_run':subprocess.run(['git','rev-parse','HEAD'],cwd=root,capture_output=True,text=True).stdout.strip(),'scope':'sleep subepochs; author events overlapping fixed artifact masks excluded','factors':[.75,1,1.25],'thresholds':'mu + (1*factor)*SD for bounds; mu + (4*factor)*SD for peak; both vary','comparison':'greedy one-to-one peak differences <=50ms; max-cardinality verified per epoch','incomplete':incomplete,'input_sha256':inputhash,'source_sha256':{str(p):sha(p) for p in source},'caveats':['Author event list is comparison reference not ground truth','mask and threshold choices not independently validated','adjacent sleep subepochs separately normalized','no nonhippocampal noise channel']};(a.run/'provenance.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps({'pooled':totals,'incomplete':incomplete},indent=2))
if __name__=='__main__':main()
