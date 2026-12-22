#!/usr/bin/env python3
"""Compare new detector, author and previous conditions using identical mask."""
import argparse,csv,json,hashlib,datetime,subprocess
from pathlib import Path
import numpy as np

def read(path):
 with path.open(newline='') as f:return list(csv.DictReader(f))
def author_read(path):
 out=[];q=[]
 for line in path.read_text().splitlines():
  p=line.split();t=float(p[0])/1000
  if p[2].lower()=='start':assert not q;q=[t]
  elif p[2].lower()=='peak':assert len(q)==1;q.append(t)
  elif p[2].lower()=='stop':assert len(q)==2;out.append({'start_s':q[0],'peak_s':q[1],'stop_s':t});q=[]
  else:raise ValueError(line)
 assert not q;return out
def convert(rows):return [{k:float(r[k]) for k in ('start_s','peak_s','stop_s')} for r in rows]
def match(ref,det,tol=.05):
 dp=np.array([x['peak_s'] for x in det]);assert np.all(np.diff(dp)>=0);edges=[]
 for i,x in enumerate(ref):
  t=x['peak_s']
  for j in range(np.searchsorted(dp,t-tol,'left'),np.searchsorted(dp,t+tol,'right')):edges.append((abs(dp[j]-t),i,j))
 ai=set();di=set();pairs=[]
 for _,i,j in sorted(edges):
  if i not in ai and j not in di:ai.add(i);di.add(j);pairs.append((i,j))
 return ai,di,pairs

def main():
 p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--pilot',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--author',type=Path,required=True);a=p.parse_args();params=json.loads((a.run/'detector_parameters.json').read_text());epochs=params['intervals'];masks=read(a.run/'artifact_intervals.csv');bad={ep:np.array([[float(r['start_s']),float(r['stop_s'])] for r in masks if int(r['epoch'])==ep]).reshape(-1,2) for ep in (1,2)}
 def overlap(r,ep):return bool(np.any((r['start_s']<bad[ep][:,1])&(r['stop_s']>bad[ep][:,0])))
 def in_epoch(r,ep):return epochs[ep-1][0]<=r['peak_s']<epochs[ep-1][1]
 source={'author':author_read(a.author),'original_full':convert(read(a.pilot/'detected_events.csv')),'median_minute':convert(read(a.audit/'ch7_median_minute_events.csv')),'clean_baseline':convert(read(a.run/'detected_events.csv'))}
 details=[];summary=[]
 for ep in (1,2):
  allref=[r for r in source['author'] if in_epoch(r,ep)];ref=[r for r in allref if not overlap(r,ep)];
  for name in ('original_full','median_minute','clean_baseline'):
   if ep==1 and name=='median_minute':continue
   alldet=[r for r in source[name] if in_epoch(r,ep)];det=[r for r in alldet if not overlap(r,ep)];ai,di,pairs=match(ref,det);summary.append({'epoch':ep,'condition':name,'author_total':len(allref),'author_excluded_by_mask':len(allref)-len(ref),'author_eligible':len(ref),'detected_total':len(alldet),'detected_excluded_by_mask':len(alldet)-len(det),'detected_eligible':len(det),'matched':len(pairs),'author_match_pct':100*len(pairs)/len(ref),'detected_match_pct':100*len(pairs)/len(det) if det else None})
   for i,j in pairs:details.append({'epoch':ep,'condition':name,'status':'matched','author_peak_s':ref[i]['peak_s'],'detected_peak_s':det[j]['peak_s'],'delta_ms':1000*(det[j]['peak_s']-ref[i]['peak_s'])})
   for i,r in enumerate(ref):
    if i not in ai:details.append({'epoch':ep,'condition':name,'status':'author_only','author_peak_s':r['peak_s']})
   for i,r in enumerate(det):
    if i not in di:details.append({'epoch':ep,'condition':name,'status':'detected_only','detected_peak_s':r['peak_s']})
  # Pair new and previous detections directly on the common eligible time.
  ref=[r for r in source['original_full'] if in_epoch(r,ep) and not overlap(r,ep)];det=[r for r in source['clean_baseline'] if in_epoch(r,ep) and not overlap(r,ep)];ai,di,pairs=match(ref,det)
  for i,j in pairs:details.append({'epoch':ep,'condition':'clean_vs_original','status':'matched','author_peak_s':ref[i]['peak_s'],'detected_peak_s':det[j]['peak_s'],'delta_ms':1000*(det[j]['peak_s']-ref[i]['peak_s'])})
  for i,r in enumerate(ref):
   if i not in ai:details.append({'epoch':ep,'condition':'clean_vs_original','status':'previous_only','author_peak_s':r['peak_s']})
  for i,r in enumerate(det):
   if i not in di:details.append({'epoch':ep,'condition':'clean_vs_original','status':'clean_only','detected_peak_s':r['peak_s']})
  summary.append({'epoch':ep,'condition':'clean_vs_original','author_total':len(ref),'author_excluded_by_mask':0,'author_eligible':len(ref),'detected_total':len(det),'detected_excluded_by_mask':0,'detected_eligible':len(det),'matched':len(pairs),'author_match_pct':100*len(pairs)/len(ref),'detected_match_pct':100*len(pairs)/len(det)})
 for filename,rows in (('comparison_summary.csv',summary),('comparison_pairs.csv',details)):
  with (a.run/filename).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
 meta={'timestamp':datetime.datetime.now().astimezone().isoformat(),'scope':'event peak in sleep; events overlapping artifact mask removed in all conditions','matching':'one-to-one global ascending absolute peak difference, <=50ms; not guaranteed maximum cardinality','comparison_pairs_column_note':'author_peak_s contains original detector peak for clean_vs_original','limits':['1000 ADC and +/-1s are exploratory, not author parameters','only simultaneous jumps in HPC 7 and 13 are marked; other artifacts may remain','matched author events are a reference not verified ground truth','no non-HPC control; SWS not used; sleep epoch comparisons'],'input_sha256':{str(x.resolve()):hashlib.sha256(x.read_bytes()).hexdigest() for x in (a.author,a.pilot/'detected_events.csv',a.audit/'ch7_median_minute_events.csv',a.run/'artifact_intervals.csv',a.run/'detected_events.csv')}};(a.run/'comparison_provenance.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
