#!/usr/bin/env python3
"""One-to-one author/detector comparison with explicit peak-time tolerance."""
import argparse,csv,json,hashlib
from pathlib import Path
import numpy as np

def main():
 p=argparse.ArgumentParser();p.add_argument('--event-file',type=Path,required=True);p.add_argument('--run',type=Path,required=True);p.add_argument('--states',type=Path,required=True);p.add_argument('--tolerance-ms',type=float,default=50);a=p.parse_args();d=a.run
 params=json.loads((d/'detector_parameters.json').read_text());epochs=params['sleep_intervals_s'];det=list(csv.DictReader((d/'detected_events.csv').open())); det=[{k:float(r[k]) for k in ('start_s','peak_s','stop_s')} for r in det];evt=[];cur=[]
 for line in a.event_file.read_text().splitlines():
  x=line.split(); t=float(x[0])/1000
  if x[2].lower()=='start':cur=[t]
  elif x[2].lower()=='peak':cur.append(t)
  elif x[2].lower()=='stop': assert len(cur)==2;evt.append(dict(start_s=cur[0],peak_s=cur[1],stop_s=t));cur=[]
  else:raise ValueError(line)
 assert not cur
 author=[r for r in evt if any(s<=r['peak_s']<e for s,e in epochs)]
 states=list(csv.DictReader(a.states.open()));nrem=np.array([[float(r['start_s']),float(r['end_s'])] for r in states if int(r['buz_state'])==3]);starts=nrem[:,0];ends=nrem[:,1]
 def isnrem(t):
  k=np.searchsorted(starts,t,side='right')-1;return bool(k>=0 and t<ends[k])
 # Enumerate candidates and resolve by smallest peak difference first; ties by indices.
 dp=np.array([x['peak_s'] for x in det]); candidates=[];tol=a.tolerance_ms/1000
 for i,x in enumerate(author):
  for j in range(np.searchsorted(dp,x['peak_s']-tol,'left'),np.searchsorted(dp,x['peak_s']+tol,'right')):candidates.append((abs(dp[j]-x['peak_s']),i,j))
 candidates.sort(); ai=set();di=set();pairs=[]
 for diff,i,j in candidates:
  if i not in ai and j not in di:ai.add(i);di.add(j);pairs.append((i,j))
 rows=[]
 for i,j in pairs:
  x,y=author[i],det[j];rows.append(dict(status='matched',author_id=i+1,detected_id=j+1,author_start_s=x['start_s'],author_peak_s=x['peak_s'],author_stop_s=x['stop_s'],detected_start_s=y['start_s'],detected_peak_s=y['peak_s'],detected_stop_s=y['stop_s'],peak_delta_ms=1000*(y['peak_s']-x['peak_s']),duration_delta_ms=1000*((y['stop_s']-y['start_s'])-(x['stop_s']-x['start_s'])),author_nrem=isnrem(x['peak_s']),detected_nrem=isnrem(y['peak_s'])))
 for i,x in enumerate(author):
  if i not in ai:rows.append(dict(status='author_only',author_id=i+1,author_start_s=x['start_s'],author_peak_s=x['peak_s'],author_stop_s=x['stop_s'],author_nrem=isnrem(x['peak_s'])))
 for j,y in enumerate(det):
  if j not in di:rows.append(dict(status='detected_only',detected_id=j+1,detected_start_s=y['start_s'],detected_peak_s=y['peak_s'],detected_stop_s=y['stop_s'],detected_nrem=isnrem(y['peak_s'])))
 fields=['status','author_id','detected_id','author_start_s','author_peak_s','author_stop_s','detected_start_s','detected_peak_s','detected_stop_s','peak_delta_ms','duration_delta_ms','author_nrem','detected_nrem']
 with (d/'event_comparison.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
 def stats(group):
  aa=sum(group(x['peak_s']) for x in author); dd=sum(group(x['peak_s']) for x in det); mm=sum(group(author[i]['peak_s']) and group(det[j]['peak_s']) for i,j in pairs)
  return {'author':aa,'detected':dd,'matched_both_in_scope':mm,'author_matched_fraction':mm/aa if aa else None,'detected_matched_fraction':mm/dd if dd else None}
 delta=np.array([1000*(det[j]['peak_s']-author[i]['peak_s']) for i,j in pairs]);dur=np.array([1000*((det[j]['stop_s']-det[j]['start_s'])-(author[i]['stop_s']-author[i]['start_s'])) for i,j in pairs]);
 summary={'matching':'one-to-one, global greedy ascending absolute peak difference; deterministic ties by index','tolerance_ms':a.tolerance_ms,'sleep':stats(lambda t:True),'nrem':stats(isnrem),'matched_peak_delta_ms_quantiles_5_50_95':np.percentile(delta,[5,50,95]).tolist(),'matched_duration_delta_ms_quantiles_5_50_95':np.percentile(dur,[5,50,95]).tolist(),'author_evt_sha256':hashlib.sha256(a.event_file.read_bytes()).hexdigest(),'states_sha256':hashlib.sha256(a.states.read_bytes()).hexdigest(),'nrem_note':'matching is performed over sleep, then both peaks required in NREM; automated NREM, not author SWS','limitations':['no author non-HPC noise channel','detector channel selection and normalization not known to match author','author events are reference, not ground truth']}
 (d/'comparison_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
