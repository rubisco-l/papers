#!/usr/bin/env python3
"""Decompose unmatched ripple events using overlap and 50 ms proximity."""
import argparse,csv,datetime,hashlib,json,subprocess
from collections import Counter
from pathlib import Path
import numpy as np
from compare_clean_baseline import author_read,convert,match,read

def hashfile(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--data-root',required=True,type=Path);ap.add_argument('--batch',required=True,type=Path);ap.add_argument('--pilot',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);a=ap.parse_args();out=a.output;out.mkdir(parents=True,exist_ok=False);runs=[a.pilot]+sorted(a.batch.glob('Rat*-20*'));events=[];sessions=[];hashes={}
 for run in runs:
  p=run/'detector_parameters.json';meta=json.loads(p.read_text());name=meta['session'];authorfile=a.data_root/name[:5]/name/(name+'.rip.evt');af=author_read(authorfile);df=convert(read(run/'detected_events.csv'));mask=read(run/'artifact_intervals.csv');sessionrows=[];summatches=0;refcnt=0;detcnt=0
  for ep,(start,end) in enumerate(meta['intervals'],1):
   bad=np.array([[float(x['start_s']),float(x['stop_s'])] for x in mask if int(x['epoch'])==ep]).reshape(-1,2)
   def ok(x):return start<=x['peak_s']<end and not np.any((x['start_s']<bad[:,1])&(x['stop_s']>bad[:,0]))
   ref=[x for x in af if ok(x)];det=[x for x in df if ok(x)];ai,di,pairs=match(ref,det);amap={i:j for i,j in pairs};dmap={j:i for i,j in pairs};summatches+=len(pairs);refcnt+=len(ref);detcnt+=len(det)
   def classify_side(side,src,other,used_src,used_other,other_map):
    op=np.array([r['peak_s'] for r in other]);os=np.array([r['start_s'] for r in other]);oe=np.array([r['stop_s'] for r in other]);
    for i,x in enumerate(src):
     if i in used_src:continue
     overlap=np.flatnonzero((os<x['stop_s'])&(oe>x['start_s']));paired=[int(j) for j in overlap if j in used_other]
     near=list(range(np.searchsorted(op,x['peak_s']-.05,'left'),np.searchsorted(op,x['peak_s']+.05,'right')))
     if paired:label='candidate_merge' if side=='author_only' else 'candidate_split'; choices=paired
     elif len(overlap):label='overlap_without_paired_counterpart';choices=overlap.tolist()
     elif near:label='near_peak_without_overlap';choices=near
     else:label='no_overlap_or_peak_within_50ms';choices=[]
     chosen=min(choices,key=lambda j:abs(op[j]-x['peak_s'])) if choices else None
     j=int(np.argmin(np.abs(op-x['peak_s']))) if len(op) else None
     r={'session':name,'epoch':ep,'side':side,'classification':label,'start_s':x['start_s'],'peak_s':x['peak_s'],'stop_s':x['stop_s'],'opposite_overlap_count':len(overlap),'opposite_peaks_within_50ms':len(near),'nearest_opposite_peak_s':float(op[j]) if j is not None else '', 'nearest_peak_difference_ms':float(1000*(op[j]-x['peak_s'])) if j is not None else '', 'selected_counterpart_peak_s':float(op[chosen]) if chosen is not None else '', 'selected_counterpart_is_matched':bool(chosen in used_other) if chosen is not None else '', 'counterpart_assigned_to_other_peak_s':float(src[other_map[chosen]]['peak_s']) if chosen is not None and chosen in other_map else ''};sessionrows.append(r)
   classify_side('author_only',ref,det,ai,di,dmap);classify_side('detected_only',det,ref,di,ai,amap)
  for source in (p,authorfile,run/'detected_events.csv',run/'artifact_intervals.csv'):hashes[str(source.resolve())]=hashfile(source)
  count=Counter((r['side'],r['classification']) for r in sessionrows);sessions.append({'session':name,'author_eligible':refcnt,'detected_eligible':detcnt,'matched':summatches,'author_only':refcnt-summatches,'detected_only':detcnt-summatches,**{f'{side}__{kind}':count[(side,kind)] for side in ('author_only','detected_only') for kind in ('candidate_merge','candidate_split','overlap_without_paired_counterpart','near_peak_without_overlap','no_overlap_or_peak_within_50ms')}});assert len(sessionrows)==refcnt+detcnt-2*summatches;events.extend(sessionrows)
 for name,rows in (('unmatched_event_reasons.csv',events),('session_summary.csv',sessions)):
  with (out/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 total=Counter((r['side'],r['classification']) for r in events);summary={'sessions':len(sessions),'unmatched_by_side':dict(Counter(r['side'] for r in events)),'categories':{side:{kind:total[(side,kind)] for kind in ('candidate_merge','candidate_split','overlap_without_paired_counterpart','near_peak_without_overlap','no_overlap_or_peak_within_50ms')} for side in ('author_only','detected_only')},'definition_priority':['overlap with opposite event already matched to different event -> candidate merge/split','other overlapping opposite event -> overlap without paired counterpart','no overlap but opposite peak within 50 ms -> peak competition','no overlap and no opposite peak within 50 ms -> no corresponding event by this rule'],'scope':'eligible events in same sleep sub-epoch; event intervals overlapping artifact masks excluded on both sides','caveats':['candidate overlap is evidence of possible merging/splitting, not confirmed physiological mechanisms','no counterpart within rule is not proof a ripple is real or false','time window and artifact masks matter','counts are unmatched event counts; not independent merge/split episodes'],'inputs_sha256':hashes,'git_head':subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True).stdout.strip(),'timestamp':datetime.datetime.now().astimezone().isoformat()};(out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps({k:summary[k] for k in ('sessions','unmatched_by_side','categories')},indent=2))
if __name__=='__main__':main()
