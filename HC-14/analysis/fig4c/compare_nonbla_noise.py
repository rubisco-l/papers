#!/usr/bin/env python3
"""Compare non-BLA noise-control exclusion to fixed baseline and author events."""
import argparse,csv,json,datetime,hashlib,subprocess
from pathlib import Path
import numpy as np
from compare_clean_baseline import read,convert,author_read,match

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def key(r):return (int(r['epoch']),round(float(r['peak_s'])*1250))
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',required=True,type=Path);p.add_argument('--reference',required=True,type=Path);p.add_argument('--author',required=True,type=Path);p.add_argument('--info-root',required=True,type=Path);a=p.parse_args();meta=json.loads((a.reference/'detector_parameters.json').read_text());base=read(a.reference/'detected_events.csv');mask=read(a.reference/'artifact_intervals.csv');author=author_read(a.author);baseidx={key(r):r for r in base};assert len(baseidx)==len(base);conditions={'none':base};results=[];details=[]
 for ch in (33,41):
  retained=read(a.run/f'noise{ch}_events.csv');rejected=read(a.run/f'noise{ch}_rejected.csv');rkeys={key(x) for x in retained};xkeys={key(x) for x in rejected};assert not (rkeys&xkeys) and rkeys|xkeys==set(baseidx),'Control rerun differs from original candidate set';conditions[str(ch)]=retained
 for label,raw in conditions.items():
  cnt={'author':0,'detected':0,'matched':0,'excluded_author':0};
  for ep,(start,end) in enumerate(meta['intervals'],1):
   bad=np.array([[float(x['start_s']),float(x['stop_s'])] for x in mask if int(x['epoch'])==ep]).reshape(-1,2)
   def overlap(x):return bool(np.any((x['start_s']<bad[:,1])&(x['stop_s']>bad[:,0])))
   ar=[x for x in author if start<=x['peak_s']<end];arok=[x for x in ar if not overlap(x)];det=convert([x for x in raw if int(x['epoch'])==ep]);assert not any(overlap(x) for x in det);ai,di,pairs=match(arok,det);cnt['author']+=len(arok);cnt['detected']+=len(det);cnt['matched']+=len(pairs);cnt['excluded_author']+=len(ar)-len(arok)
   for i,j in pairs:details.append(dict(condition=label,epoch=ep,status='matched',author_peak_s=arok[i]['peak_s'],detected_peak_s=det[j]['peak_s']))
   for i,x in enumerate(arok):
    if i not in ai:details.append(dict(condition=label,epoch=ep,status='author_only',author_peak_s=x['peak_s'],detected_peak_s=''))
   for j,x in enumerate(det):
    if j not in di:details.append(dict(condition=label,epoch=ep,status='detected_only',author_peak_s='',detected_peak_s=x['peak_s']))
  A,D,M=cnt['author'],cnt['detected'],cnt['matched'];results.append(dict(control=label,author_eligible=A,author_excluded=cnt['excluded_author'],detected=D,matched=M,author_only=A-M,detected_only=D-M,author_match_pct=100*M/A,detected_match_pct=100*M/D))
 # Fixed pre-control matching establishes what kind of event was removed.
 origrows=[r for r in details if r['condition']=='none' and r['detected_peak_s']];matched={(int(r['epoch']),round(float(r['detected_peak_s'])*1250)) for r in origrows if r['status']=='matched'};removed={}
 for ch in (33,41):
  ids={key(x) for x in read(a.run/f'noise{ch}_rejected.csv')};removed[str(ch)]={'total':len(ids),'previously_author_matched':len(ids&matched),'previously_author_unmatched':len(ids-matched)}
 with (a.run/'condition_summary.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=results[0]);w.writeheader();w.writerows(results)
 with (a.run/'event_comparison.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=details[0]);w.writeheader();w.writerows(details)
 candidates=[a.author,a.reference/'artifact_intervals.csv',a.reference/'detector_parameters.json',a.reference/'detected_events.csv',a.info_root/'Rat10-Info/Structures/CeCM.mat',a.info_root/'Rat10-Info/Structures/BLA.mat',a.info_root/'Rat10-Info/Structures/Hpc.mat',a.info_root/'Rat10-Info/ShankChannels.mat',a.info_root/'Rat10-Info/Rat10-SessionList',a.run/'detector_parameters.json',Path(__file__),Path(__file__).with_name('test_nonbla_noise.m'),Path(__file__).parent/'compat/bz_FindRipples_cleanmask.m'];provenance={'timestamp':datetime.datetime.now().astimezone().isoformat(),'source_sha256':{str(p.resolve()):sha(p) for p in candidates},'git_head_before_run':subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True).stdout.strip(),'removed_by_precontrol_match_status':removed,'matching':'per epoch, greedy one-to-one peak distance <=50ms; recomputed for each condition','caveats':['CeCM control is not BLA but is amygdala; genuine neural high-frequency activity may be removed','local Buzcode uses full-epoch noise-power mean and hippocampal clean-baseline SD for noise threshold','author detections are reference not ground truth','noise has not been used to recompute baseline; artifact mask same as no-control']};(a.run/'comparison_provenance.json').write_text(json.dumps(provenance,indent=2)+'\n');print(json.dumps({'conditions':results,'removed_by_precontrol_match_status':removed},indent=2))
if __name__=='__main__':main()
