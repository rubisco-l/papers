#!/usr/bin/env python3
"""Compare baseline and non-BLA controls in five sessions plus prior pilot."""
import argparse,csv,datetime,hashlib,json,subprocess
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from compare_clean_baseline import author_read,convert,match,read

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def eventkey(r):return int(r['epoch']),round(float(r['peak_s'])*1250)
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',required=True,type=Path);p.add_argument('--data-root',required=True,type=Path);p.add_argument('--prior22',required=True,type=Path);p.add_argument('--fallback-run',type=Path);a=p.parse_args();manifest=read(a.run/'control_manifest.csv');summaries=[];sources={};incomplete=[]
 for row in manifest:
  name=row['session'];d=a.run/name;ref=Path(row['reference_dir']);meta=json.loads((ref/'detector_parameters.json').read_text());authorfile=a.data_root/name[:5]/name/(name+'.rip.evt');
  if not (d/'detector_parameters.json').exists() and a.fallback_run and (a.fallback_run/name/'detector_parameters.json').exists():d=a.fallback_run/name
  if not (d/'detector_parameters.json').exists():incomplete.append(name);continue
  author=author_read(authorfile);mask=read(ref/'artifact_intervals.csv');base=read(ref/'detected_events.csv');retained=read(d/'control_events.csv');rejected=read(d/'control_rejected.csv');keys={eventkey(x) for x in base};rk={eventkey(x) for x in retained};xk={eventkey(x) for x in rejected};assert len(keys)==len(base) and len(rk)==len(retained) and len(xk)==len(rejected) and not rk&xk and rk|xk==keys
  details=[];stats={};base_matched=set();
  for label,events in (('none',base),('control',retained)):
   A=D=M=excluded=maximum=0
   for ep,(start,end) in enumerate(meta['intervals'],1):
    bad=np.array([[float(m['start_s']),float(m['stop_s'])] for m in mask if int(m['epoch'])==ep]).reshape(-1,2)
    def overlap(x):return bool(np.any((x['start_s']<bad[:,1])&(x['stop_s']>bad[:,0])))
    af=[x for x in author if start<=x['peak_s']<end];refevents=[x for x in af if not overlap(x)];det=convert([x for x in events if int(x['epoch'])==ep]);assert not any(overlap(x) for x in det);ai,di,pairs=match(refevents,det);dp=np.array([x['peak_s'] for x in det]);ii=[];jj=[]
    for i,x in enumerate(refevents):
     for j in range(np.searchsorted(dp,x['peak_s']-.05),np.searchsorted(dp,x['peak_s']+.05,side='right')):ii.append(i);jj.append(j)
    g=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(refevents),len(det)));mx=int((maximum_bipartite_matching(g,perm_type='column')>=0).sum()) if len(refevents) and len(det) else 0;assert mx==len(pairs),'greedy did not achieve maximum cardinality';A+=len(refevents);D+=len(det);M+=len(pairs);maximum+=mx;excluded+=len(af)-len(refevents)
    for i,j in pairs:
     details.append(dict(condition=label,epoch=ep,status='matched',author_peak_s=refevents[i]['peak_s'],detected_peak_s=det[j]['peak_s']))
     if label=='none':base_matched.add((ep,round(det[j]['peak_s']*1250)))
    for i,x in enumerate(refevents):
     if i not in ai:details.append(dict(condition=label,epoch=ep,status='author_only',author_peak_s=x['peak_s'],detected_peak_s=''))
    for j,x in enumerate(det):
     if j not in di:details.append(dict(condition=label,epoch=ep,status='detected_only',author_peak_s='',detected_peak_s=x['peak_s']))
   stats[label]=dict(author_eligible=A,author_excluded=excluded,detected=D,matched=M,author_only=A-M,detected_only=D-M,author_match_pct=100*M/A,detected_match_pct=100*M/D)
  assert stats['none']['author_eligible']==stats['control']['author_eligible'];rmatch=len(xk&base_matched);record={'session':name,'control_shank':row['control_shank'],'control_channel0':row['control_channel0'],'putative_structure':row['putative_structure'],'author_eligible':stats['none']['author_eligible'],'baseline_detected':stats['none']['detected'],'baseline_matched':stats['none']['matched'],'baseline_detected_only':stats['none']['detected_only'],'baseline_author_match_pct':stats['none']['author_match_pct'],'baseline_detected_match_pct':stats['none']['detected_match_pct'],'control_detected':stats['control']['detected'],'control_matched':stats['control']['matched'],'control_detected_only':stats['control']['detected_only'],'control_author_match_pct':stats['control']['author_match_pct'],'control_detected_match_pct':stats['control']['detected_match_pct'],'rejected_total':len(xk),'rejected_prior_matched':rmatch,'rejected_prior_unmatched':len(xk)-rmatch,'source':'new batch'};summaries.append(record)
  with (d/'event_comparison.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=details[0]);w.writeheader();w.writerows(details)
  (d/'comparison_summary.json').write_text(json.dumps({'without_control':stats['none'],'with_control':stats['control'],'rejection_prior_match':{'matched':rmatch,'unmatched':len(xk)-rmatch},'matching':'each condition rematched independently, 50ms, maximum cardinality checked'},indent=2)+'\n')
  for path in (authorfile,ref/'artifact_intervals.csv',ref/'detector_parameters.json',ref/'detected_events.csv',d/'detector_parameters.json',d/'control_events.csv',d/'control_rejected.csv'):sources[str(path.resolve())]=sha(path)
 # Include previously completed Rat10 session 3 channel 33 without rerunning.
 prior=read(a.prior22/'condition_summary.csv');none=next(r for r in prior if r['control']=='none');c=next(r for r in prior if r['control']=='33');z=json.loads((a.prior22/'comparison_provenance.json').read_text())['removed_by_precontrol_match_status']['33'];summaries.append(dict(session='Rat10-20140622',control_shank='1',control_channel0='33',putative_structure='CeCM',author_eligible=int(none['author_eligible']),baseline_detected=int(none['detected']),baseline_matched=int(none['matched']),baseline_detected_only=int(none['detected_only']),baseline_author_match_pct=float(none['author_match_pct']),baseline_detected_match_pct=float(none['detected_match_pct']),control_detected=int(c['detected']),control_matched=int(c['matched']),control_detected_only=int(c['detected_only']),control_author_match_pct=float(c['author_match_pct']),control_detected_match_pct=float(c['detected_match_pct']),rejected_total=z['total'],rejected_prior_matched=z['previously_author_matched'],rejected_prior_unmatched=z['previously_author_unmatched'],source='previous pilot'));sources[str((a.prior22/'condition_summary.csv').resolve())]=sha(a.prior22/'condition_summary.csv');sources[str((a.prior22/'comparison_provenance.json').resolve())]=sha(a.prior22/'comparison_provenance.json')
 with (a.run/'session_summary.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=summaries[0]);w.writeheader();w.writerows(summaries)
 scripts=[Path(__file__),Path(__file__).with_name('build_nonbla_manifest.py'),Path(__file__).with_name('test_nonbla_noise_batch.m'),Path(__file__).with_name('compare_clean_baseline.py'),Path(__file__).parent/'compat/bz_FindRipples_cleanmask.m'];info={'timestamp':datetime.datetime.now().astimezone().isoformat(),'git_head_before_run':subprocess.run(['git','rev-parse','HEAD'],cwd=Path(__file__).resolve().parents[2],capture_output=True,text=True).stdout.strip(),'input_sha256':sources,'script_sha256':{str(p.resolve()):sha(p) for p in scripts},'mapping_provenance':str((a.run/'mapping_provenance.json').resolve()),'fallback_run':str(a.fallback_run.resolve()) if a.fallback_run else None,'noise':'Buzcode non-HPC noise control, full-epoch control mean and HPC baseline SD','matching':'separately per condition, same masks, 50ms, checked maximum cardinality per epoch','incomplete':incomplete,'caveats':['putative control anatomy; rat08 DEn and rat10 CeCM may show neural activity','noise rejection never proves artifact','authors annotation not ground truth','fixed threshold 4 applied with HPC SD, not independently normalized control']};(a.run/'comparison_provenance.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps({'sessions':summaries,'incomplete':incomplete},indent=2))
if __name__=='__main__':main()
