#!/usr/bin/env python3
"""Validate one standardized ripple run and compare to the author's events."""
import argparse,csv,datetime,hashlib,json,subprocess,sys
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'analysis/fig4c'))
from compare_clean_baseline import author_read,convert,match,read

def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def flag(s):return str(s).lower() in ('true','1')
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--run',required=True,type=Path);ap.add_argument('--data-root',required=True,type=Path);ap.add_argument('--info-root',required=True,type=Path);a=ap.parse_args();out=a.run.resolve();assert not (out/'verification.json').exists(),'Refusing to overwrite verification';params=json.loads((out/'detector_parameters.json').read_text());run=json.loads((out/'run_metadata.json').read_text());session=params['session'];assert run['session']==session;stem=a.data_root/session[:5]/session/session;author=author_read(Path(str(stem)+'.rip.evt'));candidates=read(out/'candidate_events.csv');detected=read(out/'detected_events.csv');masks=read(out/'artifact_intervals.csv');noise=read(out/'noise_rejected_events.csv') if (out/'noise_rejected_events.csv').exists() else [];pairs_out=[];counts=[]
 good=[r for r in candidates if not flag(r['artifact_overlap'])];assert len(good)==len(detected)
 signature=lambda r:(int(r['epoch']),float(r['start_s']),float(r['peak_s']),float(r['stop_s']))
 assert [signature(r) for r in good]==[signature(r) for r in detected],'Final events differ from unmasked candidates'
 for ep,(start,end) in enumerate(params['intervals'],1):
  bad=np.array([[float(r['start_s']),float(r['stop_s'])] for r in masks if int(r['epoch'])==ep]).reshape(-1,2)
  def overlaps(r):return bool(np.any((r['start_s']<bad[:,1])&(r['stop_s']>bad[:,0])))
  cand=[r for r in candidates if int(r['epoch'])==ep];noi=[r for r in noise if int(r['epoch'])==ep];diag=params['diagnostics'][ep-1];assert len(cand)+len(noi)==diag['n_after_duration'],'Candidate partition mismatch'
  for row in cand+noi:
   assert flag(row['artifact_overlap'])==overlaps({k:float(row[k]) for k in ('start_s','stop_s')}),'Artifact overlap mismatch'
  allref=[r for r in author if start<=r['peak_s']<end];ref=[r for r in allref if not overlaps(r)];det=convert([r for r in detected if int(r['epoch'])==ep]);assert not any(overlaps(x) for x in det);ai,di,pairs=match(ref,det);dp=np.array([r['peak_s'] for r in det]);ii=[];jj=[]
  for i,r in enumerate(ref):
   for j in range(np.searchsorted(dp,r['peak_s']-.05),np.searchsorted(dp,r['peak_s']+.05,side='right')):ii.append(i);jj.append(j)
  graph=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(ref),len(det)));mx=int((maximum_bipartite_matching(graph,perm_type='column')>=0).sum()) if len(ref) and len(det) else 0
  counts.append({'epoch':ep,'sleep_seconds':end-start,'mask_seconds':diag['mask_seconds'],'author_total':len(allref),'author_excluded_by_mask':len(allref)-len(ref),'author_eligible':len(ref),'detected':len(det),'matched':len(pairs),'maximum_cardinality':mx})
  for i,j in pairs:pairs_out.append({'epoch':ep,'status':'matched','author_start_s':ref[i]['start_s'],'author_peak_s':ref[i]['peak_s'],'author_stop_s':ref[i]['stop_s'],'detected_start_s':det[j]['start_s'],'detected_peak_s':det[j]['peak_s'],'detected_stop_s':det[j]['stop_s'],'delta_ms':1000*(det[j]['peak_s']-ref[i]['peak_s'])})
  for i,x in enumerate(ref):
   if i not in ai:pairs_out.append({'epoch':ep,'status':'author_only','author_start_s':x['start_s'],'author_peak_s':x['peak_s'],'author_stop_s':x['stop_s']})
  for j,x in enumerate(det):
   if j not in di:pairs_out.append({'epoch':ep,'status':'detected_only','detected_start_s':x['start_s'],'detected_peak_s':x['peak_s'],'detected_stop_s':x['stop_s']})
 fields=['epoch','status','author_start_s','author_peak_s','author_stop_s','detected_start_s','detected_peak_s','detected_stop_s','delta_ms']
 with (out/'author_comparison.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(pairs_out)
 A=sum(c['author_eligible'] for c in counts);D=sum(c['detected'] for c in counts);M=sum(c['matched'] for c in counts)
 paths=[Path(str(stem)+'.rip.evt'),Path(str(stem)+'.cat.evt'),Path(str(stem)+'.xml'),ROOT/'analysis/ripple_detection/control_candidates.csv',ROOT/'analysis/ripple_detection/ripple_config.m',ROOT/'analysis/ripple_detection/run_session.m',ROOT/'analysis/ripple_detection/run_all.m',Path(__file__),ROOT/'analysis/ripple_detection/ripple_detect_core.m',ROOT/'analysis/fig4c/compat/bz_FindRipples_cleanmask.m',ROOT/'analysis/fig2c_batch/compat/FindInInterval.m',Path(run['selector_root'])/'bz_GetBestRippleChan.m',Path(run['buzcode_root'])/'analysis/lfp_general/bz_Filter.m',Path(run['buzcode_root'])/'externalPackages/FMAToolbox/General/InIntervals.m',ROOT/'analysis/fig4c/compare_clean_baseline.py',out/'detected_events.csv',out/'artifact_intervals.csv',out/'candidate_events.csv',out/'run.log']
 if session.startswith('Rat11'):
  paths += [Path(run['candidate_mapping_source']),ROOT/'analysis/ripple_detection/run_rat11.m']
 else:
  paths += [a.info_root/(session[:5]+'-Info')/'ShankChannels.mat']
 if run['noise_mode']=='candidate':
  paths += [out/'noise_rejected_events.csv']
  if session.startswith('Rat08'):paths += [a.info_root/'Rat08-Info/StructureMapping.ods',ROOT/'analysis/fig2c_batch/rat08_bla_shanks.csv']
  else:paths += [a.info_root/'Rat10-Info/Structures'/f'{x}.mat' for x in ('CeCM','BLA','Hpc')]+[a.info_root/'Rat10-Info/Rat10-SessionList']
 lfp=Path(str(stem)+'.lfp');meta={'timestamp':datetime.datetime.now().astimezone().isoformat(),'session':session,'noise_mode':run['noise_mode'],'checks':{'candidate_partition':True,'artifact_flags':True,'detected_no_overlap':True,'greedy_equals_maximum_cardinality':all(c['matched']==c['maximum_cardinality'] for c in counts)},'epochs':counts,'author_eligible':A,'detected':D,'matched':M,'author_match_pct':100*M/A if A else None,'detected_match_pct':100*M/D if D else None,'matching':'one-to-one ascending peak difference <=50ms, within same sleep subepoch; same artifact exclusions','git_head':subprocess.run(['git','rev-parse','HEAD'],cwd=ROOT,capture_output=True,text=True).stdout.strip(),'input_and_code_sha256':{str(p.resolve()):sha(p) for p in paths},'lfp':{'path':str(lfp.resolve()),'bytes':lfp.stat().st_size,'mtime_unix':lfp.stat().st_mtime,'sha256':'not calculated for large file'},'caveats':['sleep epoch not author SWS','mask and noise thresholds are exploratory','noise off by default; candidate mode is non-HPC/non-BLA but putative anatomy','author labels are comparison reference not ground truth','adjacent sleep subepochs individually normalized']};(out/'verification.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps({k:meta[k] for k in ('session','noise_mode','author_eligible','detected','matched','author_match_pct','detected_match_pct','checks')},indent=2))
if __name__=='__main__':main()
