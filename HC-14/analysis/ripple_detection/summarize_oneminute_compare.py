#!/usr/bin/env python3
"""Compare baselines/functions with shared channel, masks, states and scope."""
import argparse,csv,hashlib,json,sys,subprocess,datetime
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'analysis/fig4c'))
from compare_clean_baseline import author_read,match

def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--run',type=Path,required=True);ap.add_argument('--data-root',type=Path,required=True);ap.add_argument('--states-root',type=Path,default=ROOT/'result/fig2c_resumed_20261118_101058/sessions');ap.add_argument('--fma-root',type=Path,required=True);a=ap.parse_args();results=[];verification=[];mapping=[];inputs={};cs=read(a.run/'candidates.csv');sessions=sorted(set(x['session'] for x in cs));assert sessions
 for s in sessions:
  root=a.run/s;conditions=['epoch','one_minute','one_minute_rank2','one_minute_rank3','fma_one_minute'];assert all((root/c).is_dir() for c in conditions);params=[json.loads((root/c/('parameters.json' if c.startswith('fma') else 'detector_parameters.json')).read_text()) for c in conditions];q=params[0];meta=json.loads((root/'epoch/run_metadata.json').read_text());ch=int(meta['channel0']);assert params[0]['selected_channel0']==params[1]['selected_channel0']==params[4]['channel0']==ch;assert params[0]['intervals']==params[1]['intervals'] and params[0]['jump_channel0']==params[1]['jump_channel0'];assert params[0]['reference_run']==params[1]['reference_run']==params[4]['reference_run'];assert params[1]['baseline_windows']==params[4]['baseline_windows'];assert params[0]['thresholds_sd']==params[1]['thresholds_sd']==params[4]['thresholds_sd']==[1,4];assert params[0]['passband_hz']==params[1]['passband_hz']==params[4]['passband_hz']==[100,200]
  masks=read(root/'epoch/artifact_intervals.csv');assert masks==read(root/'one_minute/artifact_intervals.csv');bad={ep:np.array([[float(x['start_s']),float(x['stop_s'])] for x in masks if int(x['epoch'])==ep]).reshape(-1,2) for ep in range(1,len(q['intervals'])+1)};win=np.array(params[1]['baseline_windows']);statefile=a.states_root/s/'states_1s.csv';states=read(statefile);starts=np.array([float(x['start_s']) for x in states]);ends=np.array([float(x['end_s']) for x in states]);codes=np.array([int(x['buz_state']) for x in states]);
  for pos,rank in [(1,1),(2,2),(3,3)]:
   assert params[pos]['selected_channel0']==ch and params[pos]['reference_run']==params[0]['reference_run'] and params[pos]['intervals']==params[0]['intervals'];assert params[pos]['thresholds_sd']==[1,4] and params[pos]['passband_hz']==[100,200];assert masks==read(root/conditions[pos]/'artifact_intervals.csv')
   rankwindows=np.array(params[pos]['baseline_windows']);chosen=sorted([x for x in cs if x['session']==s and int(x['selected_rank'])==rank],key=lambda x:int(x['epoch']));assert len(chosen)==len(rankwindows) and np.allclose(rankwindows,np.array([[float(x['start_s']),float(x['end_s'])] for x in chosen]))
   for ep,(l,r) in enumerate(rankwindows,1):
    assert abs(r-l-60)<1e-8 and q['intervals'][ep-1][0]<=l<r<=q['intervals'][ep-1][1];indices=(starts<r)&(ends>l);assert np.all(codes[indices]==3) and starts[indices][0]<=l and ends[indices][-1]>=r;assert not np.any((bad[ep][:,0]<r)&(bad[ep][:,1]>l))
  def stagetime(t):
   i=np.searchsorted(starts,t,side='right')-1;return int(codes[i]) if i>=0 and t<ends[i] else 0
  def eligible(r,ep,scope):
   if not(q['intervals'][ep-1][0]<=r['peak_s']<q['intervals'][ep-1][1]):return False
   if np.any((bad[ep][:,0]<r['stop_s'])&(bad[ep][:,1]>r['start_s'])):return False
   if scope!='recording_sleep' and stagetime(r['peak_s']) not in (3,5):return False
   if scope=='sleep_heldout' and any(float(x['start_s'])<=r['peak_s']<float(x['end_s']) for x in cs if x['session']==s and int(x['epoch'])==ep and int(x['selected_rank'])>0):return False
   return True
  stem=a.data_root/s[:5]/s/s;authorfile=Path(str(stem)+'.rip.evt');author=author_read(authorfile);xml=Path(str(stem)+'.xml');lfp=Path(str(stem)+'.lfp');stat=lfp.stat();source_inputs=[authorfile,statefile,xml,Path(str(stem)+'.cat.evt'),Path(meta['reference_run'])/'artifact_intervals.csv',Path(meta['reference_run'])/'detector_parameters.json'];qcfile=a.states_root/s/'qc.json';
  if qcfile.is_file():source_inputs.append(qcfile)
  inputs[s]={'sha256':{str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_inputs},'lfp':{'path':str(lfp.resolve()),'bytes':stat.st_size,'mtime_unix':stat.st_mtime,'sha256':'not calculated for large file'}}
  for cond in conditions:
   cpath=root/cond/'candidate_events.csv';epath=root/cond/'detected_events.csv';c=read(cpath);v=read(epath);keep=[x for x in c if x['artifact_overlap'].lower() in ('false','0')];assert [(x['epoch'],x['peak_s']) for x in keep]==[(x['epoch'],x['peak_s']) for x in v]
   detected=[{'start_s':float(x['start_s']),'peak_s':float(x['peak_s']),'stop_s':float(x['stop_s']),'epoch':int(x['epoch'])} for x in v];assert all(x['start_s']<=x['peak_s']<=x['stop_s'] for x in detected);assert all(not np.any((bad[x['epoch']][:,0]<x['stop_s'])&(bad[x['epoch']][:,1]>x['start_s'])) for x in detected)
   for scope in ('recording_sleep','sleep','sleep_heldout'):
    A=D=M=MX=0
    for ep in range(1,len(q['intervals'])+1):
     # Match within state for sleep scopes, ensuring no cross-stage matches.
     groups=[None] if scope=='recording_sleep' else [3,5]
     for statecode in groups:
      aa=[x for x in author if eligible(x,ep,scope) and (statecode is None or stagetime(x['peak_s'])==statecode)];dd=[x for x in detected if x['epoch']==ep and eligible(x,ep,scope) and (statecode is None or stagetime(x['peak_s'])==statecode)];ai,di,pairs=match(aa,dd);dp=np.array([x['peak_s'] for x in dd]);ii=[];jj=[]
      for i,x in enumerate(aa):
       lo=np.searchsorted(dp,x['peak_s']-.05,'left');hi=np.searchsorted(dp,x['peak_s']+.05,'right');ii.extend([i]*(hi-lo));jj.extend(range(lo,hi))
      graph=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(aa),len(dd)));mx=int(np.sum(maximum_bipartite_matching(graph,perm_type='column')>=0)) if aa and dd else 0;A+=len(aa);D+=len(dd);M+=len(pairs);MX+=mx
    results.append({'session':s,'channel0':ch,'condition':cond,'scope':scope,'author_eligible':A,'detected':D,'matched':M,'author_match_pct':100*M/A if A else None,'detected_match_pct':100*M/D if D else None,'maximum_cardinality':MX,'greedy_equals_maximum':M==MX})
   verification.append({'session':s,'condition':cond,'candidate_total':len(c),'detected_total':len(v),'excluded_by_mask':len(c)-len(v)})
  print(s,'compared',flush=True)
 with (a.run/'comparison.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(results[0]));w.writeheader();w.writerows(results)
 with (a.run/'verification.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(verification[0]));w.writeheader();w.writerows(verification)
 source=[Path(__file__),ROOT/'analysis/ripple_detection/ripple_detect_core.m',ROOT/'analysis/ripple_detection/select_nrem_baselines.py',ROOT/'analysis/ripple_detection/run_oneminute_compare.m',ROOT/'analysis/ripple_detection/run_fma_oneminute.m',ROOT/'analysis/ripple_detection/run_oneminute_sensitivity.m',ROOT/'analysis/ripple_detection/oneminute_reference.m',ROOT/'analysis/fig4c/compat/bz_FindRipples_cleanmask.m',ROOT/'analysis/fig4c/compare_clean_baseline.py',ROOT/'analysis/ripple_detection/audit_author_label.py',ROOT/'analysis/ripple_detection/report_oneminute.py',a.run/'candidates.csv',a.run/'parameters.json',Path(meta['selector_root'])/'bz_GetBestRippleChan.m',Path(meta['buzcode_root'])/'analysis/lfp_general/bz_Filter.m',a.fma_root/'Analyses/FindRipples.m'];manifest=a.run/'reference_manifest.csv';
 if manifest.is_file():source.append(manifest)
 meta={'created':datetime.datetime.now().astimezone().isoformat(),'git_head_before_commit':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'fma_revision':subprocess.check_output(['git','-C',str(a.fma_root),'rev-parse','HEAD'],text=True).strip(),'source_sha256':{str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in source},'input_hashes':inputs,'matching':'one-to-one greedy ascending distance <=50ms per epoch and per sleep state, maximum cardinality checked','scopes':{'recording_sleep':'sleep recording epochs including any Wake','sleep':'automatically scored REM+NREM within recording epochs','sleep_heldout':'sleep excluding all three preselected 60s intervals in each epoch for every condition; excludes by peak'},'caveats':['NREM and wake labels are automatic and not manually validated','1 minute is chosen automatically, not author-selected or manually approved','one window per epoch is adaptation not confirmed author approach','event label as channel0 is an unverified assumption','same old HPC mask applied to both author and detections and all conditions','same current thresholds/filter given to both implementations; authors actual parameters unknown','comparison to author event labels is not accuracy']};(a.run/'comparison_provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
if __name__=='__main__':main()
