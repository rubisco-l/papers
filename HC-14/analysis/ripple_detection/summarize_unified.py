#!/usr/bin/env python3
"""Validate and summarize unified HPC/BLA detections and author comparisons."""
import argparse,csv,datetime,hashlib,json,subprocess,sys
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'analysis/fig4c'))
from compare_clean_baseline import author_read,match

def rows(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def write(p,data):
 if not data:return
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(data[0]));w.writeheader();w.writerows(data)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def boolean(v):return v.lower() in ('true','1')
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--info-root',type=Path,required=True);p.add_argument('--selector-root',type=Path,required=True);p.add_argument('--states',type=Path,default=ROOT/'result/fig2c_resumed_20261118_101058/sessions');p.add_argument('--old-bla',type=Path,default=ROOT/'result/bla_sleep_100_300_20261119_01');p.add_argument('--old-hpc',type=Path,default=ROOT/'result/fig4c_clean_baseline_five_sessions_20261118_02');p.add_argument('--old-first',type=Path,default=ROOT/'result/ripple_detection/Rat08-20130708_off_20261119_084052_527');a=p.parse_args();sessions=sorted(d for d in a.run.glob('Rat*') if d.is_dir());assert len(sessions)==6
 bystage={(b,k):[] for b in ('epoch','sleep') for k in ('sleep','rem','nrem')};selection=[];authorstats=[];reference=[];provenance={};compare=[]
 for d in sessions:
  s=d.name;stpath=a.states/s/'states_1s.csv';st=rows(stpath);starts=np.array([float(x['start_s']) for x in st]);ends=np.array([float(x['end_s']) for x in st]);state=np.array([int(x['buz_state']) for x in st]);assert np.all(starts[1:]>=ends[:-1]-1e-8)
  reg={};inputfiles=[stpath];
  for region in ['HPC','BLA']:
   qpath=d/(region+'_parameters.json');q=json.loads(qpath.read_text());epochs=np.array(q['intervals']);assert q['region']==region and q['session']==s and q['selection_band_hz']==[140,180] and q['passband_hz']==({'HPC':[100,200],'BLA':[100,300]}[region]);channels=rows(d/(region+'_channel_selection.csv'));rank=sorted(channels,key=lambda x:-float(x['rms_mean_median_score']));assert int(rank[0]['channel0'])==q['channel0'] and int(rank[1]['channel0'])==q['runner_channel0'];assert sum(boolean(x['selected']) for x in channels)==1 and sum(boolean(x['runner_up']) for x in channels)==1
   sel=rank[0];masks=rows(d/(region+'_artifact_intervals.csv'));bad=np.array([[float(x['start_s']),float(x['stop_s'])] for x in masks]).reshape(-1,2);assert not len(bad) or np.all(bad[1:,0]>=bad[:-1,1]);
   def overlap(start,stop):
    if not len(bad):return np.zeros(len(start),dtype=bool)
    ix=np.searchsorted(bad[:,1],start,side='right');v=ix<len(bad);safe=np.minimum(ix,len(bad)-1);return v&(bad[safe,0]<stop)
   selection.append({'session':s,'region':region,'selected_channel0':q['channel0'],'selected_shank':q['channel_shank'],'runner_channel0':q['runner_channel0'],'runner_shank':q['runner_shank'],'same_shank':q['same_shank_mask_pair'],'candidates':len(channels),'selected_score':sel['rms_mean_median_score'],'selected_raw_rms_adc':sel['raw_centered_rms_adc'],'selected_max_abs_adc':sel['raw_max_abs_adc'],'selected_rail_fraction':sel['digital_rail_fraction'],'selected_jumps_120s':sel['jump_gt_1000_count'],'mask_seconds':sum(b-a for a,b in bad),'baseline_scoring':'140-180Hz mean/median short-window RMS; first sleep middle 120s'})
   exposure=np.zeros(len(starts));
   for left,right in epochs:exposure+=np.maximum(0,np.minimum(ends,right)-np.maximum(starts,left))
   assert np.all(exposure<=ends-starts+1e-7);reg[region]={'q':q,'bad':bad,'exposure':exposure,'events':{},'counts':{}}
   for baseline in ['epoch','sleep']:
    eventfile=d/(region+'_'+baseline+'_events.csv');candidatefile=d/(region+'_'+baseline+'_candidates.csv');events=rows(eventfile);candidates=rows(candidatefile);kept=[x for x in candidates if not boolean(x['artifact_overlap'])];keys=lambda z:[(x['epoch'],x['start_s'],x['peak_s'],x['stop_s']) for x in z];assert keys(kept)==keys(events)
    for arr in (events,candidates):
     a0=np.array([float(x['start_s']) for x in arr]);peaks=np.array([float(x['peak_s']) for x in arr]);b0=np.array([float(x['stop_s']) for x in arr]);assert np.all(a0<=peaks) and np.all(peaks<=b0);flags=overlap(a0,b0);assert all(boolean(x['artifact_overlap'])==bool(v) for x,v in zip(arr,flags)) if arr is candidates else not flags.any()
    peaks=np.array([float(x['peak_s']) for x in events]);ix=np.searchsorted(starts,peaks,side='right')-1;safe=np.maximum(ix,0);valid=(ix>=0)&(peaks<ends[safe]);within=np.zeros(len(peaks),dtype=bool)
    for left,right in epochs:within|=(peaks>=left)&(peaks<right)
    assert within.all();valid &= within
    counts={code:int(np.sum(valid&(state[safe]==code))) for code in (1,3,5)};counts[0]=int(np.sum(~valid|~np.isin(state[safe],[1,3,5])));reg[region]['events'][baseline]=events;reg[region]['counts'][baseline]=counts;inputfiles += [eventfile,candidatefile]
   inputfiles += [qpath,d/(region+'_artifact_intervals.csv'),d/(region+'_channel_selection.csv')]
  assert np.array_equal(reg['HPC']['q']['intervals'],reg['BLA']['q']['intervals'])
  for mode in ('epoch','sleep'):
   for stage,codes in [('sleep',(3,5)),('rem',(5,)),('nrem',(3,))]:
    duration=float(reg['HPC']['exposure'][np.isin(state,codes)].sum());assert duration>0;assert np.allclose(reg['HPC']['exposure'],reg['BLA']['exposure']);hc=sum(reg['HPC']['counts'][mode][x] for x in codes);bc=sum(reg['BLA']['counts'][mode][x] for x in codes);bystage[mode,stage].append({'session':s,'duration_hours':duration/3600,'hpc_channel0':reg['HPC']['q']['channel0'],'hpc_events':hc,'hpc_events_per_hour':hc*3600/duration,'bla_channel0':reg['BLA']['q']['channel0'],'bla_events':bc,'bla_events_per_hour':bc*3600/duration})
   for region in ['HPC','BLA']:
    counts=reg[region]['counts'][mode];assert sum(counts.values())==len(reg[region]['events'][mode])
  # Mask authors identically to the new HPC events; author marks are references.
  stem=a.data_root/s[:5]/s/s;apath=Path(str(stem)+'.rip.evt');author=author_read(apath);inputfiles.append(apath);bad=reg['HPC']['bad'];epochs=reg['HPC']['q']['intervals']
  def overlapone(x):return any(x['start_s']<r and x['stop_s']>l for l,r in bad)
  for mode in ['epoch','sleep']:
   totalA=totalD=totalM=maxM=0
   for ep,(left,right) in enumerate(epochs,1):
    ref=[x for x in author if left<=x['peak_s']<right and not overlapone(x)];det=[{k:float(x[k]) for k in ('start_s','peak_s','stop_s')} for x in reg['HPC']['events'][mode] if int(x['epoch'])==ep];ai,di,pairs=match(ref,det);dp=np.array([x['peak_s'] for x in det]);ii=[];jj=[]
    for i,x in enumerate(ref):
     t=x['peak_s'];lo=np.searchsorted(dp,t-.05,'left');hi=np.searchsorted(dp,t+.05,'right');ii.extend([i]*(hi-lo));jj.extend(range(lo,hi))
    graph=csr_matrix((np.ones(len(ii)),(ii,jj)),shape=(len(ref),len(det)));mx=int(np.sum(maximum_bipartite_matching(graph,perm_type='column')>=0)) if len(ref) and len(det) else 0;totalA+=len(ref);totalD+=len(det);totalM+=len(pairs);maxM+=mx
   authorstats.append({'session':s,'baseline':mode,'author_eligible':totalA,'detected':totalD,'matched_greedy_50ms':totalM,'maximum_cardinality_50ms':maxM,'author_match_pct':100*totalM/totalA if totalA else '', 'detected_match_pct':100*totalM/totalD if totalD else ''})
  old_hpc=a.old_first if s=='Rat08-20130708' else a.old_hpc/s;old_paths={'HPC':old_hpc/'detected_events.csv','BLA':a.old_bla/s/'bla_events.csv'}
  for region in ['HPC','BLA']:
   oldq=json.loads(((old_hpc/'detector_parameters.json') if region=='HPC' else (a.old_bla/s/'parameters.json')).read_text());oldch=oldq['selected_channel0'] if region=='HPC' else oldq['bla_channel0'];old_events=rows(old_paths[region]);inputfiles.append(old_paths[region]);new=reg[region]['counts']['epoch'];oldpeaks=np.array([float(x['peak_s']) for x in old_events]);ix=np.searchsorted(starts,oldpeaks,side='right')-1;safe=np.maximum(ix,0);valid=(ix>=0)&(oldpeaks<ends[safe]);codes=[3,5];oldn=int(np.sum(valid&np.isin(state[safe],codes)));newn=sum(new[c] for c in codes);compare.append({'session':s,'region':region,'old_channel0':oldch,'new_channel0':reg[region]['q']['channel0'],'old_sleep_count':oldn,'new_sleep_count':newn,'note':'same band and epoch-baseline policy; independently selected channels and region masks differ'})
  mapping=[ROOT/'analysis/fig2c_batch/rat08_bla_shanks.csv'] if s.startswith('Rat08') else [a.info_root/'Rat10-Info/Structures/Hpc.mat',a.info_root/'Rat10-Info/Structures/BLA.mat',a.info_root/'Rat10-Info/Rat10-SessionList'];inputfiles += mapping;metadata={'lfp':str(Path(str(stem)+'.lfp').resolve()),'lfp_size':Path(str(stem)+'.lfp').stat().st_size,'lfp_mtime':Path(str(stem)+'.lfp').stat().st_mtime,'inputs_sha256':{str(x.resolve()):sha(x) for x in inputfiles+[Path(str(stem)+'.xml'),Path(str(stem)+'.cat.evt')]},'caution':'LFP not hashed due to size'};provenance[s]=metadata;print(s,'verified',flush=True)
 for (mode,stage),data in bystage.items():write(a.run/(mode+'_'+stage+'_summary.csv'),data)
 write(a.run/'channel_selection_summary.csv',selection);write(a.run/'author_hpc_comparison.csv',authorstats);write(a.run/'previous_run_comparison.csv',compare)
 code=[ROOT/'analysis/ripple_detection/unified_config.m',ROOT/'analysis/ripple_detection/run_unified.m',Path(__file__),ROOT/'analysis/fig4c/compat/bz_FindRipples_cleanmask.m',a.selector_root/'bz_GetBestRippleChan.m'];cfg={'created':datetime.datetime.now().astimezone().isoformat(),'git_head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'code_sha256':{str(x):sha(x) for x in code},'sessions':provenance,'limitations':['automatic sleep scoring not manually validated','BLA events not confirmed ripples','authors are comparison reference','masks derived independently; ADC rule exploratory','best-scoring contacts may be noisy, same-shank contacts not independent','sleep epoch may include wake','denominator includes masked time']};(a.run/'provenance.json').write_text(json.dumps(cfg,indent=2)+'\n')
 print('Summary and independent checks completed')
if __name__=='__main__':main()
