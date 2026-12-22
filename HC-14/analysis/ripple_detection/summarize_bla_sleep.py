#!/usr/bin/env python3
"""Aggregate detected HPC and exploratory BLA events by automatic sleep stage.

Use exact intersections of sleep recording epochs and [start,end) 1-s state bins;
assign events by peak time. Rates use full state duration, including the small
HPC-artifact-masked portions. Inputs and output paths are explicit CLI options.
"""
import argparse, csv, datetime, hashlib, json, subprocess
from pathlib import Path
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
SESSIONS=['Rat08-20130708','Rat08-20130709','Rat08-20130710','Rat10-20140619','Rat10-20140620','Rat10-20140622']
def rows(path):
    with path.open(newline='') as f: return list(csv.DictReader(f))
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--run',required=True,type=Path);ap.add_argument('--data-root',required=True,type=Path);ap.add_argument('--info-root',required=True,type=Path);ap.add_argument('--states',type=Path,default=ROOT/'result/fig2c_resumed_20261118_101058/sessions');ap.add_argument('--hpc-batch',type=Path,default=ROOT/'result/fig4c_clean_baseline_five_sessions_20261118_02');ap.add_argument('--hpc-first',type=Path,default=ROOT/'result/ripple_detection/Rat08-20130708_off_20261119_084052_527');a=ap.parse_args()
    output={k:[] for k in ('sleep','rem','nrem')};provenance={};details=[]
    for i,s in enumerate(SESSIONS):
        hp=a.hpc_first if i==0 else a.hpc_batch/s; bp=a.run/s; st=a.states/s/'states_1s.csv'; files=[st,hp/'detected_events.csv',hp/'artifact_intervals.csv',hp/'detector_parameters.json',bp/'bla_events.csv',bp/'parameters.json'];assert all(p.is_file() for p in files),s
        pars=json.loads(files[3].read_text());epochs=np.array(pars['intervals']);state=rows(st);starts=np.array([float(r['start_s']) for r in state]);ends=np.array([float(r['end_s']) for r in state]);labels=np.array([int(r['buz_state']) for r in state]);assert np.all(ends>starts) and np.all(starts[1:]>=ends[:-1]-1e-8)
        overlap=np.zeros(len(starts));
        for left,right in epochs: overlap+=np.maximum(0,np.minimum(ends,right)-np.maximum(starts,left))
        assert np.all(overlap<=ends-starts+1e-7)
        classified={}
        for region,path in [('hpc',files[1]),('bla',files[4])]:
            event=rows(path);p=np.array([float(r['peak_s']) for r in event]);idx=np.searchsorted(starts,p,side='right')-1;valid=(idx>=0);safe=np.maximum(idx,0);valid &= p<ends[safe];inepoch=np.zeros(len(p),dtype=bool)
            for left,right in epochs: inepoch|=(p>=left)&(p<right)
            assert inepoch.all();valid &= inepoch
            classified[region]={code:int(np.sum(valid & (labels[safe]==code))) for code in [1,3,5]};classified[region]['unclassified']=int(np.sum(~valid | ~np.isin(labels[safe],[1,3,5])))
        for stage,codes in [('sleep',(3,5)),('rem',(5,)),('nrem',(3,))]:
            secs=float(overlap[np.isin(labels,codes)].sum());assert secs>0
            h=sum(classified['hpc'][c] for c in codes);b=sum(classified['bla'][c] for c in codes)
            output[stage].append(dict(session=s,duration_hours=secs/3600,hpc_events=h,hpc_events_per_hour=h*3600/secs,bla_events=b,bla_events_per_hour=b*3600/secs))
        assert output['sleep'][-1]['hpc_events']==output['rem'][-1]['hpc_events']+output['nrem'][-1]['hpc_events']
        assert output['sleep'][-1]['bla_events']==output['rem'][-1]['bla_events']+output['nrem'][-1]['bla_events']
        q=json.loads(files[5].read_text());lfp=a.data_root/s[:5]/s/(s+'.lfp');assert lfp.is_file();stat=lfp.stat();details.append({'lfp':{'path':str(lfp.resolve()),'size_bytes':stat.st_size,'mtime_unix':stat.st_mtime,'sha256':'not calculated for large LFP'},'session':s,'bla_shank':q['bla_shank'],'bla_channel0':q['bla_channel0'],'hpc_channel0':pars['selected_channel0'],'state_seconds':{str(c):float(overlap[labels==c].sum()) for c in [1,3,5]},'events_by_state':classified,'artifact_seconds':sum(float(r['stop_s'])-float(r['start_s']) for r in rows(files[2]))});mapping=a.info_root/(s[:5]+'-Info')/'ShankChannels.mat';bla_mapping=(ROOT/'analysis/fig2c_batch/rat08_bla_shanks.csv') if s.startswith('Rat08') else (a.info_root/'Rat10-Info/Structures/BLA.mat');provenance[s]={str(p):sha(p) for p in files+[mapping,bla_mapping]}
    for stage,tab in output.items():
        with (a.run/f'{stage}_summary.csv').open('x',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(tab[0]));w.writeheader();w.writerows(tab)
    report=['# HPC and BLA event rates by sleep state','', 'Sleep = REM + NREM; rates use exact state time within sleep recording epochs. Events assigned by peak. BLA high-frequency events are exploratory, not established physiological ripples. HPC common-jump artifact masks are applied to both regions; full state time is used as denominator. Automatic states are not manually validated.','']
    for stage,tab in output.items():
        report += [f'## {stage.upper()}','','| Session | Duration (h) | HPC events | HPC events/h | BLA events | BLA events/h |','|---|---:|---:|---:|---:|---:|']
        for r in tab: report.append(f"| {r['session']} | {r['duration_hours']:.2f} | {r['hpc_events']:,} | {r['hpc_events_per_hour']:.1f} | {r['bla_events']:,} | {r['bla_events_per_hour']:.1f} |")
        report.append('')
    (a.run/'summary.md').write_text('\n'.join(report));meta={'created':datetime.datetime.now().astimezone().isoformat(),'git_head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'input_sha256':provenance,'sessions':details,'state_rule':'sleep epochs intersect 1-s Buzcode intervals, half-open; 3=NREM, 5=REM; peak determines event state','rate_denominator':'full state duration; not corrected for masked artifact time','code_sha256':{str(p):sha(p) for p in [Path(__file__),ROOT/'analysis/ripple_detection/run_bla_sleep.m',ROOT/'analysis/ripple_detection/bla_sleep_config.m',ROOT/'analysis/fig4c/compat/bz_FindRipples_cleanmask.m']}};(a.run/'summary_provenance.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('\n'.join(report))
if __name__=='__main__':main()
