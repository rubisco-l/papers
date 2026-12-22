#!/usr/bin/env python3
"""Read-only waveform inspection and candidate non-HPC channel QC."""
import argparse,csv,json,hashlib,datetime,subprocess,os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter,sosfiltfilt

HPC=[7,13,16,21];BLA=[48,57,49,56,50,54,52,53];CH=HPC+BLA;FS=1250;NCH=166;SLEEP=(13492.6,24156.8)

def loadcsv(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def plot_snips(snips,path,title):
 # Raw ADC values, individual axes, no amplitude normalization.
 fig,axes=plt.subplots(len(snips),5,figsize=(14,2.05*len(snips)),squeeze=False,layout='constrained')
 for i,(label,time,data) in enumerate(snips):
  t=np.arange(len(data))/FS-.5
  for j,ch in enumerate([7,13,48,57,49]):
   ax=axes[i,j];ax.plot(t,data[:,CH.index(ch)],lw=.55,color='#245d85' if ch in HPC else '#a45039');ax.axvline(0,c='black',lw=.5,ls=':');ax.set_title(f'{label} · ch{ch}',fontsize=8);ax.tick_params(labelsize=7);ax.set_xlabel('s',fontsize=7);ax.set_ylabel('ADC',fontsize=7)
 fig.suptitle(title,fontsize=12);fig.savefig(path,dpi=140);plt.close(fig)

def plot_detail(snips,path,title,sos):
 fig,axes=plt.subplots(len(snips),4,figsize=(14,1.8*len(snips)),squeeze=False,layout='constrained')
 for i,(label,time,data) in enumerate(snips):
  filtered=sosfiltfilt(sos,data,axis=0);t=np.arange(len(data))/FS-.5;mask=np.abs(t)<=.15
  for j,(ch,band) in enumerate(((7,False),(7,True),(57,False),(57,True))):
   ax=axes[i,j];z=filtered if band else data;ax.plot(t[mask],z[mask,CH.index(ch)],lw=.65,color='#b35539' if ch==57 else '#245d85');ax.axvline(0,c='black',lw=.5,ls=':');ax.set_title(f'{label} ch{ch} {"100–200 Hz" if band else "raw"}',fontsize=8);ax.set_ylabel('ADC',fontsize=7);ax.set_xlabel('s',fontsize=7);ax.tick_params(labelsize=7)
 fig.suptitle(title,fontsize=12);fig.savefig(path,dpi=150);plt.close(fig)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--lfp',type=Path,required=True);ap.add_argument('--author',type=Path,required=True);ap.add_argument('--audit',type=Path,required=True);ap.add_argument('--output',type=Path,required=True);args=ap.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=False)
 assert args.lfp.stat().st_size%(2*NCH)==0;lfp=np.memmap(args.lfp,dtype='<i2',mode='r').reshape(-1,NCH);assert int(SLEEP[1]*FS)<len(lfp)
 sos=butter(3,[100,200],btype='bandpass',fs=FS,output='sos')
 events=loadcsv(args.audit/'ch7_median_minute_events.csv');det=np.array([float(r['peak_s']) for r in events]);auth=[]
 for line in args.author.read_text().splitlines():
  q=line.split();t=float(q[0])/1000
  if q[2].lower()=='peak' and SLEEP[0]<=t<SLEEP[1]:auth.append(t)
 edges=[]
 for i,t in enumerate(auth):
  for j in range(np.searchsorted(det,t-.05),np.searchsorted(det,t+.05,side='right')):edges.append((abs(det[j]-t),i,j))
 ai=set();di=set()
 for _,i,j in sorted(edges):
  if i not in ai and j not in di:ai.add(i);di.add(j)
 unmatched=np.array([t for j,t in enumerate(det) if j not in di]);matched=np.array([t for j,t in enumerate(det) if j in di]);
 def spread(arr,n):return arr[np.linspace(0,len(arr)-1,n,dtype=int)]
 # Five highest minute SD blocks. Peak based only on ch7 signal, not author matching.
 minutes=loadcsv(args.audit/'ch7_minute_power.csv');top=sorted(minutes,key=lambda r:float(r['sd_power']),reverse=True)[:5];transients=[]
 for row in top:
  start=float(row['start_s']);x=np.asarray(lfp[round(start*FS):round((start+60)*FS),7],dtype=float);f=sosfiltfilt(sos,x);power=np.convolve(f*f,np.ones(11)/11,'same');k=625+np.argmax(power[625:-625]);transients.append(start+k/FS)
 labels=[('transient',t) for t in transients]+[('unmatched',float(t)) for t in spread(unmatched,12)]+[('matched',float(t)) for t in spread(matched,8)]
 clips=[];records=[]; filtered_examples=[]
 for kind,t in labels:
  k=round(t*FS);raw=np.asarray(lfp[k-625:k+625,CH],dtype=np.float64);filtered=sosfiltfilt(sos,raw,axis=0);center=np.abs(np.arange(len(raw))/FS-.5)<=.05
  for j,ch in enumerate(CH):
   records.append({'kind':kind,'time_s':t,'channel0':ch,'region':'HPC_candidate' if ch in HPC else 'BLA_shank7','raw_peak_abs_adc':float(np.max(np.abs(raw[:,j]))),'raw_peak_to_peak_adc':float(np.ptp(raw[:,j])),'clip_samples':int(np.sum(np.abs(raw[:,j])>=32767)),'ripple_rms_center_adc':float(np.sqrt(np.mean(filtered[center,j]**2)))})
  clips.append((kind,t,raw));
 for k,begin in enumerate(range(0,len(clips),5)):
  batch=[(f'{kind} {t:.2f}s',t,x) for kind,t,x in clips[begin:begin+5]];plot_snips(batch,out/f'waveforms_{k+1:02}.png','Raw LFP (1 s): ch7/13 hippocampus, ch48/57/49 BLA shank 7');plot_detail(batch,out/f'detail_{k+1:02}.png','Event-centered raw and 100–200 Hz LFP',sos)
 with (out/'waveform_metrics.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)
 # Equal-spaced 60 s samples throughout post-sleep, not selected from ripple labels.
 centers=np.linspace(SLEEP[0]+120,SLEEP[1]-120,18); rows=[]
 for center in centers:
  k=round(center*FS);raw=np.asarray(lfp[k-30*FS:k+30*FS,CH],dtype=np.float64);filtered=sosfiltfilt(sos,raw,axis=0)
  for j,ch in enumerate(CH):
   rows.append({'center_s':center,'channel0':ch,'region':'HPC_candidate' if ch in HPC else 'BLA_shank7','raw_rms_adc':float(np.std(raw[:,j])),'raw_peak_to_peak_adc':float(np.ptp(raw[:,j])),'clip_samples':int(np.sum(np.abs(raw[:,j])>=32767)),'ripple_rms_adc':float(np.sqrt(np.mean(filtered[:,j]**2)))})
 with (out/'channel_qc_windows.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
 info={'session':'Rat08-20130708','post_sleep_seconds':SLEEP,'fs':FS,'channel_indexes_zero_based':CH,'BLA_source':'Rat08 session1 BLA shank7; XML channel group7; author ShankChannels representative ch48','high_sd_minute_start_s':[float(r['start_s']) for r in top],'high_sd_peak_times_s':transients,'unmatched_sample_size':12,'matched_sample_size':8,'sample_selection':'equally spaced by sorted peak time; not random','greedy_peak_match_tolerance_ms':50,'baseline_condition':'ch7_median_minute','filter_for_quantification':'scipy 3rd order Butterworth bandpass 100-200Hz sosfiltfilt; figures show raw LFP','qc_sampling':'18 equally spaced 60 s windows; not whole epoch','source_author_sha256':hashlib.sha256(args.author.read_bytes()).hexdigest(),'lfp_size_bytes':args.lfp.stat().st_size,'source_events_sha256':hashlib.sha256((args.audit/'ch7_median_minute_events.csv').read_bytes()).hexdigest(),'timestamp':datetime.datetime.now().astimezone().isoformat(),'git_head':subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True).stdout.strip(),'limitations':['ADC values not calibrated to physical voltage','cross-channel synchrony does not prove artifact','BLA responses to hippocampal ripples are biologically possible','candidate QC is sampled, cannot establish absence of problems in full epoch']}
 (out/'provenance.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(info,indent=2))
if __name__=='__main__':main()
