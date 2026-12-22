#!/usr/bin/env python3
"""Preselect baseline windows without author ripple events or match statistics.

Input: automatic 1 s states, raw LFP, existing detector epoch boundaries/masks.
For each epoch sample candidate 60-s continuous NREM windows, reject severe raw
artifact/flat signal, rank by robust within-window high-band power burst count.
Selection is exploratory; preview traces still need review; not author labels.
"""
import argparse,csv,json,os,xml.etree.ElementTree as ET
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter,sosfiltfilt,find_peaks
from scipy.ndimage import uniform_filter1d
from scipy.stats import median_abs_deviation
ROOT=Path(__file__).resolve().parents[2]
SESSIONS=['Rat08-20130709','Rat08-20130710','Rat10-20140619','Rat10-20140620','Rat10-20140622']
def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
 p=argparse.ArgumentParser();p.add_argument('--data-root',type=Path,required=True);p.add_argument('--sessions',nargs='+',default=SESSIONS);p.add_argument('--reference-manifest',type=Path);p.add_argument('--reference-root',type=Path,default=ROOT/'result/fig4c_clean_baseline_five_sessions_20261118_02');p.add_argument('--states-root',type=Path,default=ROOT/'result/fig2c_resumed_20261118_101058/sessions');p.add_argument('--output',type=Path,required=True);p.add_argument('--max-per-epoch',type=int,default=20);a=p.parse_args();refmap={x['session']:(ROOT/x['reference_run']).resolve() for x in read(a.reference_manifest)} if a.reference_manifest else {s:(a.reference_root/s).resolve() for s in a.sessions};assert len(a.sessions)==len(set(a.sessions)) and all(s in refmap for s in a.sessions);a.output.mkdir(parents=True,exist_ok=False);out=[];fs=1250;sos=butter(3,[100,200],btype='bandpass',fs=fs,output='sos')
 for s in a.sessions:
  stem=a.data_root/s[:5]/s/s;ref=refmap[s];q=json.loads((ref/'detector_parameters.json').read_text());masks=read(ref/'artifact_intervals.csv');state=read(a.states_root/s/'states_1s.csv');ss=np.array([float(x['start_s']) for x in state]);se=np.array([float(x['end_s']) for x in state]);label=np.array([int(x['buz_state']) for x in state]);xml=ET.parse(str(stem)+'.xml').getroot();nch=int(xml.findtext('./acquisitionSystem/nChannels'));lfp=np.memmap(str(stem)+'.lfp',dtype='<i2',mode='r').reshape(-1,nch);labelrow=Path(str(stem)+'.rip.evt').read_text().splitlines()[0].split()[-1];ch=int(labelrow);assert ch<nch;d=a.output/s;d.mkdir()
  for ep,(left,right) in enumerate(q['intervals'],1):
   # User-selected 60s fully within NREM and within one recording epoch.
   # 10 s spacing; then subsample evenly in time, before signal scoring.
   times=[]
   for t in np.arange(np.ceil((left+1)/10)*10,right-61,10):
    i=np.searchsorted(ss,t,side='right')-1;j=np.searchsorted(ss,t+60,side='left')
    if i<0 or j>len(ss) or se[j-1]<t+60 or not np.all(label[i:j]==3):continue
    if any(int(x['epoch'])==ep and float(x['start_s'])<t+60 and float(x['stop_s'])>t for x in masks):continue
    times.append(float(t))
   if not times:print(s,ep,'NO continuous 60s NREM',flush=True);continue
   ids=np.unique(np.linspace(0,len(times)-1,min(a.max_per_epoch,len(times))).astype(int));evaluated=[]
   for index in ids:
    t=times[index];i=round((t-1)*fs);v=np.asarray(lfp[i:i+62*fs,ch],dtype=float);assert len(v)==62*fs;raw=v[fs:-fs];flt=sosfiltfilt(sos,v)[fs:-fs];power=uniform_filter1d(flt**2,size=11,mode='nearest');med=np.median(power);sig=median_abs_deviation(power,scale='normal');peaks,_=find_peaks(power,height=med+4*max(sig,1e-12),distance=round(.03*fs),prominence=max(sig,1e-12));rms=float(np.std(raw));jump=int(np.sum(np.abs(np.diff(raw))>1000));rail=int(np.sum(np.abs(raw)>=32760));evaluated.append({'session':s,'epoch':ep,'channel0':ch,'start_s':t,'end_s':t+60,'initial_burst_proxy_count':len(peaks),'raw_rms_adc':rms,'raw_max_abs_adc':float(np.max(np.abs(raw))),'raw_jump_gt_1000':jump,'rail_samples':rail,'median_band_power':float(med),'power_robust_sd':float(sig)})
   # Exclude windows with jumps or rails and grossly atypical flatness.
   typical=np.median([x['raw_rms_adc'] for x in evaluated]);usable=[x for x in evaluated if x['raw_jump_gt_1000']==0 and x['rail_samples']==0 and x['raw_rms_adc']>=.25*typical and x['raw_rms_adc']>1 and x['power_robust_sd']>0];usable=sorted(usable,key=lambda x:(x['initial_burst_proxy_count'],x['start_s']));selected=[]
   for x in usable:
    if all(abs(x['start_s']-y['start_s'])>=60 for y in selected):selected.append(x)
    if len(selected)==3:break
   for x in evaluated:x['selected_rank']=next((i+1 for i,y in enumerate(selected) if y is x),0);x['eligible']=x in usable;out.append(x)
   if not selected:print(s,ep,'NO candidate after QC',flush=True);continue
   fig,axes=plt.subplots(len(selected),1,figsize=(16,3*len(selected)),squeeze=False,layout='constrained')
   for j,x in enumerate(selected):
    t=x['start_s'];i=round((t-1)*fs);v=np.asarray(lfp[i:i+62*fs,ch],dtype=float);raw=v[fs:-fs];flt=sosfiltfilt(sos,v)[fs:-fs];tt=np.arange(len(raw))/fs;ax=axes[j,0];ax.plot(tt,raw,color='#53616e',lw=.35,label='raw');ax2=ax.twinx();ax2.plot(tt,flt,color='#127d9b',lw=.3,alpha=.8,label='100–200 Hz');ax.set(xlabel='s in candidate window',ylabel='raw ADC',title=f"rank {j+1}: {t:.1f}–{t+60:.1f} s; proxy {x['initial_burst_proxy_count']} bursts; ch {ch}");ax2.set_ylabel('filtered ADC')
   fig.suptitle(f'{s} epoch {ep}: automated candidate baselines (not visually approved)');fig.savefig(d/f'epoch{ep}_candidates.png',dpi=130);plt.close(fig);print(s,ep,'chosen',[(x['start_s'],x['initial_burst_proxy_count']) for x in selected],flush=True)
 with (a.output/'reference_manifest.csv').open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=['session','reference_run']);w.writeheader();w.writerows({'session':s,'reference_run':str(refmap[s])} for s in a.sessions)
 with (a.output/'candidates.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
 (a.output/'parameters.json').write_text(json.dumps({'fs':fs,'baseline_seconds':60,'candidate_grid_s':10,'max_evenly_spaced_candidates_per_epoch':a.max_per_epoch,'band_hz':[100,200],'proxy':'number of scipy peaks in 11-sample-smoothed squared bandpass above within-window median + 4 MAD-normal, min spacing 30 ms','eligibility':'60s continuous automated NREM, no existing HPC mask overlap, no 1000 ADC jumps, no int16 rails, raw RMS >= 25% candidate median and >1 ADC','ranking':'fewest proxy peaks, then earliest; select up to 3 non-overlapping windows','label_channel':'interpret .rip.evt label as channel0 hypothesis only; match outcomes never used in baseline selection','caveats':['automated NREM unvalidated','candidate method is exploratory not author visual choice','1-second context for preview and proxy filter; detection filters full epoch','selection may be biased by different brain state or threshold dynamics']},indent=2)+'\n')
if __name__=='__main__':main()
