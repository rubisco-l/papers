#!/usr/bin/env python3
"""Sample BLA channels and waveforms and compare two detector bands.

Input events are matched one-to-one by nearest peak within 50 ms per epoch.
Channel QC uses deterministic non-overlapping, artifact-free 10 s windows within
one automatically scored state. Event plots are illustrative stratified samples,
not a blinded diagnostic classification. All raw ADC input is read-only.
"""
import argparse, csv, hashlib, json, os, subprocess, xml.etree.ElementTree as ET
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat
from scipy.signal import butter, sosfiltfilt, welch
from scipy.integrate import trapezoid

ROOT=Path(__file__).resolve().parents[2]
def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def save(p, records):
 if not records: return
 with p.open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def choose(values,n):
 return [values[i] for i in np.unique(np.linspace(0,len(values)-1,min(len(values),n)).astype(int))] if values else []
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--old',type=Path,required=True);ap.add_argument('--new',type=Path,required=True);ap.add_argument('--data-root',type=Path,required=True);ap.add_argument('--info-root',type=Path,required=True);ap.add_argument('--states',type=Path,default=ROOT/'result/fig2c_resumed_20261118_101058/sessions');args=ap.parse_args()
 fs=1250;bands={name:butter(3,[100,hi],btype='bandpass',fs=fs,output='sos') for name,hi in [('100_200',200),('100_300',300)]};allqc=[];allwaves=[];comparisons=[];summaries=[];provenance={}
 sessions=sorted(p.name for p in args.new.glob('Rat*') if p.is_dir());assert len(sessions)==6
 for si,s in enumerate(sessions):
  d=args.new/s;old=args.old/s;meta=json.loads((d/'parameters.json').read_text());prior=json.loads((old/'parameters.json').read_text());assert meta['passband_hz']==[100,300] and prior['passband_hz']==[100,200] and meta['bla_channel0']==prior['bla_channel0'] and meta['intervals']==prior['intervals'] and meta['hpc_source']==prior['hpc_source'];ch=int(meta['bla_channel0']);epochs=meta['intervals'];hpc=Path(meta['hpc_source']);masks=read(hpc/'artifact_intervals.csv');mask=[(float(x['start_s']),float(x['stop_s'])) for x in masks]
  state=read(args.states/s/'states_1s.csv');st=np.array([float(x['start_s']) for x in state]);en=np.array([float(x['end_s']) for x in state]);labels=np.array([int(x['buz_state']) for x in state]);assert np.all(np.diff(st)>0)
  def stage(t):
   i=np.searchsorted(st,t,side='right')-1
   return int(labels[i]) if i>=0 and t<en[i] else 0
  base=args.data_root/s[:5]/s/s;xml=ET.parse(str(base)+'.xml').getroot();nch=int(xml.findtext('./acquisitionSystem/nChannels'));lfp=np.memmap(str(base)+'.lfp',dtype='<i2',mode='r').reshape(-1,nch)
  mapfile=args.info_root/(s[:5]+'-Info')/'ShankChannels.mat';mapping=loadmat(mapfile)['shankchannels'];shanks=meta['bla_candidate_shanks'];shanks=[shanks] if isinstance(shanks,int) else shanks;candidate=[]
  for sh in shanks:
   match=mapping[mapping[:,0]==sh,1];assert len(match)==1;candidate.append((int(sh),int(match[0])))
  # 10 s, fully within sleep and a single 1-s scored stage, mask-free;
  # sample at most 4 evenly spaced windows per stage.
  valid={1:[],3:[],5:[]}
  for a,b in epochs:
   for t in np.arange(np.ceil(a/10)*10,b-10,10):
    j=np.searchsorted(st,t,side='right')-1;k=np.searchsorted(st,t+10,side='left');
    if j<0 or k>len(st) or en[k-1]<t+10-1e-8:continue
    code=labels[j]
    if code not in valid or not np.all(labels[j:k]==code):continue
    if any(x<t+10 and y>t for x,y in mask):continue
    valid[code].append(float(t))
  selected={code:choose(times,4) for code,times in valid.items()}
  window_records=[];psds={};freq=None
  for code,times in selected.items():
   for t in times:
    block=np.asarray(lfp[round(t*fs):round((t+10)*fs),[c for _,c in candidate]],dtype=float);assert block.shape==(10*fs,len(candidate))
    for j,(sh,c) in enumerate(candidate):
     v=block[:,j];f,p=welch(v,fs=fs,nperseg=1250);freq=f;psds.setdefault((code,c),[]).append(p)
     def power(a,b):
      z=(f>=a)&(f<b);return float(trapezoid(p[z],f[z]))
     window_records.append({'session':s,'state':{1:'Wake',3:'NREM',5:'REM'}[code],'start_s':t,'duration_s':10,'shank':sh,'channel0':c,'selected':int(c==ch),'raw_rms_adc':float(np.sqrt(np.mean((v-v.mean())**2))),'raw_peak_abs_adc':float(np.max(np.abs(v))),'rail_fraction':float(np.mean(np.abs(v)>=32760)),'jump_gt_1000_count':int(np.sum(np.abs(np.diff(v))>1000)),'psd_120_to_flanks':float(p[np.argmin(abs(f-120))]/np.median(p[((f>=110)&(f<=115))|((f>=125)&(f<=130))])),'power_100_200':power(100,200),'power_200_300':power(200,300),'power_100_300':power(100,300)})
  save(d/'channel_qc_windows.csv',window_records);allqc.extend(window_records)
  fig,axes=plt.subplots(1,3,figsize=(16,4),layout='constrained')
  for ax,code,label in zip(axes,[1,3,5],['Wake','NREM','REM']):
   for sh,c in candidate:
    if (code,c) not in psds:continue
    ps=np.median(psds[(code,c)],axis=0);ax.semilogy(freq,ps,lw=2 if c==ch else .9,alpha=1 if c==ch else .55,label=f'sh{sh} ch{c}'+(' selected' if c==ch else ''))
   ax.set(xlim=(0,350),xlabel='Frequency (Hz)',ylabel='PSD (ADC²/Hz)',title=f'{label}: {len(selected[code])} × 10 s');ax.axvline(100,c='grey',ls=':',lw=.8);ax.axvline(200,c='grey',ls=':',lw=.8);ax.axvline(300,c='grey',ls=':',lw=.8);ax.legend(fontsize=7)
  fig.suptitle(f'{s} · sampled BLA channel spectra');fig.savefig(d/'channel_psd.png',dpi=150);plt.close(fig)
  eo=read(old/'bla_events.csv');enew=read(d/'bla_events.csv');edges=[]
  for ep in range(1,len(epochs)+1):
   oi=[i for i,x in enumerate(eo) if int(x['epoch'])==ep];ni=[i for i,x in enumerate(enew) if int(x['epoch'])==ep];ot=np.array([float(eo[i]['peak_s']) for i in oi]);nt=np.array([float(enew[i]['peak_s']) for i in ni]);assert np.all(np.diff(ot)>=0) and np.all(np.diff(nt)>=0)
   for j,t in enumerate(nt):
    lo=np.searchsorted(ot,t-.05,side='left');hi=np.searchsorted(ot,t+.05,side='right')
    edges.extend((abs(t-ot[k]),oi[k],ni[j]) for k in range(lo,hi))
  usedo=set();usedn=set();pairs=[]
  for delta,i,j in sorted(edges):
   if i not in usedo and j not in usedn:usedo.add(i);usedn.add(j);pairs.append((i,j,delta))
  combined=[]
  for i,j,dt in pairs:combined.append({'category':'matched','old_peak_s':float(eo[i]['peak_s']),'new_peak_s':float(enew[j]['peak_s']),'delta_ms':dt*1000,'old_state':stage(float(eo[i]['peak_s'])),'new_state':stage(float(enew[j]['peak_s']))})
  for i,e in enumerate(eo):
   if i not in usedo:combined.append({'category':'old_only','old_peak_s':float(e['peak_s']),'new_peak_s':'','delta_ms':'','old_state':stage(float(e['peak_s'])),'new_state':''})
  for i,e in enumerate(enew):
   if i not in usedn:combined.append({'category':'new_only','old_peak_s':'','new_peak_s':float(e['peak_s']),'delta_ms':'','old_state':'','new_state':stage(float(e['peak_s']))})
  combined.sort(key=lambda x:x['new_peak_s'] if x['new_peak_s']!='' else x['old_peak_s']);save(d/'event_matching.csv',combined)
  for code,name in [(3,'NREM'),(5,'REM')]:
   nold=sum(stage(float(e['peak_s']))==code for e in eo);nnew=sum(stage(float(e['peak_s']))==code for e in enew);both=sum(x['old_state']==code and x['new_state']==code for x in combined if x['category']=='matched');summaries.append({'session':s,'state':name,'old_count':nold,'new_count':nnew,'both_matched_same_state':both,'old_unmatched_or_cross_state':nold-both,'new_unmatched_or_cross_state':nnew-both})
  # Select 3 evenly spaced examples per matching category, selecting new peak
  # for matches and new-only, old peak for old-only. Report state explicitly.
  samples=[]
  for cat in ['matched','old_only','new_only']:
   sample=[x for x in combined if x['category']==cat and (x['new_state'] if x['new_state']!='' else x['old_state']) in (3,5)]
   samples.extend(choose(sample,3))
  fig,axes=plt.subplots(3,3,figsize=(14,9),layout='constrained');
  for ax in axes.flat:ax.axis('off')
  for ax,item in zip(axes.flat,samples):
   ax.axis('on');t=float(item['new_peak_s'] if item['new_peak_s']!='' else item['old_peak_s']);center=round(t*fs);v=np.asarray(lfp[center-625:center+625,ch],dtype=float);assert len(v)==1250;tt=np.arange(len(v))/fs-.5;filt={k:sosfiltfilt(sos,v) for k,sos in bands.items()};show=np.abs(tt)<=.2
   ax.plot(tt[show]*1000,v[show],color='#273444',lw=.7,alpha=.55,label='raw');right=ax.twinx();right.plot(tt[show]*1000,filt['100_200'][show],color='#df8b29',lw=.8,label='100–200');right.plot(tt[show]*1000,filt['100_300'][show],color='#1e83a0',lw=.8,label='100–300');ax.axvline(0,c='gray',lw=.5);code=stage(t);ax.set_title(f"{item['category']} · {'NREM' if code==3 else 'REM'} · {t:.2f}s",fontsize=9);ax.set_xlabel('ms from peak');ax.set_ylabel('Raw ADC');right.set_ylabel('Filtered ADC');
   f,p=welch(v,fs=fs,nperseg=500);z=(f>=100)&(f<=300);peak=float(f[z][np.argmax(p[z])]);allwaves.append({'session':s,'channel0':ch,'category':item['category'],'state':'NREM' if code==3 else 'REM','peak_s':t,'raw_max_abs_adc_1s':float(np.max(np.abs(v))),'max_abs_jump_adc_1s':float(np.max(np.abs(np.diff(v)))),'spectrum_peak_hz_1s':peak})
  fig.suptitle(f'{s} · channel {ch} · examples selected by event category; raw + display filters');handles,labels0=axes.flat[0].get_legend_handles_labels();hh,ll=fig.axes[len(axes.flat)].get_legend_handles_labels();fig.legend(handles+hh,labels0+ll,loc='outside lower center',ncol=3);fig.savefig(d/'event_waveforms.png',dpi=150);plt.close(fig)
  sel=[x for x in window_records if x['selected']];all_windows=[x for x in window_records if x['channel0']==ch];comparisons.append({'session':s,'selected_channel0':ch,'selected_shank':meta['bla_shank'],'candidate_channels':';'.join(str(c) for _,c in candidate),'sample_windows_wake':len(selected[1]),'sample_windows_nrem':len(selected[3]),'sample_windows_rem':len(selected[5]),'max_selected_abs_adc':max(x['raw_peak_abs_adc'] for x in sel),'selected_rail_samples_fraction_max':max(x['rail_fraction'] for x in sel),'selected_gt_1000_jumps':sum(x['jump_gt_1000_count'] for x in sel),'selected_median_rms_adc':float(np.median([x['raw_rms_adc'] for x in sel])),'selected_median_100_200_power':float(np.median([x['power_100_200'] for x in sel])),'selected_median_200_300_power':float(np.median([x['power_200_300'] for x in sel])),'matched_all_states':len(pairs),'old_all_states':len(eo),'new_all_states':len(enew)})
  files=[old/'bla_events.csv',old/'parameters.json',d/'bla_events.csv',d/'parameters.json',args.states/s/'states_1s.csv',hpc/'artifact_intervals.csv',mapfile];stat=Path(str(base)+'.lfp').stat();provenance[s]={'sha256':{str(p):sha(p) for p in files},'lfp_bytes':stat.st_size,'lfp_mtime_unix':stat.st_mtime,'sample_windows':selected,'matching':'one-to-one greedy increasing absolute peak difference <=50ms within same sleep epoch; same-state matches separately reported'}
  print(s,'old/new/matched',len(eo),len(enew),len(pairs),'windows', {k:len(v) for k,v in selected.items()},flush=True)
 save(args.new/'channel_qc_windows.csv',allqc);save(args.new/'event_sample_metrics.csv',allwaves);save(args.new/'channel_qc_summary.csv',comparisons);save(args.new/'stage_event_comparison.csv',summaries)
 (args.new/'qc_provenance.json').write_text(json.dumps({'sessions':provenance,'script_sha256':sha(Path(__file__)),'git_head':subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip(),'caveats':['10 second windows are sparse deterministic samples, not proof of absence of artifacts','event plots show hand-free stratified samples, not representative morphology rates','1 s event spectrum includes surrounding background','greedy event matches are not necessarily maximum cardinality','no ground truth for ripple detection']},indent=2)+'\n')
if __name__=='__main__':main()
