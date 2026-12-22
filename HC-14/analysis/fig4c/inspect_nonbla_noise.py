#!/usr/bin/env python3
"""Inspect rejected and retained event examples for a CeCM control."""
import argparse,csv,json,xml.etree.ElementTree as ET
from pathlib import Path
import os
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter,sosfiltfilt

def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def key(r):return int(r['epoch']),round(float(r['peak_s'])*1250)
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',required=True,type=Path);p.add_argument('--session-dir',required=True,type=Path);a=p.parse_args();name='Rat10-20140622';root=ET.parse(a.session_dir/(name+'.xml')).getroot();nch=int(root.findtext('./acquisitionSystem/nChannels'));fs=1250;lfp=np.memmap(a.session_dir/(name+'.lfp'),dtype='<i2',mode='r').reshape(-1,nch);compar=read(a.run/'event_comparison.csv');before={(int(r['epoch']),round(float(r['detected_peak_s'])*fs)):r['status'] for r in compar if r['condition']=='none' and r['detected_peak_s']};rejected=read(a.run/'noise33_rejected.csv');retained=read(a.run/'noise33_events.csv');groups={'rejected matched':[r for r in rejected if before[key(r)]=='matched'],'rejected unmatched':[r for r in rejected if before[key(r)]=='detected_only'],'retained matched':[r for r in retained if before[key(r)]=='matched']}
 fig,axes=plt.subplots(3,2,figsize=(13,8),layout='constrained');sos=butter(3,[100,200],btype='bandpass',fs=fs,output='sos');chosen=[]
 for row,(label,items) in enumerate(groups.items()):
  items=sorted(items,key=lambda r:float(r['peak_s']));assert len(items)>=2
  for col,index in enumerate((len(items)//3,2*len(items)//3)):
   r=items[index];t=float(r['peak_s']);k=round(t*fs);raw=np.asarray(lfp[k-625:k+625,:][:,[149,33]],dtype=float);f=sosfiltfilt(sos,raw,axis=0);times=np.arange(len(raw))/fs-.5;sel=np.abs(times)<=.2;ax=axes[row,col];ax.plot(times[sel],f[sel,0],color='#225c8c',lw=.8,label='HPC ch149');ax.plot(times[sel],f[sel,1],color='#bc6534',lw=.8,label='CeCM ch33');ax.axvline(0,color='black',ls=':',lw=.7);ax.set(title=f'{label} · {t:.3f} s',xlabel='Time from HPC peak (s)',ylabel='100–200 Hz (ADC)');chosen.append({'category':label,'epoch':r['epoch'],'peak_s':t,'hpc_peak_to_peak_raw_adc':float(np.ptp(raw[:,0])),'noise_peak_to_peak_raw_adc':float(np.ptp(raw[:,1])),'hpc_clip':int(np.sum(np.abs(raw[:,0])>=32767)),'noise_clip':int(np.sum(np.abs(raw[:,1])>=32767))})
 handles,labels=axes[0,0].get_legend_handles_labels();fig.legend(handles,labels,loc='outside lower center',ncol=2,frameon=False);fig.suptitle('Non-BLA control examples · filtered LFP (same vertical axis)',fontsize=13);fig.savefig(a.run/'noise33_waveform_examples.png',dpi=170);plt.close(fig)
 with (a.run/'noise33_sampled_waveforms.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=chosen[0]);w.writeheader();w.writerows(chosen)
 # Three uniformly spaced 30-second windows in each sleep sub-epoch.
 ref=json.loads((a.run/'detector_parameters.json').read_text());epochs=json.loads((Path(ref['reference_dir'])/'detector_parameters.json').read_text())['intervals'];quality=[]
 for ep,(s,e) in enumerate(epochs,1):
  for t in np.linspace(s+60,e-60,3):
   k=round(t*fs);x=np.asarray(lfp[k-15*fs:k+15*fs,:][:,[149,33,41]],dtype=float);band=sosfiltfilt(sos,x,axis=0)
   for j,ch in enumerate((149,33,41)):quality.append({'epoch':ep,'center_s':t,'channel0':ch,'raw_sd_adc':float(np.std(x[:,j])),'raw_ptp_adc':float(np.ptp(x[:,j])),'ripple_rms_adc':float(np.sqrt(np.mean(band[:,j]**2))),'clipped_samples':int(np.sum(np.abs(x[:,j])>=32767))})
 with (a.run/'sampled_channel_qc.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=quality[0]);w.writeheader();w.writerows(quality)
 print('Wrote six examples and nine sampled QC windows; no ground-truth labels inferred.')
if __name__=='__main__':main()
