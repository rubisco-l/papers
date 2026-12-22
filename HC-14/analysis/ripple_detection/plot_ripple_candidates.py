#!/usr/bin/env python3
"""Display evenly spaced, high-power author-matched detected events for visual selection."""
import argparse,csv,json
from pathlib import Path
import numpy as np
from scipy.signal import butter,sosfiltfilt
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--lfp',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--nchannels',type=int,default=166);p.add_argument('--count',type=int,default=10);a=p.parse_args()
params=json.loads((a.run/'detector_parameters.json').read_text());fs=int(params['fs']);ch=int(params['selected_channel0'])
with (a.run/'author_comparison.csv').open() as f: matched={(int(r['epoch']),round(float(r['detected_peak_s']),6)) for r in csv.DictReader(f) if r['status']=='matched'}
with (a.run/'detected_events.csv').open() as f: ev=[r for r in csv.DictReader(f) if (int(r['epoch']),round(float(r['peak_s']),6)) in matched]
threshold=np.quantile([float(r['peak_normed_power']) for r in ev],.80);ev=[r for r in ev if float(r['peak_normed_power'])>=threshold];ev.sort(key=lambda r:float(r['peak_s']));assert len(ev)>=a.count;ev=[ev[i] for i in np.linspace(0,len(ev)-1,a.count,dtype=int)]
data=np.memmap(a.lfp,dtype='<i2',mode='r').reshape(-1,a.nchannels);sos=butter(3,[100,200],btype='bandpass',fs=fs,output='sos');fig,axes=plt.subplots(a.count,2,figsize=(13,2.0*a.count),layout='constrained');samples=[]
for i,r in enumerate(ev):
 peak=float(r['peak_s']);start=float(r['start_s']);end=float(r['stop_s']);c=round(peak*fs);assert c-fs>=0 and c+fs<len(data);raw=data[c-fs:c+fs,ch].astype(float);flt=sosfiltfilt(sos,raw);t=(np.arange(len(raw))/fs-1)*1000;sel=abs(t)<=200
 for ax,y in [(axes[i,0],raw),(axes[i,1],flt)]:
  ax.plot(t[sel],y[sel],color='#195477',lw=.8);ax.axvspan((start-peak)*1000,(end-peak)*1000,color='#e68b66',alpha=.28);ax.axvline(0,color='#b64b39',lw=.65,ls='--');ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=7);ax.set_ylabel('ADC',fontsize=8)
 axes[i,0].set_title(f"#{i+1:02d}  ·  peak {peak:.3f} s  ·  duration {(end-start)*1000:.1f} ms",loc='left',fontsize=9);axes[i,1].set_title(f"#{i+1:02d}  ·  normalized peak power {float(r['peak_normed_power']):.1f}",loc='left',fontsize=9);samples.append({'example':i+1,'session':params['session'],'channel0':ch,'peak_s':peak,'start_s':start,'end_s':end,'peak_normalized_power':r['peak_normed_power']})
axes[0,0].text(.5,1.42,'Raw LFP',transform=axes[0,0].transAxes,ha='center',fontsize=12);axes[0,1].text(.5,1.42,'100–200 Hz filtered',transform=axes[0,1].transAxes,ha='center',fontsize=12)
for ax in axes[-1]:ax.set_xlabel('Time from detected peak (ms)')
fig.suptitle(f"{params['session']} · channel {ch} (zero-based) · author-matched candidates",fontsize=14);a.output.mkdir(parents=True,exist_ok=False);fig.savefig(a.output/'ripple_candidates.png',dpi=180);fig.savefig(a.output/'ripple_candidates.pdf');plt.close(fig)
with (a.output/'candidates.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=samples[0]);w.writeheader();w.writerows(samples)
(a.output/'provenance.json').write_text(json.dumps({'source_run':str(a.run.resolve()),'lfp':str(a.lfp.resolve()),'selection':'author-matched events in top 20% normalized power, evenly spaced in time; illustrative, not representative','filter':'display: third-order Butterworth 100–200 Hz, zero-phase applied to 2 s around peak','amplitude':'uncalibrated ADC','high_power_cutoff':threshold},indent=2)+'\n');print(a.output)
