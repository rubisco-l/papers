#!/usr/bin/env python3
"""Plot one previously matched author/detector event; channel indices are zero-based."""
import argparse, csv, json
from pathlib import Path
import numpy as np
from scipy.signal import butter, sosfiltfilt, savgol_filter
from scipy.interpolate import PchipInterpolator
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--lfp',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--peak',type=float,required=True);p.add_argument('--channels',type=int,default=166);p.add_argument('--context-multiples',type=float,default=None,help='Event durations of context on each side; 1 gives one-third event');p.add_argument('--display-smooth',action='store_true');p.add_argument('--interpolate',action='store_true');p.add_argument('--raw-unsmoothed',action='store_true');p.add_argument('--width',type=float,default=9);a=p.parse_args()
params=json.loads((a.run/'detector_parameters.json').read_text());ch=int(params['selected_channel0']);fs=int(params['fs'])
with (a.run/'author_comparison.csv').open() as f: rows=[r for r in csv.DictReader(f) if r['status']=='matched' and abs(float(r['author_peak_s'])-a.peak)<1e-5]
assert len(rows)==1,'Event must uniquely match author';r=rows[0];peak=float(r['detected_peak_s']);start=float(r['detected_start_s']);end=float(r['detected_stop_s']);data=np.memmap(a.lfp,mode='r',dtype='<i2').reshape(-1,a.channels);center=round(peak*fs);n=fs;assert center-n>=0 and center+n<len(data);raw=data[center-n:center+n,ch].astype(float);flt=sosfiltfilt(butter(3,[100,200],btype='bandpass',fs=fs,output='sos'),raw);t=(np.arange(len(raw))/fs-1)*1000
if a.context_multiples is None: bounds=(-250,250)
else:
 assert a.context_multiples>=0 and (1+a.context_multiples)*max(peak-start,end-peak)<1,'Invalid context';width=end-start;bounds=((start-peak-a.context_multiples*width)*1000,(end-peak+a.context_multiples*width)*1000)
sel=(t>=bounds[0])&(t<=bounds[1])
assert not(a.display_smooth and a.raw_unsmoothed),'Raw-unsmoothed cannot be combined with display smoothing';
if a.display_smooth: raw=savgol_filter(raw,5,2);flt=savgol_filter(flt,5,2)
assert not(a.display_smooth and a.interpolate),'Choose one display method';assert a.width>0
raw_t=t[sel].copy();raw_y=raw[sel].copy()
if a.interpolate:
 tnew=np.linspace(t[sel][0],t[sel][-1],int(sel.sum()*5));raw=PchipInterpolator(t,raw)(tnew);flt=PchipInterpolator(t,flt)(tnew);t=tnew;sel=np.ones(len(t),dtype=bool)
fig,axes=plt.subplots(2,1,figsize=(a.width,4.5),sharex=True,layout='constrained');
for ax,y,title in [(axes[0],raw,'Hippocampal LFP' if a.display_smooth else 'Raw hippocampal LFP'),(axes[1],flt,'100–200 Hz filtered LFP')]:
 ax.plot(raw_t if ax is axes[0] and a.raw_unsmoothed else t[sel],raw_y if ax is axes[0] and a.raw_unsmoothed else y[sel],color='#174b75',lw=1);ax.set_xlim(*bounds);ax.axvspan((start-peak)*1000,(end-peak)*1000,color='#df7950',alpha=.25,label='Detected interval');ax.axvline(0,color='#ba4d36',lw=.8,ls='--');ax.set_ylabel('Amplitude (ADC)');ax.set_title(title,loc='left',fontsize=10);ax.spines[['top','right']].set_visible(False)
axes[1].set_xlabel('Time from detected peak (ms)');axes[0].legend(frameon=False,loc='upper right',fontsize=8);fig.suptitle(f"{params['session']} · channel {ch} (zero-based) · peak {peak:.3f} s",fontsize=11)
a.output.mkdir(parents=True,exist_ok=False);fig.savefig(a.output/'ripple_example.png',dpi=220);fig.savefig(a.output/'ripple_example.pdf');plt.close(fig)
meta={'session':params['session'],'channel0':ch,'sampling_hz':fs,'author_peak_s':float(r['author_peak_s']),'detected_peak_s':peak,'detected_start_s':start,'detected_stop_s':end,'display_bounds_ms_relative_to_peak':bounds,'source_run':str(a.run.resolve()),'lfp':str(a.lfp.resolve()),'filter':'display only: third-order Butterworth 100–200 Hz, zero-phase on a 2 s segment','display_smoothing':'raw LFP unsmoothed; PCHIP for filtered trace' if a.raw_unsmoothed and a.interpolate else ('Savitzky-Golay, 5 samples, order 2, both traces' if a.display_smooth else ('PCHIP interpolation for display; original sample values preserved' if a.interpolate else 'none')),'amplitude':'uncalibrated ADC','selection':'previously selected example matched with author; not population-representative'};(a.output/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n');print(json.dumps(meta,indent=2))
