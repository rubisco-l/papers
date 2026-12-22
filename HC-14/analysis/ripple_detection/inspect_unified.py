#!/usr/bin/env python3
"""Generate deterministic candidate waveform and selected-channel spectral QC."""
import argparse,csv,json,os,xml.etree.ElementTree as ET
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import butter,sosfiltfilt,welch

def rows(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--states',type=Path,required=True);a=p.parse_args();report=[];fs=1250
 for d in sorted(a.run.glob('Rat*')):
  s=d.name;stem=a.data_root/s[:5]/s/s;xml=ET.parse(str(stem)+'.xml').getroot();nch=int(xml.findtext('./acquisitionSystem/nChannels'));lfp=np.memmap(str(stem)+'.lfp',dtype='<i2',mode='r').reshape(-1,nch);st=rows(a.states/s/'states_1s.csv');starts=np.array([float(x['start_s']) for x in st]);ends=np.array([float(x['end_s']) for x in st]);state=np.array([int(x['buz_state']) for x in st]);
  for region in ('HPC','BLA'):
   q=json.loads((d/(region+'_parameters.json')).read_text());ch=q['channel0'];rn=q['runner_channel0'];center=np.mean(q['intervals'][0]);start=round((center-60)*fs);raw=np.asarray(lfp[start:start+120*fs,[ch,rn]],dtype=float);assert raw.shape==(120*fs,2);fig,ax=plt.subplots(figsize=(9,4),layout='constrained')
   for i,c in enumerate([ch,rn]):
    f,power=welch(raw[:,i],fs=fs,nperseg=2500);ax.semilogy(f,power,label=f'ch {c} '+('selected' if i==0 else 'runner'))
   ax.set(xlim=(0,350),xlabel='Hz',ylabel='PSD (ADC²/Hz)',title=f'{s} {region}: 120-second selection window');ax.axvline(120,ls=':',color='gray');ax.legend(frameon=False);fig.savefig(d/(region+'_selection_psd.png'),dpi=140);plt.close(fig)
   events=rows(d/(region+'_epoch_events.csv'));ts=np.array([float(x['peak_s']) for x in events]);i=np.searchsorted(starts,ts,side='right')-1;safe=np.maximum(i,0);valid=(i>=0)&(ts<ends[safe]);samples=[]
   for code in (3,5):
    inds=np.flatnonzero(valid&(state[safe]==code));inds=inds[np.unique(np.linspace(0,len(inds)-1,min(3,len(inds))).astype(int))] if len(inds) else [];samples += [(code,int(k)) for k in inds]
   fig,axes=plt.subplots(2,3,figsize=(13,7),layout='constrained');
   for ax in axes.flat:ax.axis('off')
   for ax,(code,k) in zip(axes.flat,samples):
    ax.axis('on');t=ts[k];ci=round(t*fs);segment=np.asarray(lfp[ci-625:ci+625,ch],dtype=float);assert len(segment)==1250;sos=butter(3,q['passband_hz'],btype='bandpass',fs=fs,output='sos');flt=sosfiltfilt(sos,segment);tt=np.arange(len(segment))/fs-.5;sel=np.abs(tt)<=.2;ax.plot(tt[sel]*1000,segment[sel],color='gray',alpha=.65,lw=.8,label='raw');twin=ax.twinx();twin.plot(tt[sel]*1000,flt[sel],color='#1886a1',lw=.8,label='bandpass');ax.axvline(0,c='black',lw=.5);ax.set_title(f"{'NREM' if code==3 else 'REM'} · {t:.3f}s",fontsize=9);ax.set_xlabel('ms from trough');ax.set_ylabel('raw ADC');twin.set_ylabel('filtered ADC');report.append({'session':s,'region':region,'channel0':ch,'state':'NREM' if code==3 else 'REM','peak_s':t,'raw_max_abs_adc_1s':int(np.max(np.abs(segment))),'raw_max_jump_adc_1s':int(np.max(np.abs(np.diff(segment))))})
   fig.suptitle(f'{s} {region} ch {ch}: examples; raw left axis, filtered right axis');fig.savefig(d/(region+'_sample_events.png'),dpi=140);plt.close(fig)
  print(s,'spectra and example waveforms saved',flush=True)
 with (a.run/'waveform_samples.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(report[0]));w.writeheader();w.writerows(report)
if __name__=='__main__':main()
