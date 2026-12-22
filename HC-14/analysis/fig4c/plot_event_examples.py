#!/usr/bin/env python3
"""Plot a continuous raw LFP window and selected author/detection events."""
import argparse,csv,datetime,hashlib,json,os,subprocess,xml.etree.ElementTree as ET
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR','/tmp/hc14-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import numpy as np
from scipy.signal import butter,sosfiltfilt

C={'author':'#ce6635','detected':'#326e9b'}

def main():
 p=argparse.ArgumentParser();p.add_argument('--session-dir',type=Path,required=True);p.add_argument('--results',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();meta=json.loads((a.results/'detector_parameters.json').read_text());name=meta['session'];fs=float(meta['fs']);ch=int(meta['selected_channel0']);assert fs==1250
 xml=ET.parse(a.session_dir/(name+'.xml')).getroot();nch=int(xml.findtext('./acquisitionSystem/nChannels'));lfpfile=a.session_dir/(name+'.lfp');data=np.memmap(lfpfile,dtype='<i2',mode='r').reshape(-1,nch)
 with (a.results/'event_comparison.csv').open(newline='') as f:rows=list(csv.DictReader(f))
 with (a.results/'artifact_intervals.csv').open(newline='') as f:masks=list(csv.DictReader(f))
 def peak(r):return float(r['author_peak_s'] or r['detected_peak_s'])
 # First artifact-free 30s window containing at least two of each category;
 # deterministic, not selected for a visually favorable example.
 choices=None
 for epoch,(s,e) in enumerate(meta['intervals'],1):
  group=sorted((r for r in rows if int(r['epoch'])==epoch),key=peak)
  for start in np.arange(s+1,e-30,5):
   if any(int(m['epoch'])==epoch and float(m['start_s'])<start+30 and float(m['stop_s'])>start for m in masks):continue
   selected={k:[r for r in group if r['status']==k and start+1<=peak(r)<start+29] for k in ('matched','detected_only','author_only')}
   if all(len(v)>=2 for v in selected.values()):choices=(epoch,float(start),group,selected);break
  if choices:break
 if not choices:raise ValueError('No artifact-free 30 s window containing two examples of each type')
 epoch,start,group,groups=choices;end=start+30;out=a.output;out.mkdir(parents=True,exist_ok=False)
 selected=[(k,r) for k in ('matched','detected_only','author_only') for r in groups[k][:2]]
 z=np.asarray(data[round(start*fs):round(end*fs),ch],dtype=float);assert len(z)==30*fs
 # Continuous full-resolution waveform; events displayed as colored spans/marks.
 fig,(ax,bar)=plt.subplots(2,1,figsize=(15,5),sharex=True,gridspec_kw={'height_ratios':[5,1]},layout='constrained');t=np.arange(len(z))/fs+start;ax.plot(t,z,color='#243849',lw=.45);ax.set(ylabel='Raw LFP (ADC)',title=f'{name} · channel {ch} · 30 s continuous LFP');
 for kind,r in selected:ax.axvline(peak(r),color={'matched':'#64933b','detected_only':'#326e9b','author_only':'#ce6635'}[kind],alpha=.65,lw=.9,ls='--')
 for r in group:
  for key,y,col in [('author',1,C['author']),('detected',0,C['detected'])]:
   v=r.get(key+'_peak_s','')
   if v and start<=float(v)<end:bar.plot(float(v),y,'|',color=col,ms=14,mew=1.3)
 bar.set(yticks=[0,1],yticklabels=['Detected','Author'],xlabel='Session time (s)',ylim=(-.6,1.6),xlim=(start,end));ax.legend(handles=[Line2D([0],[0],color='#64933b',ls='--',label='Selected matched'),Line2D([0],[0],color='#326e9b',ls='--',label='Selected detected only'),Line2D([0],[0],color='#ce6635',ls='--',label='Selected author only')],loc='upper right',frameon=False,ncol=3,fontsize=8);fig.savefig(out/'continuous_30s.png',dpi=180);plt.close(fig)
 sos=butter(3,[100,200],btype='bandpass',fs=fs,output='sos');fig,axes=plt.subplots(3,2,figsize=(13,9),layout='constrained');
 for ax,(kind,r) in zip(axes.flat,selected):
  center=peak(r);idx=round(center*fs);raw=np.asarray(data[idx-int(.5*fs):idx+int(.5*fs),ch],dtype=float);f=sosfiltfilt(sos,raw);tt=(np.arange(len(raw))-len(raw)/2)/fs;ax.plot(tt,raw,lw=.8,color='#263745');ax.set_xlim(-.2,.2);ax.set_ylabel('Raw LFP (ADC)');ax.set_xlabel('Time from reference peak (s)');ax.set_title(f'{kind.replace("_"," ")} · {center:.3f} s',fontsize=10)
  # Plot every nearby event, including peaks assigned to different matches.
  for nearby in group:
   for k,c in [('author',C['author']),('detected',C['detected'])]:
    if nearby.get(k+'_start_s','') and float(nearby[k+'_start_s'])<center+.2 and float(nearby[k+'_stop_s'])>center-.2:
     ax.axvspan(float(nearby[k+'_start_s'])-center,float(nearby[k+'_stop_s'])-center,color=c,alpha=.2);ax.axvline(float(nearby[k+'_peak_s'])-center,c=c,lw=1,ls='--')
  twin=ax.twinx();twin.plot(tt,f,lw=.8,color='#8f6aa3',alpha=.85);twin.set_ylabel('100–200 Hz (ADC)',color='#8f6aa3');twin.tick_params(axis='y',colors='#8f6aa3',labelsize=8)
 fig.suptitle('Six event examples · color spans = event start–stop; dashed lines = peak',fontsize=12);fig.legend(handles=[Patch(facecolor=C['author'],alpha=.3,label='Author event'),Patch(facecolor=C['detected'],alpha=.3,label='Detected event'),Line2D([0],[0],color='#263745',label='Raw LFP'),Line2D([0],[0],color='#8f6aa3',label='100–200 Hz')],loc='outside lower center',ncol=4,frameon=False);fig.savefig(out/'event_examples.png',dpi=180);plt.close(fig)
 with (out/'selected_events.csv').open('w',newline='') as f:
  cols=['status','epoch','author_start_s','author_peak_s','author_stop_s','detected_start_s','detected_peak_s','detected_stop_s','delta_ms'];w=csv.DictWriter(f,fieldnames=cols,extrasaction='ignore');w.writeheader();w.writerows([r for _,r in selected])
 info={'session':name,'channel_zero_based':ch,'epoch':epoch,'window_start_s':start,'window_end_s':end,'selection':'first mask-free 30s in chronological scan at 5s intervals containing two of each status; first two of each class by time','event_matching':'existing one-to-one 50 ms greedy matched event_comparison.csv; no new detection; detail panels show all nearby events, not just selected row','raw_data':'int16 interleaved, ADC units','display_filter':'SciPy third-order Butterworth 100–200 Hz sosfiltfilt applied to 1 second snippet for visualization; detector uses Buzcode implementation and full epoch','events_csv_sha256':hashlib.sha256((a.results/'event_comparison.csv').read_bytes()).hexdigest(),'mask_sha256':hashlib.sha256((a.results/'artifact_intervals.csv').read_bytes()).hexdigest(),'lfp_bytes':lfpfile.stat().st_size,'timestamp':datetime.datetime.now().astimezone().isoformat(),'git_head':subprocess.run(['git','rev-parse','HEAD'],capture_output=True,text=True).stdout.strip(),'caveats':['samples chosen for illustrative categories, not random or quality ground truth','different axes for raw and bandpass in detail plots']};(out/'provenance.json').write_text(json.dumps(info,indent=2)+'\n');print(json.dumps(info,indent=2))
if __name__=='__main__':main()
