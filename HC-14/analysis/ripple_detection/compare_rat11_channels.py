#!/usr/bin/env python3
"""Compare verified channel runs sharing reference masks; sample author-event waveforms."""
import argparse, csv, json, hashlib
from datetime import datetime
from pathlib import Path
import numpy as np
from scipy.signal import butter, sosfiltfilt
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages


def records(path):
    with path.open(newline='') as f: return list(csv.DictReader(f))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--runs',required=True,type=Path,nargs='+');ap.add_argument('--data-root',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);args=ap.parse_args()
    runs=[]
    for path in args.runs:
        p=json.loads((path/'detector_parameters.json').read_text()); v=json.loads((path/'verification.json').read_text()); runs.append((path,p,v))
    groups={}
    for item in runs:groups.setdefault(item[1]['session'],[]).append(item)
    for session,rs in groups.items():
        assert len(rs)==3, f'{session}: expected reference and two channel runs'
        ref=[x for x in rs if 'reference_run' not in x[1]]; assert len(ref)==1
        reference=ref[0];base_mask=records(reference[0]/'artifact_intervals.csv')
        for d,p,v in rs:
            assert records(d/'artifact_intervals.csv')==base_mask, f'{session}: mask differs'
            assert p['intervals']==reference[1]['intervals'] and v['author_eligible']==reference[2]['author_eligible']
            for key in ('fs','passband_hz','thresholds_sd','merge_gap_ms','duration_ms'):
                assert p[key]==reference[1][key]
            assert all(v['checks'].values()),f'{d}: failed verification'
    args.output.mkdir(parents=True,exist_ok=False)
    summary=[]
    for session,rs in sorted(groups.items()):
        for path,p,v in sorted(rs,key=lambda x:x[1]['selected_channel0']):
            summary.append({'session':session,'channel0':p['selected_channel0'],'condition':'reference' if 'reference_run' not in p else 'alternate', 'author_eligible':v['author_eligible'],'detected':v['detected'],'matched':v['matched'],'author_match_pct':v['author_match_pct'],'detected_match_pct':v['detected_match_pct'],'run':str(path.resolve())})
    with (args.output/'channel_comparison.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=summary[0]);w.writeheader();w.writerows(summary)
    sos=butter(3,[100,200],btype='bandpass',fs=1250,output='sos');samples=[]
    with PdfPages(args.output/'event_waveforms.pdf') as pdf:
      for session,rs in sorted(groups.items()):
        ref=next(x for x in rs if 'reference_run' not in x[1]);reference_ch=ref[1]['selected_channel0']; channels=sorted(x[1]['selected_channel0'] for x in rs)
        # Source labels are interpreted as candidate contact hypotheses only.
        label=int((args.data_root/'Rat11'/session/(session+'.rip.evt')).read_text().splitlines()[0].split()[-1]); target=next(x for x in rs if x[1]['selected_channel0']==label)
        def authors(run):
            return {(r['epoch'],r['author_peak_s']):r['status'] for r in records(run[0]/'author_comparison.csv') if r['status']!='detected_only'}
        before,after=authors(ref),authors(target);assert before.keys()==after.keys(); keys=sorted(before,key=lambda x:float(x[1]));
        subsets=[('Reference missed, label-channel matched',[k for k in keys if before[k]=='author_only' and after[k]=='matched']),('Matched in both',[k for k in keys if before[k]=='matched' and after[k]=='matched']),('Missed in both',[k for k in keys if before[k]=='author_only' and after[k]=='author_only'])]
        lfp=args.data_root/'Rat11'/session/(session+'.lfp');mm=np.memmap(lfp,dtype='<i2',mode='r').reshape(-1,166);fig,axes=plt.subplots(3,3,figsize=(15,10),layout='constrained');fig.suptitle(f'{session}: author-event examples · zero-based channels · 100–200 Hz',fontsize=14)
        for row,(kind,subset) in enumerate(subsets):
            pick=[subset[i] for i in np.linspace(0,len(subset)-1,min(3,len(subset)),dtype=int)] if subset else []
            for col,ax in enumerate(axes[row]):
                if col>=len(pick):ax.axis('off');continue
                key=pick[col];t=float(key[1]);center=round(t*1250);a=center-625;b=center+625
                if a<0 or b>len(mm):ax.axis('off');continue
                filtered=sosfiltfilt(sos,mm[a:b,channels].astype(float),axis=0);times=(np.arange(1250)-625)/1250;visible=(times>=-.15)&(times<=.15);scale=max(np.max(np.abs(filtered[visible])),1)
                for j,ch in enumerate(channels):ax.plot(times[visible]*1000,filtered[visible,j]/scale+2*j,label=f'ch {ch}'+(' reference' if ch==reference_ch else ''))
                ax.axvline(0,color='black',lw=.7,ls='--');ax.set_yticks([]);ax.set_title(f'{kind}\npeak {t:.3f} s',fontsize=9);ax.set_xlabel('Time from author peak (ms)');samples.append({'session':session,'epoch':key[0],'author_peak_s':t,'category':kind,'channels0':';'.join(map(str,channels)),'normalization':'one shared maximum amplitude within each event across channels','source_reference_status':before[key],'source_label_status':after[key]})
        axes[0,0].legend(fontsize=7,loc='upper right');pdf.savefig(fig);plt.close(fig)
    with (args.output/'waveform_samples.csv').open('w',newline='') as f:
        if samples:w=csv.DictWriter(f,fieldnames=samples[0]);w.writeheader();w.writerows(samples)
    meta={'created':datetime.now().astimezone().isoformat(),'runs':[str(x[0].resolve()) for x in runs],'comparison':'same reference artifact mask and detector parameters; per-channel baseline separately estimated','waveforms':'up to 3 evenly spaced author events per category, not random; 1-s window filtered for display; shared per-event scaling across channels; shown ±150ms','author_label':'hypothesis only, channel numbering not proven','code_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (args.output/'provenance.json').write_text(json.dumps(meta,indent=2)+'\n');print(args.output)
if __name__=='__main__':main()
