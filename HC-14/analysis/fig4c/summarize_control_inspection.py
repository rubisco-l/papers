#!/usr/bin/env python3
"""Summarize the sampled waveform QC and matched-event impact of controls."""
import argparse,csv,json
from pathlib import Path
import numpy as np

def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
 p=argparse.ArgumentParser();p.add_argument('--inspection',type=Path,required=True);p.add_argument('--audit',type=Path,required=True);p.add_argument('--control',type=Path,required=True);p.add_argument('--author',type=Path,required=True);a=p.parse_args();base=np.array([float(x['peak_s']) for x in read(a.audit/'ch7_median_minute_events.csv')]);auth=[]
 for line in a.author.read_text().splitlines():
  x=line.split();t=float(x[0])/1000
  if x[2]=='peak' and 13492.6<=t<24156.8:auth.append(t)
 edges=[]
 for i,t in enumerate(auth):
  for j in range(np.searchsorted(base,t-.05),np.searchsorted(base,t+.05,side='right')):edges.append((abs(base[j]-t),i,j))
 ai=set();di=set()
 for _,i,j in sorted(edges):
  if i not in ai and j not in di:ai.add(i);di.add(j)
 meta=json.loads((a.inspection/'provenance.json').read_text());control={}
 for ch in (48,57):
  rejected=np.array([float(x['peak_s']) for x in read(a.control/f'ch7_noise{ch}_rejected.csv')]);ix=np.searchsorted(base,rejected);assert np.all(ix<len(base)) and np.allclose(base[ix],rejected,atol=1e-9,rtol=0)
  nmatch=sum(int(j in di) for j in ix);control[str(ch)]={'rejected_total':len(ix),'rejected_previously_author_matched':nmatch,'rejected_previously_author_unmatched':len(ix)-nmatch,'retained_author_matched':len(di)-nmatch,'retained_author_unmatched':len(base)-len(di)-(len(ix)-nmatch),'sampled_five_high_power_transient_peak_near_rejected_event_100ms':[bool(np.any(np.abs(rejected-t)<.1)) for t in meta['high_sd_peak_times_s']]}
 qc=read(a.inspection/'channel_qc_windows.csv');metrics=read(a.inspection/'waveform_metrics.csv'); channels={}
 for ch in (48,57,49,56,50,54,52,53):
  q=[r for r in qc if int(r['channel0'])==ch];channels[str(ch)]={'median_raw_rms_adc':float(np.median([float(r['raw_rms_adc']) for r in q])),'median_ripple_rms_adc':float(np.median([float(r['ripple_rms_adc']) for r in q])),'clipped_samples_in_18_windows':sum(int(r['clip_samples']) for r in q)}
 ratios={}
 for kind in ('transient','unmatched','matched'):
  m=[r for r in metrics if r['kind']==kind];times=sorted({float(r['time_s']) for r in m}); vals=[]
  for t in times:
   d={int(r['channel0']):float(r['ripple_rms_center_adc']) for r in m if float(r['time_s'])==t};vals.append(d[57]/d[7])
  ratios[kind]={'sample_count':len(vals),'median_ch57_to_ch7_ripple_rms_ratio':float(np.median(vals))}
 out={'matching_fixed_before_control':'50 ms, greedy nearest peak; no reassignment after removing events','before_control_detected':len(base),'before_control_author_matched':len(di),'before_control_author_unmatched':len(base)-len(di),'controls':control,'sampled_bla_channel_qc':channels,'sampled_ch57_ch7_ratios':ratios,'limits':['waveform samples are not random and small; not prevalence estimates','control is BLA and may suppress genuine BLA-related high-frequency activity','negative results do not prove absence of artifacts','no unambiguous author control channel established']}
 (a.control/'control_summary.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
