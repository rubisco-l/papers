#!/usr/bin/env python3
"""Compare verified off/candidate runs for one session and same baseline."""
import argparse,csv,datetime,hashlib,json
from pathlib import Path

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def key(r,field='peak_s'):return int(r['epoch']),round(float(r[field])*1250)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--off',required=True,type=Path);ap.add_argument('--candidate',required=True,type=Path);ap.add_argument('--output',required=True,type=Path);a=ap.parse_args();off,can=a.off,a.candidate
 va=json.loads((off/'verification.json').read_text());vb=json.loads((can/'verification.json').read_text());pa=json.loads((off/'detector_parameters.json').read_text());pb=json.loads((can/'detector_parameters.json').read_text());assert va['session']==vb['session'] and va['noise_mode']=='off' and vb['noise_mode']=='candidate'
 for k in ('fs','intervals','selected_channel0','jump_channel0','thresholds_sd','passband_hz','jump_threshold_adc_per_sample','padding_seconds'):assert pa[k]==pb[k],f'Inconsistent parameter: {k}'
 assert (off/'artifact_intervals.csv').read_bytes()==(can/'artifact_intervals.csv').read_bytes(),'Artifact masks differ'
 assert len(pa['diagnostics'])==len(pb['diagnostics']),'Different epoch counts'
 for x,y in zip(pa['diagnostics'],pb['diagnostics']):
  for k in ('baseline_mean_smoothed_power','baseline_sd_smoothed_power'):assert abs(x[k]-y[k])<=1e-8*max(1,abs(x[k])),'Baseline differs'
 base=read(off/'detected_events.csv');retained=read(can/'detected_events.csv');noise=[r for r in read(can/'noise_rejected_events.csv') if str(r['artifact_overlap']).lower() in ('false','0')];b={key(r) for r in base};c={key(r) for r in retained};n={key(r) for r in noise};assert len(b)==len(base) and len(c)==len(retained) and len(n)==len(noise) and not c&n and c|n==b,'Events do not partition reference'
 pairs=read(off/'author_comparison.csv');matched={key(r,'detected_peak_s') for r in pairs if r['status']=='matched'};summary={'session':va['session'],'candidate_channel0':json.loads((can/'run_metadata.json').read_text())['control_channel0'],'off':{k:va[k] for k in ('author_eligible','detected','matched','author_match_pct','detected_match_pct')},'candidate':{k:vb[k] for k in ('author_eligible','detected','matched','author_match_pct','detected_match_pct')},'removed':{'total':len(n),'previously_author_matched':len(n&matched),'previously_author_unmatched':len(n-matched)},'note':'each run matched author independently; removed status determined before control; author labels are reference, not ground truth','timestamp':datetime.datetime.now().astimezone().isoformat(),'inputs_sha256':{str(p.resolve()):sha(p) for p in [off/'verification.json',can/'verification.json',off/'detected_events.csv',can/'detected_events.csv',can/'noise_rejected_events.csv',off/'artifact_intervals.csv',Path(__file__)]}}
 a.output.mkdir(parents=True,exist_ok=False);(a.output/'noise_mode_comparison.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
