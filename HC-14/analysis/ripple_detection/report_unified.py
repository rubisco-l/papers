#!/usr/bin/env python3
"""Render self-contained Markdown tables for unified ripple runs."""
import argparse,csv
from pathlib import Path

def rows(p):
 with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
 p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);a=p.parse_args();lines=['# HPC and BLA unified detection','', 'BLA events are exploratory. Both regions use all unskipped contacts of mapped shanks; select by 140–180 Hz RMS mean/median score in first sleep central 120 s. Regional independent common-jump masks; same-shank pairs are not independent. State durations include masked time. Auto scoring unvalidated.','', 'Events are assigned by negative filtered trough time; full recording sleep epochs may contain wake. The two baseline definitions are methodological sensitivity conditions, not validated alternatives.','']
 for b in ('epoch','sleep'):
  lines += [f'## Baseline: {b}','','Epoch = entire sleep recording interval outside mask; sleep = REM+NREM outside mask.','']
  for stage in ('sleep','rem','nrem'):
   lines += [f'### {stage.upper()}','','| Session | Duration h | HPC channel | HPC events | HPC events/h | BLA channel | BLA events | BLA events/h |','|---|---:|---:|---:|---:|---:|---:|---:|']
   for x in rows(a.run/(b+'_'+stage+'_summary.csv')):lines.append(f"| {x['session']} | {float(x['duration_hours']):.2f} | {x['hpc_channel0']} | {int(x['hpc_events']):,} | {float(x['hpc_events_per_hour']):.1f} | {x['bla_channel0']} | {int(x['bla_events']):,} | {float(x['bla_events_per_hour']):.1f} |")
   lines.append('')
 lines += ['## HPC author event comparison','','Within sleep recording epochs including Wake, minus the new HPC mask; one-to-one closest trough/author peak <= 50 ms. Author events are reference labels, not ground truth.','', '| Session | Baseline | Author eligible | New events | Matched | Author match % | New event match % |','|---|---|---:|---:|---:|---:|---:|']
 for x in rows(a.run/'author_hpc_comparison.csv'):lines.append(f"| {x['session']} | {x['baseline']} | {x['author_eligible']} | {x['detected']} | {x['matched_greedy_50ms']} | {float(x['author_match_pct']):.1f} | {float(x['detected_match_pct']):.1f} |")
 (a.run/'report.md').write_text('\n'.join(lines)+'\n');print('Wrote',a.run/'report.md')
if __name__=='__main__':main()
