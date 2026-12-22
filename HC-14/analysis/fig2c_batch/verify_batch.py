#!/usr/bin/env python3
"""Independently verify author matching and binwise spike counts for batch."""
import argparse, csv
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.io import loadmat

p=argparse.ArgumentParser();p.add_argument('run',type=Path);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--info-root',type=Path,required=True);args=p.parse_args()
with (args.run/'all_computed_cells.csv').open() as f: rows=list(csv.DictReader(f))
assert len({(r['rat'],r['session_index'],r['shank'],r['cluster']) for r in rows})==len(rows)
with (args.run/'session_status.csv').open() as f: status=list(csv.DictReader(f))
groups=defaultdict(list)
for r in rows: groups[(int(r['rat']),r['session_name'],int(r['shank']))].append(r)
for (rat,session,shank),cells in groups.items():
 info=args.info_root/f'Rat{rat:02d}-Info'; ref=loadmat(info/f'Rat{rat:02d}-StatesFR.mat')['StatesFR']; typ=loadmat(info/f'Rat{rat:02d}-SpikeParameters.mat')['SpikeParameters']
 base=args.data_root/f'Rat{rat:02d}'/session/session;t=np.loadtxt(str(base)+f'.res.{shank}',dtype=np.int64);c=np.loadtxt(str(base)+f'.clu.{shank}',dtype=np.int32)[1:]
 assert len(t)==len(c) and np.all(np.diff(t)>=0)
 with (args.run/'sessions'/session/'states_1s.csv').open() as f: states=list(csv.DictReader(f))
 for row in cells:
  si=int(row['session_index']);cl=int(row['cluster']);ix=(ref[:,1]==si)&(ref[:,2]==shank)&(ref[:,3]==cl);iy=(typ[:,0]==si)&(typ[:,1]==shank)&(typ[:,2]==cl);assert ix.sum()==iy.sum()==1
  assert int(typ[iy,-1][0])==int(float(row['cell_type']))
  assert np.allclose(ref[ix,5:8][0],[float(row['author_rem_hz']),float(row['author_nrem_hz']),float(row['author_wake_hz'])])
  spikes=t[c==cl]
  for state,cc,rr in [('1','wake_spikes','wake_hz'),('3','nrem_spikes','nrem_hz'),('5','rem_spikes','rem_hz')]:
   starts=np.rint(np.array([float(s['start_s']) for s in states if s['buz_state']==state])*20000).astype(np.int64)
   count=int((np.searchsorted(spikes,starts+20000)-np.searchsorted(spikes,starts)).sum());assert count==int(row[cc]);assert np.isclose(count/len(starts),float(row[rr]))
 print(f'verified {session} shank {shank}: {len(cells)} cells')
print(f'PASS: {len(rows)} unique cells; 3 spike counts and author classification per cell')
