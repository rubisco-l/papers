#!/usr/bin/env python3
"""Independently validate the MATLAB paired detector summary."""
import argparse,csv
from pathlib import Path
import numpy as np

def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--buz-new',type=Path,required=True);p.add_argument('--buz-old',type=Path,required=True);p.add_argument('--fma-new',type=Path,required=True);p.add_argument('--fma-old',type=Path,required=True);a=p.parse_args();read_pair=lambda x,y,name:read(x/name)+read(y/name);key=lambda r:(r['session'],r['condition'],r['scope']);B={key(r):r for r in read_pair(a.buz_new,a.buz_old,'comparison.csv')};F={key(r):r for r in read_pair(a.fma_new,a.fma_old,'comparison.csv')};P={key(r):r for r in read_pair(a.buz_new,a.buz_old,'detector_overlap.csv')};rows=read(a.run/'comparison_all_scopes.csv');sleep=read(a.run/'session_table.csv');stats=read(a.run/'method_summary.csv');deltas=read(a.run/'paired_differences.csv');ratstats=read(a.run/'animal_summary.csv');assert len(B)==len(F)==len(P)==len(rows)==81 and len(sleep)==27 and {key(r) for r in rows}==B.keys()==F.keys()==P.keys()
    for r in rows:
        k=key(r);b=B[k];f=F[k];z=P[k];assert int(r['author_events'])==int(b['author_events'])==int(f['author_events']);assert int(r['channel0'])==int(b['channel0'])==int(f['channel0'])
        for pre,src in [('buz',b),('fma',f)]:
            for dest,orig in [('detected','detected_events'),('author_matched','matched')]:assert int(r[f'{pre}_{dest}'])==int(src[orig])
            for metric in ('author_match_pct','detected_match_pct','f1'):assert np.isclose(float(r[f'{pre}_{metric}']),float(src[metric]),rtol=0,atol=1e-9,equal_nan=True)
        assert int(r['detector_shared'])==int(z['matched_between_detectors'])
        for pre in ('fma','buz'):
            denom=int(r[f'{pre}_detected']);expected=100*int(r['detector_shared'])/denom if denom else np.nan;assert np.isclose(float(r[f'{pre}_shared_pct']),expected,rtol=0,atol=1e-9,equal_nan=True)
        for metric in ('author','detected'):assert np.isclose(float(r[f'delta_{metric}_pp']),float(r[f'buz_{metric}_match_pct'])-float(r[f'fma_{metric}_match_pct']),rtol=0,atol=1e-9,equal_nan=True)
    assert {key(r) for r in sleep}=={key(r) for r in rows if r['scope']=='sleep'}
    for r in stats:
        q=[z for z in sleep if z['condition']==r['condition']];assert len(q)==9
        for metric in ('author','detected'):
            v=np.array([float(z[f"{r['detector']}_{metric}_match_pct"]) for z in q]);v=v[np.isfinite(v)];qt=np.quantile(v,[.25,.5,.75],method='hazen');expected={'n':len(v),'mean_pct':np.mean(v),'sd_pct':np.std(v,ddof=1),'q1_pct':qt[0],'median_pct':qt[1],'q3_pct':qt[2]}
            for field,val in expected.items():assert np.isclose(float(r[f'{metric}_{field}']),val,rtol=0,atol=1e-9),(r,metric,field)
    assert len(stats)==6 and len(deltas)==3 and len(ratstats)==9
    for r in deltas:
        q=[z for z in sleep if z['condition']==r['condition']]
        for metric in ('author','detected'):
            v=np.array([float(z[f'delta_{metric}_pp']) for z in q]);v=v[np.isfinite(v)];values={'n':len(v),'mean_delta_pp':np.mean(v),'median_delta_pp':np.median(v),'min_delta_pp':min(v),'max_delta_pp':max(v)}
            for field,val in values.items():assert np.isclose(float(r[f'{metric}_{field}']),val,rtol=0,atol=1e-9)
    for r in ratstats:
        q=[z for z in sleep if z['condition']==r['condition'] and z['session'].startswith(r['rat'])];assert len(q)==int(r['sessions'])==3
        for pre in ('fma','buz'):
            for metric in ('author','detected'):assert np.isclose(float(r[f'{pre}_{metric}_mean_pct']),np.nanmean([float(z[f'{pre}_{metric}_match_pct']) for z in q]),rtol=0,atol=1e-9)
    assert (a.run/'paired_detectors.png').is_file();print('PASS: 81 paired detector rows, 27 session rows, 6 detector/method summaries, and paired differences')
if __name__=='__main__':main()
