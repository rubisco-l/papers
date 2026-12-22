#!/usr/bin/env python3
"""Independent audit of merged rows and descriptive summaries (NumPy)."""
import argparse,csv
from pathlib import Path
import numpy as np

def read(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--new-run',type=Path,required=True);p.add_argument('--old-run',type=Path,required=True);a=p.parse_args();source=read(a.new_run/'comparison.csv')+read(a.old_run/'comparison.csv');merged=read(a.run/'comparison_all_scopes.csv');sleep=read(a.run/'session_table.csv');stats=read(a.run/'method_summary.csv');ratstats=read(a.run/'animal_summary.csv');key=lambda r:(r['session'],r['condition'],r['scope']);assert len(source)==len(merged)==81 and len({key(r) for r in source})==81;src={key(r):r for r in source}
    for row in merged:
        ref=src[key(row)]
        for name in ('channel0','author_events','detected_events','matched','maximum_cardinality'):assert int(row[name])==int(ref[name])
        for name in ('author_match_pct','detected_match_pct','f1'):assert np.isclose(float(row[name]),float(ref[name]),rtol=0,atol=1e-9,equal_nan=True)
    assert len(sleep)==27 and {key(x) for x in sleep}=={key(x) for x in source if x['scope']=='sleep'}
    for row in stats:
        q=[x for x in sleep if x['condition']==row['condition']];assert len(q)==9 and int(row['sessions'])==9
        for prefix in ('author','detected'):
            v=np.array([float(x[f'{prefix}_match_pct']) for x in q]);v=v[np.isfinite(v)];vsort=np.quantile(v,[.25,.5,.75],method='hazen');expected={'n':len(v),'mean_pct':np.mean(v),'sd_pct':np.std(v,ddof=1),'q1_pct':vsort[0],'median_pct':vsort[1],'q3_pct':vsort[2],'min_pct':min(v),'max_pct':max(v)}
            for name,value in expected.items():assert np.isclose(float(row[f'{prefix}_{name}']),value,rtol=0,atol=1e-9),(row['condition'],prefix,name,row[f'{prefix}_{name}'],value)
    assert len(ratstats)==9
    for row in ratstats:
        q=[x for x in sleep if x['condition']==row['condition'] and x['session'].startswith(row['rat'])];assert len(q)==3
        for pre in ('author','detected'):assert np.isclose(float(row[f'{pre}_mean_pct']),np.nanmean([float(x[f'{pre}_match_pct']) for x in q]),rtol=0,atol=1e-9)
    assert (a.run/'three_baselines_boxplots.png').is_file();print('PASS: 81 merged rows, 27 session conditions, 3 method summaries, 9 rat summaries, and boxplot output')
if __name__=='__main__':main()
