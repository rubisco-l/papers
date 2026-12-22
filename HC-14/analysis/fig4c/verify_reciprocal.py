#!/usr/bin/env python3
"""Independent Python cross-check of MATLAB reciprocal event and spike counts."""
import argparse,csv,json,xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
from scipy.stats import poisson
from recompute_modulation import merge,subtract,contains
ROOT=Path(__file__).resolve().parents[2]
def read(p):
    with p.open() as f:return list(csv.DictReader(f))
def same(a,b,iv):
    i=np.searchsorted(iv[:,0],a,side='right')-1;j=np.searchsorted(iv[:,0],b-1e-9,side='right')-1
    return (i>=0)&(i==j)&(b<=iv[np.maximum(i,0),1]+1e-9)
def main():
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--data-root',type=Path,required=True);p.add_argument('--events',type=Path,required=True);p.add_argument('--extra-manifest',type=Path);p.add_argument('--extra-events',type=Path);p.add_argument('--scope',choices=['nrem','rem','sleep','recording'],default='nrem');p.add_argument('--manifest',type=Path,default=ROOT/'analysis/ripple_detection/session_manifest.csv');a=p.parse_args()
    cells=read(a.run/'cells.csv');sessions=read(a.run/'sessions.csv');manifest={r['session']:(r,a.events) for r in read(a.manifest)};checks=[]
    if bool(a.extra_manifest)!=bool(a.extra_events):raise ValueError('Provide both extension arguments')
    if a.extra_manifest:
        for r in read(a.extra_manifest):
            if r['bla_shanks']!='unavailable' and r['hpc_shanks']!='unavailable':
                if r['session'] in manifest:raise ValueError('Duplicate session')
                manifest[r['session']]=(r,a.extra_events)
    for s in sessions:
        name=s['session'];anchor=s['anchor'];m,events=manifest[name];stem=a.data_root/m['rat']/name/name;state=Path(m['states_file']);state=state if state.is_absolute() else ROOT/state
        nrem=merge((float(r['start_s']),float(r['end_s'])) for r in read(state) if int(r['buz_state']) in ({'nrem':(3,), 'rem':(5,), 'sleep':(3,5)}[a.scope])) if a.scope!='recording' else None
        lines=Path(str(stem)+'.cat.evt').read_text().splitlines(); sleep=merge((float(lines[i].split()[0])/1000,float(lines[i+1].split()[0])/1000) for i in range(0,len(lines),2) if lines[i].split()[-1].endswith('sleep'))
        nrem=merge((max(x,u),min(y,v)) for x,y in nrem for u,v in sleep if min(y,v)>max(x,u)) if a.scope!='recording' else sleep;masks=[]
        for region in ('BLA','HPC'):
            masks += [(float(x['start_s']),float(x['stop_s'])) for x in read(events/name/f'{region}_artifact_intervals.csv')]
        clean=subtract(nrem,merge(masks));er=read(events/name/f'{anchor}_epoch_events.csv');ev=np.array([[float(x[k]) for k in ('start_s','peak_s','stop_s')] for x in er]).reshape(-1,3);ev=ev[same(ev[:,0],ev[:,2],clean)]
        rip=merge(ev[:,[0,2]]);base=subtract(clean,merge((x-.1,y+.1) for x,_,y in ev));tb=np.diff(base,axis=1).sum();tr=np.diff(rip,axis=1).sum()
        assert len(ev)==int(s['events']) and np.isclose(tb,float(s['baseline_seconds']),rtol=0,atol=1e-6) and np.isclose(tr,float(s['event_seconds']),rtol=0,atol=1e-6)
        group=[r for r in cells if r['session']==name and r['anchor']==anchor];assert len(group)==int(s['cells'])
        # First and last selected cell independently re-counted from original spikes.
        for r in (group[0],group[-1]):
            sh=int(r['shank']);res=np.loadtxt(str(stem)+f'.res.{sh}',dtype=np.int64,ndmin=1);clu=np.loadtxt(str(stem)+f'.clu.{sh}',dtype=np.int64,ndmin=1)[1:];fs=float(ET.parse(str(stem)+'.xml').findtext('./acquisitionSystem/samplingRate'));sp=res[clu==int(r['cluster'])]/fs
            assert int(contains(sp,base).sum())==int(r['baseline_spikes']) and int(contains(sp,rip).sum())==int(r['event_spikes'])
        checks.append({'session':name,'anchor':anchor,'events':len(ev),'cells_checked':2})
    for r in cells:
        nb=int(r['baseline_spikes']);nr=int(r['event_spikes']);s=next(q for q in sessions if q['session']==r['session'] and q['anchor']==r['anchor'])
        if nb and nr:
            mu=nb/float(s['baseline_seconds'])*float(s['event_seconds']);pi=poisson.sf(nr-1,mu);pd=poisson.cdf(nr,mu)
            assert np.isclose(pi,float(r['p_increase']),rtol=1e-7,atol=1e-12) and np.isclose(pd,float(r['p_decrease']),rtol=1e-7,atol=1e-12)
            label='up' if pi<.0005 else 'down' if pd<.0005 else 'none';assert label==r['classification']
        else:assert r['classification']=='untestable'
    result={'status':'passed','scope':a.scope,'session_direction_checks':checks,'total_cells_p_value_checked':len(cells),'note':'Two independently recounted cells per session and direction; all classifications and Poisson p-values checked.'}
    (a.run/'independent_verification.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'status':'passed','session_directions':len(checks),'sampled_cell_recounts':2*len(checks),'cell_p_values':len(cells)}))
if __name__=='__main__':main()
