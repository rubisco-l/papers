"""Independently verify saved event phases, isolation, shifts, and MATLAB tables."""
import csv
import sys
import hashlib
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from scipy.signal import butter, filtfilt, hilbert
from scipy.stats import false_discovery_control

root, ref = map(Path,sys.argv[1:3])
bands = ['0.5-1.5','1.5-4','4-8','2-8']
groups = ['all','isolated']

def read(file):
    """Read a CSV as dictionaries."""
    with file.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def eq(a,b,tol=1e-9):
    """Check real or complex scalars and arrays."""
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)

def deep_check(s,d,grid,b,h,iso):
    """Independently reconstruct BLA-event and shifted Hilbert phases from LFP."""
    import h5py
    with h5py.File(root/'_work'/(s+'.mat')) as f:
        lfp=f['c/lfp'][0,:].astype(float)
    start=np.array([int(x['compressed_first'])-1 for x in grid])
    first=np.array([int(x['clock_first']) for x in grid])
    n=np.array([int(x['samples']) for x in grid])
    trials=np.array([int(x['trial'])-1 for x in b])
    ticks=np.array([round(float(x['envelope_peak_s'])*1250) for x in b])
    epoch=np.array([int(x['epoch']) for x in b])
    old=loadmat(ref/'circular_shift/events'/s/'surrogate_samples.mat',simplify_cells=True)['plans'][0]
    domain=[]
    for group in range(2):
        ids=np.atleast_1d(d['ids'][group])-1
        ix=np.empty((len(ids),4),int)
        for e in np.unique(epoch[ids]):
            at=np.flatnonzero(epoch[ids]==e)
            u=[]; v=[]
            for j in np.flatnonzero(old['trial_epoch']==e):
                # Integer 1250 Hz ticks with a 3 s guard on the 1 kHz grid.
                native=np.arange(3750,int(np.ceil((n[j]-3000-.5)*1.25)))
                origin=int(round(first[j]*1.25))
                if group:
                    ok=np.ones(len(native),bool)
                    for a in h.get(j+1,[]):
                        k=a-origin-3750
                        if k+62>=0 and k-62<len(ok):
                            ok[max(0,k-62):k+63]=False
                    native=native[ok]
                u.append(native+origin)
                v.append(start[j]+np.rint(native*.8).astype(int))
            times=np.concatenate(u)
            dest=np.concatenate(v)
            pos=np.searchsorted(times,ticks[ids[at]])
            eq(times[pos],ticks[ids[at]])
            offsets=np.atleast_2d(d['offsets'][group])[e-1]
            eq(len(times),np.atleast_1d(d['lengths'][group])[e-1])
            assert min(offsets)>=37500 and max(offsets)<=len(times)-37500
            ix[at]=dest[(pos[:,None]+np.r_[0,offsets[[0,317,-1]]])%len(times)]
        domain.append(ix)
    for k,name in enumerate(bands):
        sos=butter(3,list(map(float,name.split('-'))),btype='bandpass',output='sos',fs=1000)
        phi=np.full(len(lfp),np.nan)
        for j in np.flatnonzero(n>6000):
            sl=slice(start[j],start[j]+n[j])
            raw=np.pad(lfp[sl],6000,mode='reflect')
            # MATLAB applies each section forward and backward with a common pad.
            for part in sos:
                raw=filtfilt(part[:3],part[3:],raw,padlen=18)
            phi[sl]=np.angle(hilbert(raw)[6000:-6000])
        eq(np.exp(1j*phi[domain[0][:,0]]),np.exp(1j*np.deg2rad(d['degrees'][:,k])),2e-6)
        for g,ix in enumerate(domain):
            eq(np.exp(1j*phi[ix]).mean(0),d['vec'][g,k,[0,1,318,-1]],2e-7)
    print('PASS independent filters and rotations',s,flush=True)

def check_session(s,deep=False):
    """Compare the saved cohort to the two source anchor tables."""
    d=loadmat(root/'sessions'/(s+'.mat'),simplify_cells=True)['D']
    folder=ref/'events'/s
    grid=read(folder/'trial_grid.csv')
    b=[r for r in read(folder/'BLA_anchors.csv') if r['accepted']=='1']
    h={}
    for r in read(folder/'HPC_anchors.csv'):
        if int(r['trial'])>0:
            h.setdefault(int(r['trial']),[]).append(round(float(r['envelope_peak_s'])*1250))
    iso=[]; keep=[]
    for x in b:
        j=int(x['trial'])
        a=round(float(x['envelope_peak_s'])*1250)
        iso.append(all(abs(a-v)>62 for v in h.get(j,[])))
        off=int(x['clock_sample'])-int(grid[j-1]['clock_first'])
        keep.append(3000<=off<int(grid[j-1]['samples'])-3000)
    iso=np.array(iso); keep=np.array(keep)
    assert len(b)==d['events'] and iso.sum()==d['isolated']
    eq(iso[keep],d['isolated_phase'])
    eq(np.array([float(r['envelope_peak_s']) for r in b])[keep],d['peak_s'])
    for g,mask in enumerate([keep,keep&iso]):
        eq(np.flatnonzero(mask)+1,d['ids'][g])
        a=d['degrees'][mask[keep]]
        eq(np.exp(1j*np.deg2rad(a)).mean(0),d['vec'][g,:,0])
        eq([np.histogram(x,np.arange(0,361,20))[0] for x in a.T],d['hist'][g])
        eq(d['null_hist'][g].sum(1),mask.sum())
        eq(d['exposure'][g].sum(1),1)
    if deep: deep_check(s,d,grid,b,h,iso)
    return d

def audit():
    """Recompute all session and equal-animal probabilities and BH corrections."""
    cohort=sorted(read(ref/'cohort.csv'),key=lambda x:x['session'])
    names=[x['session'] for x in cohort]
    assert len(names)==29
    rats=np.array([s[:5] for s in names])
    ok=np.array([x['sleep_qc_flag']=='0' for x in cohort])
    sizes=read(root/'coverage.csv')
    assert [x['session'] for x in sizes]==names
    ds=[check_session(s, s in ('Rat08-20130708','Rat10-20140627','Rat11-20150321')
                      and (root/'_work'/(s+'.mat')).exists()) for s in names]
    print('PASS 29 session anchors, isolated masks and phase vectors')
    previous={x['session']:x for x in read(ref/'metrics.csv')
              if x['model']=='shift' and x['direction']=='BLA_to_HPC'}
    stim=np.array([x['tf'] for x in ds])
    vec=np.array([x['vec'] for x in ds])
    assert stim.shape[-1]==vec.shape[-1]==10001
    for k,measure in enumerate(['power_spw_delta','itpc_spw_delta']):
        eq(stim[:,0,k,0]-stim[:,0,k,1:].mean(1),[float(previous[s][measure]) for s in names],1e-6)
    print('PASS all original Cox low-frequency ROI differences')
    for table in ['session_stats','group_stats']:
        data=read(root/(table+'.csv'))
        assert len(data)==(348 if table=='session_stats' else 100)
        families={}
        for row in data:
            g=groups.index(row['group'])
            key=row['metric']
            phase=key in ['MRL','common_phase']
            if phase:
                x=vec[:,g,bands.index(row['band'])]
                x=abs(x) if key=='MRL' else x-x.mean(1,keepdims=True)
            else:
                x=stim[:,g,['power','ITPC'].index(key)]
            scope=row.get('scope','session')
            if scope=='session':
                y=x[names.index(row['session'])]
            else:
                sel=ok if scope=='qc_pass' else (rats==scope if scope.startswith('Rat') else np.ones(len(names),bool))
                y=np.mean([x[sel&(rats==r)].mean(0) for r in np.unique(rats[sel])],0)
                if key=='common_phase':
                    eq(np.angle(y[0],deg=True)%360,float(row['preferred_deg']))
                    y=abs(y)
            eq(y[0],float(row['observed']))
            eq(y[0]-y[1:].mean(),float(row['delta']))
            eq((1+sum(y[1:]>=y[0]))/len(y),float(row['p']))
            families.setdefault((scope,phase),[]).append(row)
        for family in families.values():
            eq(false_discovery_control([float(r['p']) for r in family]),[float(r['q']) for r in family])
        print('PASS',table,len(data),'rows and FDR')
    for label in ['input','stats']:
        files=read(root/(label+'_sha256.csv'))
        for r in files:
            assert hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['sha256'],r['path']
        print('PASS',label,len(files),'source hashes')

if __name__=='__main__':
    if len(sys.argv)>3: check_session(sys.argv[3],True)
    else: audit()
