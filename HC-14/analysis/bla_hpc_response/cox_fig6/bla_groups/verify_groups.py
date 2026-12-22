"""Independent checks of labels, maps, equal-count draws, paired tests and provenance."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import csv
import hashlib
import os
import sys

import h5py
import numpy as np
from scipy.io import loadmat
from scipy.sparse import csr_matrix
from scipy.stats import rankdata, friedmanchisquare

OUT = Path(os.environ['HC14_GROUP_OUTPUT'])
REF = Path(os.environ['HC14_COX_OUTPUT'])
GROUPS = ['isolated', 'BLA_first', 'HPC_first']

def rows(path):
    """Read a CSV without numeric coercion of session names."""
    with path.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def same(a,b,atol=1e-8):
    """Check agreement while preserving undefined phase estimates."""
    np.testing.assert_allclose(a,b,atol=atol,rtol=1e-6,equal_nan=True)

def labels(b,h,key):
    """Brute-force the same-trial nearest signed difference on the acquisition clock."""
    values = {}
    for i,r in enumerate(h,1):
        if int(r['trial']):
            values.setdefault(r['trial'],[]).append((i,round(1250*float(r[key]))))
    for e in b:
        tick = round(1250*float(e[key]))
        near = [(abs(t-tick),t-tick,i) for i,t in values.get(e['trial'],[]) if abs(t-tick)<=62]
        if not near:
            yield 'isolated',np.nan,np.nan,0
        else:
            near.sort()
            dist,gap,i = near[0]
            if gap==0 or (len(near)>1 and near[1][0]==dist):
                yield 'ambiguous',np.nan,np.nan,len(near)
            else:
                yield 'BLA_first' if gap>0 else 'HPC_first',gap*.8,i,len(near)

def check_session(s,cache):
    """Check source classifications and without-replacement draws, optionally using LFP caches."""
    folder = REF/'events'/s
    src = rows(folder/'BLA_anchors.csv')
    h = rows(folder/'HPC_anchors.csv')
    e = rows(OUT/'events'/f'{s}.csv')
    ids = [i for i,r in enumerate(src,1) if int(r['accepted'])]
    assert ids==[int(x['event_id']) for x in e]
    b = [src[i-1] for i in ids]
    lab = list(labels(b,h,'envelope_peak_s'))
    alt = list(labels(b,h,'peak_s'))
    groups = np.array([x[0] for x in lab])
    assert [x[0] for x in alt]==[x['trough_group'] for x in e]
    assert list(groups)==[x['group'] for x in e]
    for i,col in enumerate(['lag_ms','hpc_id','neighbors'],1):
        same([x[i] for x in lab],[float(x[col]) for x in e])
    d = loadmat(OUT/'maps'/f'{s}.mat')
    n = np.array([(groups==g).sum() for g in GROUPS])
    same(n,d['N'].ravel())
    assert d['ambiguous'].item()==sum(groups=='ambiguous') and d['n_equal'].item()==min(n)
    W = []
    for g,name in enumerate(GROUPS):
        ix = d['draws'][:,:,g].astype(int).T-1
        assert ix.shape==(200,min(n)) and (groups[ix]==name).all()
        assert (np.diff(np.sort(ix,axis=1),axis=1)>0).all()
        W.append(csr_matrix((np.ones(ix.size)/min(n),(np.repeat(np.arange(200),min(n)),ix.ravel())),
                            shape=(200,len(e))))
        same(np.mean([float(x['power_low']) for x in e if x['group']==name]),
             d['power'][g][np.ix_((d['freq'].ravel()>=2)&(d['freq'].ravel()<=8),abs(d['tf_ms'].ravel())<=100)].mean())
    if cache:
        check_signals(s,b,d,W,groups)
    print('PASS',s,n.tolist(),'ties',len(b)-n.sum(),flush=True)

def check_signals(s,b,d,weights,groups):
    """Re-extract all ERP trials and sample TF slices directly from the prepared signals."""
    with h5py.File(OUT/'_work'/f'{s}.mat') as f:
        x = f['c/lfp'][0].astype(float)
        pos,clock,count = [f['c/'+key][:].flatten().astype(int) for key in ('pos','first','count')]
    tr = np.array([int(e['trial'])-1 for e in b])
    off = np.array([int(e['clock_sample']) for e in b])-clock[tr]
    at = pos[tr]-1+off
    erp = x[at[:,None]+np.arange(-750,751)]
    erp -= erp.mean(1,keepdims=True)
    for g,w in enumerate(weights):
        same(d['erp'][g],erp[groups==GROUPS[g]].mean(0))
        sample = w@erp
        same(d['erp_equal'][g],sample.mean(0))
        same(d['erp_rms'].ravel()[g],np.sqrt((sample[:,650:851]**2).mean(1)).mean())
    lengths = (count+3)//4
    wave = np.memmap(OUT/'_work'/f'{s}_morlet_HPC.bin',mode='r',dtype='<f4',shape=(50,2,lengths.sum()))
    tf = np.r_[0,lengths.cumsum()[:-1]][tr]+(off+2)//4
    ix = tf[:,None]+np.arange(-187,188)
    for k in [0,15,20,45,49]:
        z = wave[k,0].astype(float)+1j*wave[k,1]
        power = abs(z)**2
        power = ((power-power.mean())/power.std(ddof=1))[ix]
        phase = np.exp(1j*np.angle(z[ix]))
        for g,w in enumerate(weights):
            use = groups==GROUPS[g]
            same(d['power'][g,k],power[use].mean(0),3e-6)
            same(d['power_equal'][g,k],(w@power).mean(0),3e-6)
            if use.sum()>1:
                same(d['itpc'][g,k],abs(phase[use].mean(0)),3e-6)
            else:
                assert np.isnan(d['itpc'][g,k]).all()
            if d['n_equal'].item()>1:
                same(d['itpc_equal'][g,k],abs(w@phase).mean(0),3e-6)
            else:
                assert np.isnan(d['itpc_equal'][g,k]).all()

def friedman(x):
    """Compute the exact rank null using a dictionary of attainable rank sums."""
    ranks = np.rint(2*(rankdata(x,axis=1)-2)).astype(int)
    obs = int((ranks.sum(0)**2).sum())
    states = Counter({(0,0):1})
    for row in ranks:
        new = Counter()
        for (u,v),n in states.items():
            for i,j,_ in permutations(row):
                new[u+i,v+j] += n
        states = new
    mass = sum(n for (i,j),n in states.items() if i*i+j*j+(i+j)**2>=obs)
    return mass/sum(states.values())

def check_stats():
    """Verify every summary test against the map-derived readouts and all source hashes."""
    metrics = rows(OUT/'session_metrics.csv')
    for file in ['input_sha256.csv','stats_sha256.csv']:
        for r in rows(OUT/file):
            assert hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['sha256'],r['path']
    for s in sorted({r['session'] for r in metrics}):
        d = loadmat(OUT/'maps'/f'{s}.mat')
        f,t = d['freq'].ravel(),d['tf_ms'].ravel()
        for r in [x for x in metrics if x['session']==s]:
            g=GROUPS.index(r['group'])
            same(float(r['erp_rms']),d['erp_rms'].ravel()[g])
            same(float(r['erp_mean_all']),d['erp'][g,650:851].mean())
            assert int(r['primary'])==(min(d['N'].ravel())>=10)
            for tag,mask in [('low',(f>=2)&(f<=8)),('high',f>=100)]:
                for field,key in [('power','power_equal'),('itpc','itpc_equal'),('ppc','ppc'),
                                  ('power_all','power'),('itpc_all','itpc')]:
                    same(float(r[field+'_'+tag]),d[key][g][np.ix_(mask,abs(t)<=100)].mean())
            post,pre=[d['power_equal'][g][np.ix_(f>=100,(t*i>0)&(t*i<=50))].mean() for i in [1,-1]]
            same(float(r['high_post_pre']),post-pre)
    for file in ['omnibus','pairwise']:
        allrows = rows(OUT/(file+'.csv'))
        families = {}
        for r in allrows:
            sel=r['subset']
            keep = [x for x in metrics if int(x['n_equal'])>=dict(all=1,min2=2,min5=5,min20=20).get(sel,10)
                    and (sel!='unflagged' or not int(x['flagged']))]
            blocks = sorted({x[r['unit']] for x in keep})
            x=np.array([[np.mean([float(v[r['metric']]) for v in keep
                                 if v[r['unit']]==k and v['group']==g]) for g in GROUPS] for k in blocks])
            assert len(x)==int(r['n'])
            if file=='omnibus':
                p=friedman(x)
                same(float(r["Q"]),friedmanchisquare(*x.T).statistic)
                assert 0<=float(r["Q"])<=2*len(x)+1e-10
            else:
                diff=x[:,GROUPS.index(r['first'])]-x[:,GROUPS.index(r['second'])]
                same(diff.mean(),float(r['mean_diff']))
                dist=np.array([0.])
                for v in diff:
                    dist=np.r_[dist-v,dist+v]
                p=np.mean(abs(dist)>=abs(diff.sum())-1e-12)
            same(float(r['p']),p)
            families.setdefault((sel,r['unit'],r['family']),[]).append((p,float(r['holm'])))
        for family in families.values():
            v=np.array(sorted(family))
            same(v[:,1],np.minimum(1,np.maximum.accumulate(v[:,0]*np.arange(len(v),0,-1))))
        print('PASS',file,len(allrows),'tests and Holm adjustments')

if __name__=='__main__':
    if '--stats' not in sys.argv:
        for session in sorted(r['session'] for r in rows(REF/'cohort.csv')):
            check_session(session,'--cache' in sys.argv)
    if '--cache' not in sys.argv:
        check_stats()
