"""Check all eligible grid samples, rotation constraints and original PETH."""
from pathlib import Path
import csv
import numpy as np
from scipy.io import loadmat
from scipy.stats import rankdata
out=Path('result/bla_hpc_response/interneuron_peth_shuffle')
src=out.parent/'session18_20261214_01'
def read(f):
    with f.open() as stream:
        return list(csv.DictReader(stream))
def rank_p(x):
    v=x[abs(x)>1e-12]
    r=rankdata(np.round(abs(v),12))*2
    d=np.ones(1)
    for k in r.astype(int):
        d=(np.pad(d,(k,0))+np.pad(d,(0,k)))/2
    return d[abs(2*np.arange(len(d))-len(d)+1)>=abs(r@np.sign(v))].sum()
rows=read(out/'baseline.csv')
for row in rows:
    s=row['level']
    data=loadmat(out/(s+'.mat'),simplify_cells=True)
    fs=data['fs']
    h=np.rint([float(r['peak_s'])*fs for r in read(src/'inputs'/s/'HPC_epoch_events.csv')]).astype(int)
    root=src/'matched/sessions'/s
    real=sorted(round(float(r['bla_s'])*fs) for r in read(root/'event_pairs.csv') if r['group']=='1' and np.isfinite(float(r['pseudo_s'])))
    ref=[float(r['int_actual_hz_per_unit'])-float(r['int_pseudo_hz_per_unit']) for r in read(root/'spike_swr_curves.csv') if r['group']=='isolated' and abs(float(r['lag_ms']))<50]
    assert len(ref)==10 and abs(np.mean(ref)-float(row['int_difference_hz_per_unit']))<1e-9
    for m in (1,2):
        found=[]
        for z in data['plan']:
            if z['mode']!=m: continue
            g=z['grid'].astype(int)
            sh=z['shift']; assert len(sh)==10000 and min(sh.min(),len(g)-sh.max())>=30*fs
            found.extend(g[np.atleast_1d(z['pos']).astype(int)-1])
            if m==1:
                j=np.searchsorted(g,h)
                assert (abs(np.r_[g,10**12][j]-h)>.05*fs).all()
                assert (abs(np.r_[g,-10**12][j-1]-h)>.05*fs).all()
        assert sorted(found)==real
print('PASS',len(rows),sum(int(r['matched']) for r in rows))
for n in (18,17):
    x=np.array([float(r['int_difference_hz_per_unit']) for r in rows if n==18 or r['level']!='Rat08-20130712'])
    print(n,np.median(x),rank_p(x))
if not (out/'rates.mat').exists():
    print('Prepared clocks only. Spike data required for shuffled rates.')
    raise SystemExit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
data=loadmat(out/'rates.mat')
N,Y=data['N'],data['Y']
np.testing.assert_allclose(N.mean(1),Y[:,:,2:].mean(1),atol=1e-9)
A=Y.mean(1)
delta=A[:,0,None]-A[:,1:]
for r in read(out/'comparison.csv'):
    j=['matched','A','B'].index(r['control'])
    use=np.array([r['n']=='18' or x['level']!='Rat08-20130712' for x in rows])
    np.testing.assert_allclose(rank_p(delta[use,j]),float(r['wilcoxon']))
    if j:
        v=N[use,:,j-1].mean(0)-A[use,0].mean()
        np.testing.assert_allclose(min(1,2*(1+min(sum(v<=1e-12),sum(v>=-1e-12)))/10001),float(r['group_p']))
for n in (18,17):
    use=np.array([n==18 or x['level']!='Rat08-20130712' for x in rows])
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    for j,label in enumerate(['Observed','Matched','A isolated','B unrestricted']):
        ax[0,0].plot(np.arange(-45,50,10),Y[use,:,j].mean(0),label=label)
    ax[0,0].set(xlabel='Time from BLA trough (ms)',ylabel='Hz/unit')
    ax[0,0].legend()
    for j in (0,1):
        panel=ax[1,j]
        panel.hist(N[use,:,j].mean(0),bins=40,color='#217477')
        panel.axvline(A[use,0].mean(),color='#c24430',label='Observed')
        panel.set(title=['A isolated','B unrestricted'][j],xlabel='Mean Hz/unit',ylabel='Draws')
        panel.legend()
    for j,label in enumerate(['Matched','A','B']):
        x=delta[use,j]
        rats=np.array([r['rat'] for r in rows])[use]
        order=np.argsort(rats,kind="stable"); x=x[order]; rats=rats[order]
        ax[0,1].scatter(np.arange(n)+1,x,label=label)
        for rat in np.unique(rats):
            k=np.flatnonzero(rats==rat)+1
            ax[0,1].hlines(x[rats==rat].mean(),k.min()-.3,k.max()+.3,color=f'C{j}')
    ax[0,1].axhline(0,color='gray',ls=':')
    ax[0,1].set(xlabel='Session by rat (lines = rat means)',ylabel='Observed minus control (Hz/unit)')
    ax[0,1].legend()
    fig.suptitle(f'Isolated BLA ripples and hippocampal interneurons | {n} sessions')
    fig.savefig(out/f'overview_{n}.png',dpi=160)
