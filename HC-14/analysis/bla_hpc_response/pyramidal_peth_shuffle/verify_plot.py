"""Check signed ranks and empirical tails, plot session-weighted PETHs."""
from pathlib import Path
import csv
import numpy as np
from scipy.io import loadmat
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path('result/bla_hpc_response/pyramidal_peth_shuffle')
def rows(name):
    with (out/name).open() as f:
        return list(csv.DictReader(f))
D=loadmat(out/'rates.mat')
N,Y=D['N'],D['Y']
S=rows('sessions.csv')
assert N.shape==(18,10000,2) and len(S)==18
np.testing.assert_allclose(N.mean(1),Y[:,:,2:].mean(1),atol=1e-9)
A=Y.mean(1)
delta=A[:,0,None]-A[:,1:]
np.testing.assert_allclose(delta[:,0],[float(s['pyr_difference_hz_per_unit']) for s in S],atol=1e-10)
def rank_p(x):
    v=x[abs(x)>1e-12]
    r=rankdata(np.round(abs(v),12))*2
    d=np.ones(1)
    for k in r.astype(int):
        d=(np.pad(d,(k,0))+np.pad(d,(0,k)))/2
    return d[abs(2*np.arange(len(d))-len(d)+1)>=abs(r@np.sign(v))].sum()
fig,axes=plt.subplots(1,2,figsize=(11,4.7),sharey=True,layout='constrained')
for n,ax in zip([18,17],axes):
    use=np.array([n==18 or s['level']!='Rat08-20130712' for s in S])
    assert sum(use)==n
    for j,label in enumerate(['matched','A','B']):
        r,=[r for r in rows('comparison.csv') if int(r['n'])==n and r['control']==label]
        x=delta[use,j]
        np.testing.assert_allclose([rank_p(x),np.median(x)],[float(r['wilcoxon']),float(r['median'])],atol=1e-10)
        if j:
            v=N[use,:,j-1].mean(0)-A[use,0].mean()
            np.testing.assert_allclose(min(1,2*(1+min(sum(v<=1e-12),sum(v>=-1e-12)))/10001),float(r['group_p']))
    t=np.arange(-45,50,10)
    curves=Y[use].mean(0)
    np.savetxt(out/f'peth_{n}.csv',np.c_[t,curves],delimiter=',',header='lag_ms,real,matched,A,B',comments='')
    ax.axvline(0,color='#afb8c1',ls=':')
    for j,(label,c) in enumerate(zip(['Observed','Matched','A · SWR excluded','B · All eligible NREM'],['#102d50','#959595','#038374','#c26018'])):
        ax.plot(t,curves[:,j],color=c,label=label,lw=2.4 if j==0 else 1.7,marker='o' if not j else None,ls=['-','--','-','-.'][j])
    ax.set(title=f'{n} sessions  ·  {sum(int(s["matched"]) for s,k in zip(S,use) if k):,} events',xlabel='Time from BLA trough (ms)',xlim=(-50,50))
    ax.grid(axis='y',alpha=.17)
    ax.spines[['top','right']].set_visible(False)
    print(n,curves.mean(0))
axes[0].set_ylabel('Pyramidal firing rate (Hz/unit)')
axes[1].legend(loc='upper left',bbox_to_anchor=(1,1),frameon=False)
fig.suptitle('Hippocampal pyramidal cells around isolated BLA ripples',fontweight='bold')
fig.savefig(out/'peth.png',dpi=175)
