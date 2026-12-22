"""Recompute exact tails and render session-weighted curves and paired effects."""
import csv
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path('result/bla_hpc_response/peth_prepost_29sessions')
def read(f):
    with (out/f).open() as stream:
        return list(csv.DictReader(stream))
def exact(v):
    v=v[abs(v)>1e-12]
    ranks=rankdata(np.round(abs(v),12))*2
    p=np.ones(1)
    for k in ranks.astype(int):
        p=(np.pad(p,(k,0))+np.pad(p,(0,k)))/2
    return p[abs(2*np.arange(len(p))-len(p)+1)>=abs(ranks@np.sign(v))].sum()
T=read('task.csv')
C=read('comparison.csv')
D=loadmat(out/'draws.mat')
N,Y=D['N'],D['Y']
np.testing.assert_allclose(N.mean(1),Y[:,:,2:].mean(1),atol=1e-9)
types=['pyramidal','interneuron']
controls=['matched','A','B']
colors=['#28679b','#b65324','#07816e']
rats=np.array([t['rat'] for t in T])
curves=[]
for cohort in ['primary','primaryQC','all','QC']:
    mask=np.array([(not cohort.startswith('primary') or min(int(t['pre_pairs']),int(t['post_pairs']))>=20) and
                   (not cohort.endswith('QC') or int(t['qc'])==1) for t in T])
    n=mask.sum()
    rows=[r for r in C if r['cohort']==cohort]
    assert all(int(r['n'])==n for r in rows)
    assert len(rows)==6
    for r in rows:
        u=types.index(r['cell_type'])
        c=controls.index(r['control'])
        x=(Y[mask,:,0,:,u]-Y[mask,:,c+1,:,u]).mean(1)
        v=np.c_[x,np.diff(x,axis=1)]
        for k,name in enumerate(['pre','post','change']):
            np.testing.assert_allclose(np.median(v[:,k]),float(r[name]),atol=1e-10)
            np.testing.assert_allclose(exact(v[:,k]),float(r[['pre_p','post_p','paired_p'][k]]))
        if c:
            a=np.diff(N[mask,:,c-1,:,u],axis=2).mean(0).ravel()-np.diff(Y[mask,:,0,:,u],axis=2).mean()
            np.testing.assert_allclose(min(1,2*(1+min(sum(a<=1e-12),sum(a>=-1e-12)))/10001),float(r['shift_p']))
        for label,sub in [('holm_A',[z for z in rows if z['control']=='A']),('holm_all6',rows)]:
            if r not in sub: continue
            p=np.array([float(z['paired_p']) for z in sub])
            np.testing.assert_allclose(float(r[label]),min(1,max(t*sum(p>=t) for t in p if t<=float(r['paired_p']))))
    fig,ax=plt.subplots(2,2,figsize=(10,6.5),sharex=True,sharey='row',layout='constrained')
    lines,panels=plt.subplots(1,2,figsize=(9,4.7),layout='constrained')
    lag=np.arange(-45,50,10)
    for u,cell in enumerate(types):
        for b,period in enumerate(['Pre','Post']):
            panel=ax[u,b]
            y=Y[mask,:,:,b,u].mean(0)
            panel.axvline(0,ls=':',color='#8b9196')
            for k,label in enumerate(['Observed','Shuffle A']):
                panel.plot(lag,y[:,2*k],color=['#17385a','#c25220'][k],marker=['o','s'][k],ms=4,lw=2,label=label)
            for t,vals in zip(lag,y):
                curves.append([cohort,n,cell,period,t,*vals])
            if not b: panel.set_ylabel(cell.capitalize()+' cells\nHz/unit')
            if not u: panel.set_title(period+'-training NREM')
            if u: panel.set_xlabel('Time from BLA trough (ms)')
            panel.grid(axis='y',alpha=.2)
            panel.spines[['right','top']].set_visible(False)
        panel=panels[u]
        x=(Y[mask,:,0,:,u]-Y[mask,:,2,:,u]).mean(1)
        for rat,col in zip(['Rat08','Rat10','Rat11'],colors):
            for k,v in enumerate(x[rats[mask]==rat]):
                panel.plot([0,1],v,'o-',color=col,ms=3,alpha=.72,label=rat if k==0 else None)
        panel.axhline(0,ls=':',color='gray')
        panel.set(xticks=[0,1],xticklabels=['Pre','Post'],xlim=(-.2,1.2),ylabel='Observed − Shuffle A (Hz/unit)',title=cell.capitalize()+' cells')
        panel.spines[['right','top']].set_visible(False)
    ax[0,1].legend(loc='upper left',bbox_to_anchor=(1,1),frameon=False)
    panels[1].legend(loc='upper left',bbox_to_anchor=(1,1),frameon=False)
    fig.suptitle(f'Isolated BLA ripples  |  {n} sessions  ·  10 ms bins  ·  session means',fontweight='bold')
    lines.suptitle(f'Paired effects  |  {n} sessions  ·  ±50 ms',fontweight='bold')
    fig.savefig(out/f'peth_{cohort}.png',dpi=170)
    lines.savefig(out/f'paired_{cohort}.png',dpi=170)
    plt.close('all')
    print(n,[sum(int(t[k]) for t,m in zip(T,mask) if m) for k in ['pre_pairs','post_pairs']])
with (out/'peth.csv').open('w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['cohort','n','cell_type','period','lag_ms','observed','matched','A','B'])
    w.writerows(curves)
