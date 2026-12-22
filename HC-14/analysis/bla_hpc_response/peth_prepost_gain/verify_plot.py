"""Read-only checks on MATLAB tables and checkpoints, then render primary results."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import loadmat
from scipy.ndimage import gaussian_filter1d
from scipy.stats import rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out=Path('result/bla_hpc_response/peth_prepost_gain')
src=out.parent/'peth_prepost_29sessions'
task=pd.read_csv(src/'task.csv')
cells=pd.read_csv(out/'cells.csv')
sessions=pd.read_csv(out/'sessions.csv')
stats=pd.read_csv(out/'summary.csv')
curves=pd.read_csv(out/'curves.csv')
def check(a,b):
    np.testing.assert_allclose(a,b,atol=1e-10,rtol=1e-10,equal_nan=True)
def exact(x):
    x=x[abs(x)>1e-12]
    r=(2*rankdata(np.round(abs(x),12))).astype(int)
    prob=np.ones(1)
    for k in r:
        prob=(np.pad(prob,(k,0))+np.pad(prob,(0,k)))/2
    return prob[abs(2*np.arange(len(prob))-r.sum())>=abs(r@np.sign(x))].sum()

assert len(task)==29
for _,row in task.iterrows():
    d=loadmat(out/(row.session+'.mat'))
    assert d['err'].item()<1e-8
    check(d['rates'][:,:2],d['counts']/d['seconds'])
    assert (d['seconds'][1]<=d['seconds'][0]).all()
    raw=d['raw']
    sm=gaussian_filter1d(raw,2,axis=1)
    for (label,w),c in cells[cells.session==row.session].groupby(['baseline','ms']):
        check(c[['shank','cluster']],d['cells'][:,2:4])
        hz=d['rates'][:,'ABC'.index(label)]
        check(c[['hzPre','hzPost']],hz)
        ok=hz.min(1)>0
        y=sm[:,abs(d['lag'].ravel())<w/1000].mean(1)
        y[~ok]=np.nan
        check(c[['pre','post']],y/hz)
        check(c.delta,c.post-c.pre)
        for floor,s in sessions.query('session==@row.session and baseline==@label and ms==@w').groupby('floorHz'):
            v=c[ok & (hz.min(1)>=floor)].groupby('type')
            a=s.set_index('type').sort_index()
            check(a.units,v.size())
            check(a[['pre','post','delta']],v[['pre','post','delta']].mean())
for r in stats.itertuples():
    a=sessions.query('type==@r.type and baseline==@r.baseline and ms==@r.ms and floorHz==@r.floorHz')
    if not r.cohort.startswith('all'): a=a[a.primary==1]
    if r.cohort.endswith('QC'): a=a[a.qc==1]
    if r.cohort.startswith('Rat'): a=a[a.rat==r.cohort]
    if r.cohort.startswith('omit'): a=a[a.rat!='Rat'+r.cohort[-2:]]
    check([len(a),a.units.sum(),a.delta.median(),exact(a.delta.values)],[r.sessions,r.units,r.delta,r.p])
print('Verified all 29 checkpoints, cell windows, session means and signed ranks.')
s=sessions.query("baseline=='B' and ms==50 and floorHz==0 and primary==1")
c=cells.query("baseline=='B' and ms==50 and session in @s.session")
fig,axes=plt.subplots(2,4,figsize=(15,7),layout='constrained')
colors=['#226493','#c7562e']
for i,t in enumerate(['pyramidal','interneuron']):
    a=s[s.type==t]
    v=curves[(curves.type==t)&curves.session.isin(a.session)].groupby('lag_ms')
    check(curves[(curves.type==t)&curves.session.isin(a.session)&(curves.lag_ms.abs()<50)].groupby('session')[['pre','post']].mean(),a.set_index('session').sort_index()[['pre','post']])
    for ax,limit in zip(axes[i,:2],[2000,250]):
        ax.axhline(1,color='.55',ls='--')
        ax.axvspan(-50,50,color='#ecece6')
        for col,k in zip(colors,['pre','post']):
            m=v[k].mean(); e=v[k].sem()
            ax.plot(m.index,m,color=col,label=k.capitalize(),lw=1.5)
            ax.fill_between(m.index,(m-e).values,(m+e).values,color=col,alpha=.14)
        ax.set(xlim=(-limit,limit),xlabel='Time from BLA trough (ms)')
        ax.legend(frameon=False)
    axes[i,0].set_ylabel(t.capitalize()+' cells  |  Gain')
    ax=axes[i,2]
    ax.axhline(1,color='.7',ls='--')
    for (rat,z),col in zip(a.groupby('rat'),['#18786a','#ae5728','#5c59a4']):
        lines=ax.plot([0,1],z[['pre','post']].values.T,'o-',ms=3,lw=1,alpha=.7,color=col)
        lines[0].set_label(rat)
    ax.set(xticks=[0,1],xticklabels=['Pre','Post'],xlim=(-.2,1.6))
    ax.legend(frameon=False,fontsize=8)
    ax=axes[i,3]
    x=c[c.type==t].delta.dropna().sort_values()
    ax.step(x,np.arange(1,len(x)+1)/len(x),color='#23676e')
    ax.axvline(0,color='.5',ls='--')
    ax.set(xscale='symlog',xlabel='Cell ΔGain (symlog)',ylabel='Cumulative fraction',title=f'{len(x)} paired units')
for ax,title in zip(axes[0],['Session mean ± SEM','Near the event','Paired session means']):
    ax.set_title(title)
for ax in axes.flat: ax.spines[['top','right']].set_visible(False)
fig.suptitle('Isolated BLA ripples  |  Hippocampal gain  ·  27 sessions  ·  baseline B',fontweight='bold')
fig.savefig(out/'gain.png',dpi=160)

# Matched rows for inspection of direction, with distinct units on each axis.
fig,axes=plt.subplots(1,2,figsize=(11,5),layout='constrained')
for ax,t in zip(axes,['pyramidal','interneuron']):
    a=s[s.type==t]
    ax.axvline(0,color='.6',ls='--')
    ax.axhline(0,color='.6',ls='--')
    for (rat,z),col in zip(a.groupby('rat'),['#18786a','#ae5728','#5c59a4']):
        ax.scatter(z.oldDeltaHz50,z.delta,label=rat,color=col,s=35)
    ax.legend(frameon=False)
    ax.set(title=t.capitalize(),xlabel='Old Δ (Observed − Shuffle A), Hz/unit',ylabel='New ΔGain, baseline B')
    ax.spines[['right','top']].set_visible(False)
fig.suptitle('Pre to post change  |  One point per session  ·  ±50 ms',fontweight='bold')
fig.savefig(out/'comparison.png',dpi=160)
