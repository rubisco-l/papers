"""Verify stage pooling and paired inference, then render equal-session curves."""
from pathlib import Path
from scipy.io import loadmat
from scipy.stats import rankdata
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
out=Path('result/bla_hpc_response/peth_sleep_stages')
D=loadmat(out/'curves.mat')
Y,N,G,nr,re=[D[k] for k in ['Y','N','G','nr','re']]
T=pd.read_csv(out/'05_summary/counts.csv')
C=pd.read_csv(out/'summary.csv')
S=pd.read_csv(out/'sessions.csv')
stages=['Total','NREM','REM','Interaction','Fixed']
folders=['01_total_sleep','02_nrem','03_rem','04_stage_interaction','05_summary']
types=['pyramidal','interneuron']
def check(x,y):
    np.testing.assert_allclose(x,y,atol=1e-9,equal_nan=True)
def exact(x):
    x=x[abs(x)>1e-12]
    ranks=rankdata(np.round(abs(x),12))*2
    d=np.ones(1)
    for k in ranks.astype(int):
        d=(np.pad(d,(k,0))+np.pad(d,(0,k)))/2
    return d[abs(2*np.arange(len(d))-len(d)+1)>=abs(ranks@np.sign(x))].sum()
check(Y[:,:,1].mean(1),N.mean(1))
for b in range(2):
    for a in [Y[:,:,:,b],N[:,:,b]]:
        w=re[:,b]/(nr[:,b]+re[:,b])
        w=w.reshape((-1,)+(1,)*(a.ndim-2))
        check(a[...,0],a[...,1]*(1-w)+a[...,2]*w)
        check(a[...,3],a[...,2]-a[...,1])
        w=(re.sum(1)/(nr+re).sum(1)).reshape(w.shape)
        check(a[...,4],a[...,1]*(1-w)+a[...,2]*w)
for r in C.itertuples():
    k=stages.index(r.stage); u=types.index(r.type)
    cnt=[nr+re,nr,re,np.minimum(nr,re),np.minimum(nr,re)][k]
    mask=cnt.min(1)>=(20 if r.cohort.startswith('primary') else 1)
    if r.cohort=='common':mask&=np.minimum(nr,re).min(1)>=20
    if r.cohort.endswith('QC'):mask&=T.qc.values==1
    v=Y[:,:,0,:,u,k].mean(1)-Y[:,:,1,:,u,k].mean(1) if r.metric=='Hz' else G[:,:,:,u,k].mean(1)
    mask&=np.isfinite(v).all(1)
    x=v[mask]; d=x[:,1]-x[:,0]
    assert len(d)==r.n and sum(d<0)==r.down
    check([*np.median(x,0),np.median(d),exact(d)],[r.pre,r.post,r.delta,r.paired_p])
    ref=int(r.metric=='Gain' and k!=3)
    check([exact(x[:,i]-ref) for i in range(2)],[r.pre_p,r.post_p])
    p=C[(C.cohort==r.cohort)&(C.metric==r.metric)&(C.stage==r.stage)].paired_p
    check(min(1,max(t*sum(p>=t) for t in p if t<=r.paired_p)),r.holm)
    if r.metric=='Hz':
        null=np.diff(N[mask,:,:,u,k],axis=2).mean(0).ravel()-np.diff(Y[mask,:,0,:,u,k],axis=2).mean()
        check(min(1,2*(1+min(sum(null<=1e-12),sum(null>=-1e-12)))/10001),r.shift_p)
for name,fn,fields in [('Hz','peth_prepost_29sessions/comparison.csv',['change','paired_p']),('Gain','peth_prepost_gain/summary.csv',['delta','p'])]:
    prev=pd.read_csv(out.parent/fn).rename(columns={'cell_type':'type'})
    prev=prev[prev.cohort=='primary']
    prev=prev[prev.control=='A'] if name=='Hz' else prev[(prev.baseline=='B')&(prev.ms==50)&(prev.floorHz==0)]
    cur=C.query("metric==@name and stage=='NREM' and cohort=='primary'")
    check(cur.sort_values('type')[['delta','paired_p']],prev.sort_values('type')[fields])
print('PASS',len(C),'comparisons')
lag=np.arange(-45,50,10)
for k,stage in enumerate(stages):
    folder=out/folders[k]
    curves=[]
    fig,ax=plt.subplots(2,3,figsize=(13,7),layout='constrained')
    pair,grid=plt.subplots(2,2,figsize=(10,7.4),layout='constrained')
    for row,u in enumerate([1,0]):
        typ=types[u]
        for j,metric in enumerate(['Hz','Gain']):
            f=S[(S.type==typ)&(S.metric==metric)&(S.stage==stage)]
            use=f.primary.astype(int).values==1
            panel=grid[row,j]
            for rat,col in zip(['Rat08','Rat10','Rat11'],['#2c709c','#c5502b','#138874']):
                for h,v in enumerate(f.loc[use&(f.rat==rat),['pre','post']].values):
                    panel.plot([0,1],v,'o-',ms=3,color=col,alpha=.7,label=rat if h==0 else None)
            panel.axhline(int(j==1 and k!=3),color='grey',ls=':')
            panel.set(xticks=[0,1],xticklabels=['Pre','Post'],xlim=(-.18,1.18),title=f'{typ.capitalize()} · {metric} · n={sum(use)}')
            panel.spines[['top','right']].set_visible(False)
            for b,period in enumerate(['Pre','Post']):
                panel=ax[row,b if j==0 else 2]
                if j==0:
                    y=Y[use,:,:,b,u,k].mean(0)
                    for l,lab in enumerate(['Real','Shuffle A']):
                        panel.plot(lag,y[:,l],marker='o',ms=3,color=['#173954','#c45a31'][l],label=lab)
                    panel.set_title(f'{period} · n={use.sum()}')
                else:
                    g=G[use,: ,b,u,k].mean(0)
                    panel.plot(lag,g,marker='o',ms=3,color=['#187978','#743e97'][b],label=period)
                    panel.set_title(f'Gain · n={use.sum()}')
                panel.axvline(0,color='.7',ls=':')
                panel.spines[['right','top']].set_visible(False)
                if row==1:panel.set_xlabel('Lag from BLA trough (ms)')
                if j==0 and b==0: panel.set_ylabel(typ.capitalize()+' (Hz/unit)')
                curves.extend([[typ,period,metric,t,*vals] for t,vals in zip(lag,y if j==0 else np.c_[g,np.full(10,np.nan)])])
        limits=[a.get_ylim() for a in ax[row,:2]]
        ax[row,1].sharey(ax[row,0])
        ax[row,0].set_ylim(min(a for a,b in limits),max(b for a,b in limits))
    ax[0,0].legend(frameon=False); ax[0,2].legend(frameon=False)
    grid[0,1].legend(loc='upper left',bbox_to_anchor=(1,1),frameon=False)
    title=['Total sleep','NREM','REM','REM minus NREM','Fixed sleep-stage weights'][k]
    fig.suptitle(title+'  |  Isolated BLA ripples · session means',fontweight='bold')
    pair.suptitle(title+'  |  Paired firing effects and gain',fontweight='bold')
    fig.savefig(folder/'peth.png',dpi=160);pair.savefig(folder/'paired.png',dpi=160)
    pd.DataFrame(curves,columns=['type','period','metric','lag_ms','real','shuffle']).to_csv(folder/'peth.csv',index=False)
    plt.close('all')
