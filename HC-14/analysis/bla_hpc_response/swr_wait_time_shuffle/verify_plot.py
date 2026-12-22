"""Check shifted peaks directly on the recording clock and verify signed ranks."""
import csv,json
from pathlib import Path
import numpy as np
from scipy.io import loadmat
from scipy.stats import rankdata,false_discovery_control
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
out=Path("result/bla_hpc_response/swr_wait_time_shuffle_20261216_01")
src=out.parent/"session18_20261214_01"
def read(f):
    with f.open() as stream:
        return list(csv.DictReader(stream))
D=loadmat(out/"draws.mat")
N=D["N"]
names=[x["names"] for x in read(out/"manifest.csv")]
pairs=read(src/"series/04_swr_wait_time/pair_times.csv")
old=read(src/"wilcoxon.csv")
stats=read(out/"comparison.csv")
ms=np.array([50,100,200])
for i,s in enumerate(names):
    d=src/"inputs"/s
    h=np.array([float(x["peak_s"]) for x in read(d/"HPC_epoch_events.csv")])
    t=np.array([float(x["actual_s"]) for x in pairs if x["session"]==s])
    c=np.loadtxt(src/"matched/sessions"/s/"clean_nrem.csv",delimiter=",",skiprows=1,ndmin=2)
    meta=json.loads((d/"HPC_parameters.json").read_text())
    fs=meta["sample_rate"]
    check=np.zeros((11,3))
    for e,(l,r) in enumerate(meta["intervals"]):
        a=t[(t>=l)&(t<r)]
        if not len(a): continue
        b=c[(c[:,0]>=l-1e-8)&(c[:,1]<=r+1e-8),:2]
        lo,stop=np.ceil((b+[.625+2/fs,-.625-2/fs])*fs).astype(int).T
        grid=np.concatenate([np.arange(x,y) for x,y in zip(lo,stop)])
        sh=D["shifts"][i,0][e].astype(int)
        assert min(sh.min(),len(grid)-sh.max())>=30*fs
        start=np.searchsorted(grid,np.rint(a*fs))
        for j,k in enumerate([0,*sh[::1000]]):
            y=grid[(start+k)%len(grid)]/fs
            lag=np.r_[h,np.inf][np.searchsorted(h,y,side="right")]-y
            check[j]+=np.sum(lag[:,None]<=ms/1000+1e-10,axis=0)
    np.testing.assert_allclose(check/len(t),np.vstack([D["realP"][i],N[i,::1000]]),atol=1e-12)
for n in [18,17]:
    use=np.array([n==18 or s!="Rat08-20130712" for s in names])
    for method,ref in [('matched',D['matched']),('shuffle',N.mean(1))]:
        rows=[r for r in stats if int(r['n'])==n and r['method']==method]
        for j,row in enumerate(rows):
            x=(D['realP']-ref)[use,j]
            u=x[abs(x)>1e-12]
            ranks=rankdata(np.round(abs(u),12))*2
            dist=np.array([1.])
            for k in ranks.astype(int):
                dist=(np.pad(dist,(k,0))+np.pad(dist,(0,k)))/2
            p=dist[abs(np.arange(len(dist))*2-ranks.sum())>=abs(ranks@np.sign(u))].sum()
            np.testing.assert_allclose([p,np.median(x)],[float(row['p']),float(row['median'])],atol=1e-12)
            if method=='matched':
                legacy=next(y for y in old if y['cohort']==str(n) and y['metric']==f'swr_risk_{ms[j]}ms')
                np.testing.assert_allclose(p,float(legacy['p']))
            else:
                v=N[use,:,j].mean(0)-D['realP'][use,j].mean()
                gp=min(1,2*(1+min(sum(v<=1e-12),sum(v>=-1e-12)))/10001)
                np.testing.assert_allclose(gp,float(row['group_p']))
        for prefix in (['','group_'] if method=='shuffle' else ['']):
            p=np.array([float(y[prefix+'p']) for y in rows])
            holm=[min(1,max(v*sum(p>=v) for v in p if v<=t)) for t in p]
            for label,z in [('bh',false_discovery_control(p)),('holm',holm)]:
                np.testing.assert_allclose(z,[float(y[prefix+label]) for y in rows])
print('PASS 18 sessions, real and 10 shifts each, 12 contrasts, both corrections')
for j,m in enumerate(ms):
    folder=out/f'0{j+1}_{m}ms'
    folder.mkdir(exist_ok=True)
    fig,axes=plt.subplots(1,2,figsize=(10,3.5),layout='constrained')
    for ax,n in zip(axes,[18,17]):
        use=np.array([n==18 or s!="Rat08-20130712" for s in names])
        ax.hist(100*N[use,:,j].mean(0),bins=44,color='#38788a',label='10,000 shifts')
        ax.axvline(100*D['realP'][use,j].mean(),color='#b23720',lw=2,label='Observed')
        ax.axvline(100*D['matched'][use,j].mean(),color='#473766',ls='--',label='Matched control')
        ax.set(title=f'{m} ms  |  {n} sessions',xlabel='Mean SWR probability (%)',ylabel='Draws')
        ax.legend(frameon=False,fontsize=8)
    fig.savefig(folder/'null.png',dpi=170)
    plt.close(fig)
