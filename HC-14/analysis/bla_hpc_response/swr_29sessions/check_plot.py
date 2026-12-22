"""Run from HC-14 after report_swr29. Check archived results and draw session-level summaries."""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.io import loadmat
base = Path('result/bla_hpc_response')
out = base/'swr_29sessions'
old = base/'swr_wait_time_shuffle_20261216_01'
def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))
def values(records, key):
    return np.array([float(x[key]) for x in records])
D = loadmat(out/'draws.mat')
O = loadmat(old/'draws.mat')
for key in ('N','count','matched','realP'):
    np.testing.assert_allclose(D[key][:18], O[key], atol=1e-12, rtol=0)
print('Reproduced first 18 sessions including all random draws')
inputs = rows(out/'inputs.csv')
names = [x['session'] for x in inputs]
assert names[:18] == [x['names'] for x in rows(old/'manifest.csv')]
qc = values(inputs,'qc_pass') == 1
ccg = rows(out/'ccg.csv')
assert len(ccg) == 8700
for name in names[:18]:
    ref = rows(base/'session18_20261214_01'/'matched'/'sessions'/name/'spike_swr_curves.csv')
    index = {(x['group'],round(float(x['lag_ms']))):x for x in ref}
    for x in ccg:
        if x['session'] != name:
            continue
        y = index[x['group'],round(float(x['lag_ms']))]
        np.testing.assert_allclose([float(x['real_hz']),float(x['control_hz'])],
                                   [float(y['swr_actual_hz']),float(y['swr_pseudo_hz'])],atol=1e-10)
print('Reproduced 18 CCGs')
summary = rows(out/'comparison.csv')
for n,mask in [(29,np.ones(29,bool)),(26,qc),(18,np.arange(29)<18),(11,np.arange(29)>=18)]:
    print(n, D['count'][mask].sum())
    for method,ctrl in [('matched',D['matched']),('shuffle',D['N'].mean(1))]:
        delta = D['realP'][mask]-ctrl[mask]
        data = [x for x in summary if int(x['n'])==n and x['method']==method]
        np.testing.assert_allclose(values(data,'median'),np.median(delta,0),atol=1e-12)
        if n==18:
            ref = [x for x in rows(old/'comparison.csv') if x['n']=='18' and x['method']==method]
            np.testing.assert_allclose(values(data,'p'),values(ref,'p'))
    if n<26:
        continue
    fig,ax=plt.subplots(2,3,figsize=(13,7.5),layout='constrained')
    fig.suptitle(f'Hippocampal SWR around BLA ripple peaks   |   {n} sessions, 3 rats',fontsize=17)
    for j,(group,title) in enumerate(zip(['isolated','bla_leads','hpc_leads'],['Isolated','BLA leads','HPC leads'])):
        a=ax[0,j]
        subset=[x for x in ccg if x['group']==group]
        for key,color,label in [('real_hz','#087970','Observed'),('control_hz','#d17432','Matched')]:
            v=values(subset,key).reshape(29,100)[mask]
            a.plot(np.arange(-495,500,10),np.nanmean(v,0),color=color,label=label)
        a.axvline(0,color='0.55',ls=':',lw=1)
        a.set(title=title,xlabel='Lag from BLA peak (ms)',ylabel='Mean SWR rate (Hz)')
        if not j: a.legend(frameon=False)
        a=ax[1,j]
        for k,ctrl in enumerate([D['matched'],D['N'].mean(1)]):
            y=(D['realP']-ctrl)[:,j]*100
            for r,(rat,color) in enumerate(zip(['Rat08','Rat10','Rat11'],['#176986','#ad562c','#715098'])):
                t=y[mask & np.array([s.startswith(rat) for s in names])]
                a.scatter(k+(r-1)*.18+np.linspace(-.05,.05,len(t)),t,s=19,color=color,alpha=.78,label=rat if not k else None)
            a.plot([k-.28,k+.28],[np.median(y[mask])]*2,'k-',lw=2.2)
        a.axhline(0,ls=':',color='0.4')
        a.set(xticks=[0,1],xticklabels=['Matched','Time shift'],ylabel='Observed − control (pp)',title=f'Next SWR within {50*2**j} ms',xlim=(-.47,1.47))
    for a in ax.flat: a.spines[['top','right']].set_visible(False)
    fig.supxlabel('Each point is one session    •    Blue: Rat08    /    Orange: Rat10    /    Purple: Rat11    •    Black line: median',fontsize=10)
    fig.savefig(out/f'summary{n}.png',dpi=175)
