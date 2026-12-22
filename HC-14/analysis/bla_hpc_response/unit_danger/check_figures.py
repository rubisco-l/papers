"""Verify individual labels, matched spatial rates, puff alignment and produce figures."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.io import loadmat
from scipy.stats import false_discovery_control,rankdata
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
o=Path('result/bla_hpc_response/unit_danger')
u=pd.read_csv(o/'02_zones/joined.csv')
p=pd.read_csv(o/'03_puff/peth.csv')
m=pd.read_csv(o/'04_maps/maps.csv')
assert len(u)==902 and u.id.is_unique and u.id.equals(p.id) and u.id.equals(m.id)
check=lambda a,b:np.testing.assert_allclose(a,b,atol=1e-8,equal_nan=True)
for s,g in u.groupby('session'):
    d=loadmat(o/'01_units'/f'{s}.mat',simplify_cells=True)
    check(d['cells'][:,2:4],g[['shank','cluster']])
    for phase,ix in [('pre',[0]),('post',[1]),('pooled',[0,1])]:
        a=d['realCount'][:,ix].sum(1)
        b=d['nullCount'][:,:,ix].sum(2)
        v=np.minimum(1,2*(1+np.minimum((b<=a[:,None]).sum(1),(b>=a[:,None]).sum(1)))/10001)
        v[(b.std(1)==0)|(d['n'][ix].sum()<20)]=np.nan
        check(v,g[phase+'_p'])
    h=loadmat(o/'02_zones'/f'{s}.mat',simplify_cells=True)
    t=h['t'];fs=h['fs'];vel=h['signed'];z=h['zone']
    puff=np.atleast_1d(h['puff'])
    valid=np.isfinite(vel)&(abs(vel)>=8)
    for a in puff:valid[(t>=a-.5/fs)&(t<a+1)]=False
    x=(h['x']-z['x'])*z['direction']; direction=np.sign(vel)*z['direction']
    e=puff[np.r_[True,np.diff(puff)>6]]
    e=e[(e>=d['runStart']+1)&(e<d['runStop']-1)]
    for i,sp in enumerate(d['runSpikes']):
        sp=np.atleast_1d(sp)
        if len(e)>=3:
            counts=np.diff(np.searchsorted(sp,e[:,None]+[-.5,0,.5],side='right'),axis=1)
            check(np.diff(counts.mean(0))*2,[g.puff_delta.iloc[i]])
        if not z['valid'] or (i>0 and g.type.iloc[i]!='interneuron'):continue
        count=np.searchsorted(sp,t+.5/fs,'right')-np.searchsorted(sp,t-.5/fs,'right')
        for j,cols in enumerate([['danger_FR','reverse_FR'],['danger2_FR','upstream_FR']]):
            mask=valid&(x>=-20)&(x<0)
            a=mask&(direction>0)
            b=valid&(x>=-60)&(x< -40)&(direction>0) if j else mask&(direction<0)
            v=np.floor(abs(vel)/5)
            mass=0; rates=np.zeros(2)
            for k in np.intersect1d(v[a],v[b]):
                f=a&(v==k);l=b&(v==k);w=min(f.sum(),l.sum())
                if w>=2:
                    mass+=w;rates+=w*np.array([count[f].mean(),count[l].mean()])
            check(rates*fs/mass if mass>=fs else [np.nan]*2,g[cols].iloc[i].values)
for phase in ['pre','post','pooled']:
    for _,g in u.groupby('type'):
        g=g.dropna(subset=[phase+'_p'])
        q=false_discovery_control(g[phase+'_p'])
        check(q,g[phase+'_q'])
        assert (np.where(q<.05,np.where(g[phase+'_z']<0,'down','up'),'NS')==g[phase+'_class']).all()
for col in ['DSI','DSI2','puff_delta']:
    for typ in ['interneuron','pyramidal']:
        ranks=[]
        for _,g in u[u.type==typ].dropna(subset=['post_z',col]).groupby('session'):
            if min(g.post_z.nunique(),g[col].nunique())>1:
                ranks.extend((g[['post_z',col]].rank(pct=True)-g[['post_z',col]].rank(pct=True).mean()).values)
        tests=pd.read_csv(o/'05_association/tests.csv')
        res=tests.query('type==@typ and outcome==@col and phase=="post" and test=="rank"')
        check(np.corrcoef(np.array(ranks).T)[0,1],res.rho.item())
print('Verified',len(u))
u[u.post_class=='down'].sort_values('post_z').to_csv(o/'01_units/post_down.csv',index=False)
for level in ['session','rat']:
    tables=[]
    for phase in ['pre','post','pooled']:
        tables.append(u.groupby([level,'type',phase+'_class']).size().unstack(fill_value=0).assign(phase=phase))
    pd.concat(tables).fillna(0).to_csv(o/f'01_units/by_{level}.csv')
    v=u[u.post_class!='excluded'].groupby([level,'type','post_class'])
    for folder,cols in [('02_zones',['danger_FR','reverse_FR','DSI','danger2_FR','upstream_FR','DSI2']),('03_puff',['puff_delta'])]:
        v[cols].agg(['count','median']).to_csv(o/f'{folder}/by_{level}.csv')
    m.assign(type=u.type,key=u[level]).groupby(['key','type']).mean(numeric_only=True).to_csv(o/f'04_maps/by_{level}.csv')
u.groupby(['type','pre_class','post_class']).size().to_csv(o/'01_units/transitions.csv')
fig,axs=plt.subplots(1,3,figsize=(13,4),layout='constrained')
palette={'NS':'#70889a','down':'#c74928'}
for label,color in palette.items():
    g=u[(u.type=='interneuron')&(u.post_class==label)]
    for ax,col,title in zip(axs[:2],['DSI','DSI2'],['Same place, opposite direction','Upstream, same direction']):
        ax.scatter(g.post_z,g[col],s=31,color=color,alpha=.83,label=label)
        ax.set(xlabel='Post-NREM modulation Z',ylabel='Danger selectivity index',title=title)
    a=p.loc[g.index].iloc[:,3:].values
    a=a[np.isfinite(a).all(1)]
    axs[2].plot(np.arange(-.975,1,.05),(a-a[:,10:20].mean(1,keepdims=True)).mean(0),color=color,label=f'{label} (n={len(a)})')
axs[2].set(xlabel='Time from air puff (s)',ylabel='Change from baseline (Hz/unit)',title='Air-puff response')
for ax in axs:
    ax.axvline(0,color='.65',ls=':',lw=1);ax.axhline(0,color='.65',ls=':',lw=1)
    ax.spines[['top','right']].set_visible(False)
axs[2].legend(frameon=False)
fig.suptitle('Hippocampal interneurons  |  Post-NREM classification',fontweight='bold')
fig.savefig(o/'overview.png',dpi=160)
for typ in ['interneuron','pyramidal']:
    g=u[(u.type==typ)&u.post_z.notna()&u.shared_s.notna()].sort_values('post_z')
    a=m.loc[g.index].iloc[:,1:].values
    peak=np.nanmax(a,axis=1); a=a[peak>0]/peak[peak>0,None]
    g[peak>0][['id','post_z','post_class']].to_csv(o/f'04_maps/order_{typ}.csv',index=False)
    fig,axs=plt.subplots(1,2,figsize=(10,5),layout='constrained')
    for j,ax in enumerate(axs):
        ax.set_facecolor('#d7dee4')
        im=ax.imshow(a[:,40*j:40*(j+1)],interpolation='nearest',extent=[-100,100,len(a),0],aspect='auto',cmap='viridis',vmin=0,vmax=1)
        for x in [-20,0]:ax.axvline(x,ls='--',color='white',lw=1)
        ax.set(title=['Air-puff direction →','← Reverse direction'][j],xlabel='Position relative to puff (cm)',ylabel='Units sorted by Post Z')
    fig.colorbar(im,ax=axs,label='Fraction of unit peak')
    fig.suptitle(f'{typ.title()} cells  |  Grey = insufficient occupancy',fontweight='bold')
    fig.savefig(o/f'04_maps/{typ}.png',dpi=160)
