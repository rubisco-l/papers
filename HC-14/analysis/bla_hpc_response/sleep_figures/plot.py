from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.io import loadmat
from scipy.ndimage import gaussian_filter1d as smooth
from scipy.stats import sem, wilcoxon, false_discovery_control
import pandas as pd
import numpy as np
P=Path('result/bla_hpc_response/sleep_figures')
Q=P.parent/'peth_sleep_stages'
ink='#162d42'; muted='#637482'; blue='#236bac'; red='#c24f39'; pale='#e9eff4'
colors=['#168176','#c76536'];rats={'Rat08':'#3778b3','Rat10':'#c57626','Rat11':'#72559e'}
mpl.rcParams.update({'font.family':'Arial','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.7,'axes.edgecolor':muted,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'svg.fonttype':'none','legend.frameon':False,'axes.titleweight':'bold'})
t=np.arange(-245,250,10)
def label(f,x,y,letter,title):
 f.text(x,y,letter,fontsize=16,weight='bold',va='center')
 f.text(x+.033,y,title,fontsize=12,weight='bold',va='center')
def header(f,title,tag):
 f.text(.043,.957,title,fontsize=19,weight='bold')
 f.text(.044,.929,tag,color=muted,fontsize=11)
def save(f,name):
 for ext in ['pdf','svg','png']:
  f.savefig(P/name/(name+'.'+ext),dpi=310 if ext=='png' else 220,facecolor='white')
 plt.close(f)
def axes(f,x,y,w,h):
 ax=f.add_axes([x,y,w,h]);ax.tick_params(length=3,pad=4);return ax
def shade(ax):
 ax.axvspan(-50,50,color=pale,zorder=-5)
 ax.axvline(0,color=muted,lw=.75,ls=':')
 ax.set(xlim=(-250,250),xticks=[-200,0,200])
def fig1(data,stats):
 f=plt.figure(figsize=(11,10))
 header(f,'Hippocampal firing around isolated BLA ripples','NREM + REM sleep    /    27 paired sessions    /    3 rats    /    47,963 isolated events')
 label(f,.043,.88,'A','Event selection and within-stage circular shifts')
 ax=axes(f,.05,.703,.91,.15);ax.axis('off');ax.set(xlim=(-2.5,12),ylim=(-.55,3.55))
 for y,txt in enumerate(['Shuffle A','Isolated BLA','HPC SWR','BLA ripple']):
  ax.text(-2.47,y,txt,va='center',weight='bold' if y==1 else 'normal')
  ax.plot([0,7.4],[y,y],color='#c7d3dd',lw=1,zorder=0)
 for x in [2.65,5.55]:
  ax.fill_between([x-.32,x+.32],-.3,3.3,color='#f9e8df',zorder=-3)
  ax.scatter(x,2,s=57,c=red,marker='D')
 for x in [.72,2.72,4,6.8]:
  ax.scatter(x,3,s=55,color=ink)
  if x==2.72:
   ax.scatter(x,1,color=red,marker='x',s=56);continue
  ax.scatter(x,1,s=55,c=blue)
  x2=(x+1.04)%7.4
  ax.scatter(x2,0,s=53,edgecolor=blue,facecolor='white',zorder=4)
  if x2>x:ax.annotate('',xy=(x2,.06),xytext=(x,.93),arrowprops=dict(arrowstyle='->',lw=1,color=blue))
 for y,txt in [(3,'Align to BLA trough'),(2,'Exclude ±50 ms around SWRs'),(1,'Retain isolated events'),(0,'10,000 shifts  ·  ≥30 s')]:
  ax.text(7.85,y,txt,va='center',fontsize=10,color=muted)
 for j,(ty,kind) in enumerate([(2,'Interneurons'),(1,'Pyramidal cells')]):
  x=.043+.486*j
  label(f,x,.656,'BC'[j],kind)
  group=np.array(data[ty]);aa=[]
  for b,title in enumerate(['Pre','Post']):
   ax=axes(f,x+.055+.214*b,.442,.185,.163);aa.append(ax);shade(ax)
   for k,c in [(1,muted),(0,colors[b])]:
    v=smooth(group[:,:,k,b],1.5,axis=1)
    m=v.mean(0);err=sem(v,axis=0)
    ax.fill_between(t,m-err,m+err,color=c,alpha=.14,lw=0)
    ax.plot(t,m,c=c,lw=1.8,ls='--' if k else '-',label='Shuffle' if k else 'Real')
   ax.set_title(title,color=colors[b],pad=7,fontsize=11)
   if not b:ax.set_ylabel('Firing rate (Hz/unit)')
   else:ax.tick_params(labelleft=False)
  lim=np.array([a.get_ylim() for a in aa]);[a.set_ylim(lim[:,0].min(),lim[:,1].max()) for a in aa]
  f.text(x+.251,.391,'Time from BLA trough (ms)',ha='center')
  label(f,x,.33,'DE'[j],kind+'   ·   real − shuffle')
  ax=axes(f,x+.065,.1,.34,.18)
  sub=stats[stats.type==('interneuron' if ty==2 else 'pyramidal')]
  ax.axhline(0,color=muted,lw=1,ls='--')
  for i,r in enumerate(sub.itertuples()):
   c=rats[r.rat];xx=np.array([0,1])+.042*np.sin(34*i)
   ax.plot(xx,[r.pre,r.post],lw=.85,color=c,alpha=.38)
   ax.scatter(xx,[r.pre,r.post],s=22,color=c,edgecolors='white',lw=.4,zorder=3)
  for b,key in enumerate(['pre','post']):
   ax.plot([b-.13,b+.13],[sub[key].median()]*2,color=ink,lw=3,zorder=5)
  ps=['0.155','0.020','0.0552'] if ty==2 else ['0.991','0.679','0.7140']
  ax.set(xlim=(-.36,1.36),xticks=[0,1],xticklabels=[f'Pre\nP = {ps[0]}',f'Post\nP = {ps[1]}'],ylabel='Δ firing rate (Hz/unit)')
  ax.set_title('Paired P = '+ps[2],fontsize=10)
 handles=[Line2D([],[],color=ink,label='Real'),Line2D([],[],ls='--',color=muted,label='Shuffle')]
 f.legend(handles=handles,loc='center',bbox_to_anchor=(.855,.658),ncol=2,fontsize=9,handlelength=1.5,columnspacing=1)
 f.legend(handles=[Line2D([],[],marker='o',ls='',color=c,label=r) for r,c in rats.items()],ncol=3,loc='center',bbox_to_anchor=(.22,.023))
 f.text(.54,.018,'Median bars   /   P below each phase vs. shuffle, unadjusted',fontsize=9,color=muted)
 save(f,'fig1')
def fig2(v,curves,cache):
 f=plt.figure(figsize=(11,9.5))
 header(f,'Single-unit responses to isolated BLA ripples','Interneurons    /    106 matched units    /    27 sessions    /    NREM + REM sleep')
 good=pd.read_csv(Q/'05_summary/counts.csv').query('qc == 1').session
 down=v[(v.post_class<0)&v.session.isin(good)]
 example=down.loc[(down.post_z-down.post_z.median()).abs().idxmin()]
 label(f,.043,.873,'A','Example interneuron')
 f.text(.076,.84,f'{example.session}   /   shank {example.shank}   /   cluster {example.cluster}',color=muted)
 k=example.name;d=cache[example.session];r=int(example.row)-1
 aa=[];maps=[]
 label(f,.53,.873,'B','All interneurons')
 f.text(.563,.84,'Same unit order in both phases',color=muted)
 for b,name in enumerate(['Pre','Post']):
  x=.098+b*.208
  ax=axes(f,x,.666,.186,.122);shade(ax)
  ev,bi,w=d['raster'][r,b].T
  ids=np.linspace(1,d['n'][b,0],min(100,d['n'][b,0])).round().astype(int)
  ok=np.isin(ev,ids)
  ax.scatter(t[bi[ok].astype(int)-1],np.searchsorted(ids,ev[ok])+1,s=4,c=ink,marker='|',lw=.7)
  ax.set(ylim=(len(ids)+1,0),xticks=[],yticks=[1,len(ids)])
  ax.set_title(name,color=colors[b],fontsize=11)
  if not b: ax.set_ylabel('Event')
  else:ax.tick_params(labelleft=False)
  ax=axes(f,x,.495,.186,.145);shade(ax);aa.append(ax)
  z=curves[k,:,:,b];lo,hi=np.quantile(z[:,1:],[.025,.975],axis=1)
  ax.fill_between(t,lo,hi,color='#d7dfe6',alpha=.7,lw=0)
  ax.plot(t,z[:,1:].mean(1),'--',color=muted,lw=1.3)
  ax.plot(t,z[:,0],color=colors[b],lw=1.8)
  if not b:ax.set_ylabel('Rate (Hz)')
  else:ax.tick_params(labelleft=False)
  ax=axes(f,.582+b*.195,.495,.171,.293)
  y=curves[:,:,:,b]
  score=(y[:,:,0]-y[:,:,1:].mean(2))/np.maximum(y[:,:,1:].std(2,ddof=1),1e-8)
  im=ax.imshow(score,extent=(-250,250,len(y)+.5,.5),aspect='auto',interpolation='nearest',vmin=-3,vmax=3,cmap='RdBu_r')
  ax.axvline(0,color=ink,ls=':',lw=.65)
  ax.set(yticks=[1,25,50,75,106],xticks=[-200,0,200]);ax.set_title(name,color=colors[b],fontsize=11)
  if not b:ax.set_ylabel('Unit')
  else:ax.tick_params(labelleft=False)
 lim=max(a.get_ylim()[1] for a in aa)
 for a in aa:a.set_ylim(0,lim)
 for x in [.294,.765]:f.text(x,.441,'Time from BLA trough (ms)',ha='center')
 cb=f.colorbar(im,cax=axes(f,.961,.495,.011,.293),ticks=[-3,0,3])
 cb.ax.set_title('Z',fontsize=10)
 label(f,.043,.38,'C','Modulation classes')
 label(f,.53,.38,'D','Paired modulation scores')
 ax=axes(f,.105,.115,.33,.22)
 palette=[blue,'#dce3e9',red]
 for b,col in enumerate(['pre_class','post_class']):
  bottom=0
  for val,c in zip([-1,0,1],palette):
   n=(v[col]==val).sum();h=n*100/len(v)
   ax.bar(b,h,bottom=bottom,color=c,width=.54)
   if n:ax.text(b,104 if val==1 else bottom+h/2,str(n),color=red if val==1 else ink if val==0 else 'white',weight='bold',ha='center',va='center',fontsize=9)
   bottom+=h
 ax.set(ylim=(0,109),xlim=(-.62,1.62),xticks=[0,1],xticklabels=['Pre','Post'],ylabel='Units (%)')
 f.legend(handles=[Line2D([],[],marker='s',ls='',color=c,label=l) for c,l in zip(palette,['Down','Not significant','Up'])],ncol=3,loc='center',bbox_to_anchor=(.27,.054),columnspacing=.9,handletextpad=.25)
 ax=axes(f,.607,.112,.316,.223)
 lim=max(4,np.ceil(v[['pre_z','post_z']].abs().max().max())+.25)
 ax.plot([-lim,lim],[-lim,lim],ls='--',lw=1,color=muted)
 ax.axhline(0,c=pale);ax.axvline(0,c=pale)
 for val,c in [(0,'#9baebf'),(-1,blue),(1,red)]:
  w=v[v.post_class==val]
  ax.scatter(w.pre_z,w.post_z,s=34,c=c,edgecolors='white',lw=.5)
 ax.set(xlim=(-lim,lim),ylim=(-lim,lim),xlabel='Pre modulation Z',ylabel='Post modulation Z')
 f.text(.765,.02,'Color indicates Post class   /   BH–FDR q < 0.05',ha='center',fontsize=9,color=muted)
 panel_e(f,v)
 save(f,'fig2')
 print('Example',example.session,example.shank,example.cluster)
def panel_e(f,v):
 stats=pd.read_csv(P/'hpc_swr/statistics.csv')
 if stats.holm.min()>=.05:return
 for j,x in enumerate([pd.read_csv(P/'hpc_swr/sessions.csv').down_hz, pd.read_csv(P/'hpc_swr/sessions.csv').eval('down_hz - other_hz')]):
  np.testing.assert_allclose(wilcoxon(x.dropna(),method='exact').pvalue,stats.p[j])
 r=pd.read_csv(P/'hpc_swr/sessions.csv')
 # Retain the dimensions and typography of A–D above the additional row.
 scale=9.5/12.5
 f.set_size_inches(11,12.5)
 def y(z):return 1-(1-z)*scale
 for ax in f.axes:
  x0,y0,w,h=ax.get_position().bounds
  ax.set_position([x0,y(y0),w,h*scale])
 for txt in f.texts:
  x0,y0=txt.get_position();txt.set_position((x0,y(y0)))
 f.legends[0].set_bbox_to_anchor((.27,y(.054)))
 label(f,.043,.227,'E','Post sleep   /   Hippocampal SWR modulation')
 ax=axes(f,.105,.054,.34,.137)
 ax.axhline(0,ls='--',color=muted,lw=.9)
 for i,row in enumerate(r.query('down>0').itertuples()):
  xx=np.array([0,1])+.055*np.cos(i*4)
  c=rats[row.session[:5]]
  ax.plot(xx,[row.down_hz,row.other_hz],color=c,lw=1,alpha=.6)
  ax.scatter(xx,[row.down_hz,row.other_hz],color=c,s=28,zorder=3)
 ax.set(xticks=[0,1],xticklabels=['BLA-down','Other INTs'],xlim=(-.35,1.35),ylabel='SWR Δ rate (Hz/unit)')
 ax.set_title('Session means',fontsize=10)
 ax=axes(f,.58,.054,.366,.137);ax.axis('off')
 down=v.query('post_class<0');other=v.query('post_class>=0')
 for i,(name,w) in enumerate([('BLA-down',down),('Other INTs',other)]):
  ax.text(0,.94-i*.21,name,weight='bold',transform=ax.transAxes)
  ax.text(.35,.94-i*.21,f'{sum(w.swr_post_class>0)} / {len(w)} SWR-up units',transform=ax.transAxes)
 for i,txt in enumerate(['BLA-down vs. shift','BLA-down vs. other INTs']):
  ax.text(0,.42-i*.20,txt,transform=ax.transAxes)
  ax.text(.49,.42-i*.20,f'n = {stats.n[i]}   ·   Holm P = {stats.holm[i]:.5f}',transform=ax.transAxes)
 f.text(.58,.044,'Stage-QC subset   /   BLA-down vs. shift: Holm P = 0.0625',color=muted,fontsize=9)

def check(write_tables=True):
 stats=pd.read_csv(Q/'sessions.csv').query("stage=='Total' and metric=='Hz' and primary==1")
 cache={};data={1:[],2:[]};curves=[];checks=[]
 for path in sorted((P/'cache').glob('*.mat')):
  s=path.stem;d=loadmat(path);n=d['n'][:,0].astype(float)
  if n.min()<20:continue
  cache[s]=d
  y=d['curves']/(n*.01)
  np.testing.assert_allclose(d['curves'][:,20:30,0,:].sum(1),d['realC'][:,:,0])
  for ty in [1,2]:
   m=d['cells'][:,4]==ty
   w=y[m].mean(0)
   data[ty].append(np.stack([w[:,0,:],w[:,1:,:].mean(1)],axis=1))
   if ty==2: curves.extend(y[m])
   diff=(d['realC'][m,:,0]-d['nullC'][m,:,:,0].mean(1))/(n*.1)
   kind=['pyramidal','interneuron'][ty-1]
   ref=stats[(stats.session==s)&(stats.type==kind)]
   np.testing.assert_allclose(diff.mean(0),ref[['pre','post']].values[0],atol=1e-8)
  for mode in [0,1]:
   for b in [0,1]:
    r=d['realC'][:,b,mode,None];h=d['nullC'][:,:,b,mode]
    p=np.minimum(1,2*(1+np.minimum((h>=r).sum(1),(h<=r).sum(1)))/10001)
    checks.append(pd.DataFrame({'session':s,'row':np.arange(len(p))+1,'type':d['cells'][:,4],'phase':['pre','post','swr_pre','swr_post'][2*mode+b],'p':p}))
 print('Verified group contrasts:',len(cache))
 assert len(cache)==27
 u=pd.read_csv(P/'fig2/units.csv')
 for (ty,ph),g in pd.concat(checks).groupby(['type','phase']):
  if ty==1 and ph.startswith('swr'):continue
  z=g.merge(u,on=['session','row','type'],validate='1:1')
  z=z[z[ph+'_q'].notna()]
  np.testing.assert_allclose(false_discovery_control(z.p),z[ph+'_q'],atol=1e-10)
 v=u.query('type==2').reset_index(drop=True)
 assert list(v.session)==[s for s,d in cache.items() for _ in range(sum(d['cells'][:,4]==2))]
 if write_tables: stats.to_csv(P/'fig1/sessions.csv',index=False)
 rows=[]
 for ty in (1,2):
  y=smooth(np.array(data[ty]),1.5,axis=1)
  for b,phase in enumerate(['Pre','Post']):
   for j,trace in enumerate(['real','shuffle']):
    z=y[:,:,j,b]
    rows.append(pd.DataFrame(dict(type=ty,phase=phase,trace=trace,ms=t,hz=z.mean(0),sem=sem(z,axis=0))))
 if write_tables: pd.concat(rows).to_csv(P/'fig1/peth.csv',index=False)
 fig1(data,stats)
 fig2(v,smooth(np.array(curves),1.5,axis=1),cache)
if __name__=='__main__':check()
