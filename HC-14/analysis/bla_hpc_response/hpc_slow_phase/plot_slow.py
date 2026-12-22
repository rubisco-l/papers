"""Plot the MATLAB phase and ROI summaries. Run with the batch directory."""
from pathlib import Path
import csv
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

OUT = Path(sys.argv[1])
INK, SUB, GREEN, RUST = '#142f40','#4b6474','#007a76','#ad4923'
RATS = ['Rat08','Rat10','Rat11']
COL = ['#007b80','#be5a22','#7655a3']
BANDS = ['0.5-1.5','1.5-4','4-8','2-8']
GROUPS = ['all','isolated']
NAMES = ['全部 BLA ripple','孤立 BLA ripple']
plt.rcParams.update({'font.family':['DejaVu Sans','Hiragino Sans GB','Heiti SC'],
    'font.size':10,'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':'#bacad2',
    'axes.spines.right':False,'axes.spines.top':False,'xtick.color':SUB,'ytick.color':SUB,
    'axes.unicode_minus':False,'svg.fonttype':'path'})

def rows(name):
    """Read a named MATLAB table."""
    with (OUT/(name+'.csv')).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

S = rows('session_stats')
G = rows('group_stats')
U = rows('phase_bins')
sessions = sorted({r['session'] for r in S})
colors = [COL[RATS.index(s[:5])] for s in sessions]

def select(data,group,band,metric=None):
    """Subset the same band and event definition across plot panels."""
    return [r for r in data if r['group']==group and r['band']==band and
            (not metric or r['metric']==metric)]

def group_row(g,b,k):
    """Return the primary equal-animal test."""
    return next(r for r in select(G,g,b,k) if r['scope']=='equal_rat')

def bin_data(g,b,key):
    """Return the session-by-angle matrix in a fixed order."""
    items = select(U,g,b)
    return np.array([[float(r[key]) for r in items if r['session']==s] for s in sessions])

def by_rat(z):
    """Give each rat equal weight, with equal session weights within rat."""
    return np.array([z[[s.startswith(rat) for s in sessions]].mean(0) for rat in RATS])

def title(fig,name,desc):
    """Draw the shared title and caption."""
    fig.text(.045,.96,name,fontsize=19,weight='bold',va='top')
    fig.text(.045,.907,desc,color=SUB,fontsize=11,va='top')

def save(fig,name):
    """Write both print and preview files."""
    for ext in ['png','svg']:
        fig.savefig(OUT/(name+'.'+ext),dpi=170,facecolor='white')
    plt.close(fig)

def roses():
    """Polar event histograms and the corresponding shift frequencies."""
    fig,axes=plt.subplots(2,4,figsize=(14,8.6),subplot_kw={'projection':'polar'})
    fig.subplots_adjust(left=.085,right=.962,bottom=.15,top=.77,hspace=.53,wspace=.34)
    title(fig,'BLA ripple 峰值时刻的海马相位分布',
          '每格 20°，半径为事件百分比。先在各鼠内平均 session，再对三只鼠等权平均。虚线为 10,000 次循环时移均值。')
    theta=np.deg2rad(np.arange(10,360,20))
    fmax=0
    for i,g in enumerate(GROUPS):
        for j,b in enumerate(BANDS):
            ax=axes[i,j]
            h=bin_data(g,b,'events')
            obs=100*by_rat(h/h.sum(1,keepdims=True)).mean(0)
            null=100*by_rat(bin_data(g,b,'shift_events')/h.sum(1,keepdims=True)).mean(0)
            ax.bar(theta,obs,width=np.deg2rad(19),color=[GREEN,RUST][i],alpha=.8)
            ax.plot(np.r_[theta,theta[0]],np.r_[null,null[0]],ls='--',color=INK,lw=1.5)
            ax.set_thetagrids([0,90,180,270],['0°','90°','180°','270°'])
            ax.set_theta_direction(-1)
            ax.grid(alpha=.35)
            ax.tick_params(labelsize=9,pad=0)
            if not i: ax.set_title(b.replace('-','–')+' Hz',pad=15,weight='bold',fontsize=13)
            fmax=max(fmax,obs.max())
            t=group_row(g,b,'MRL')
            ax.text(.5,-.19,f"ΔMRL {float(t['delta']):+.3f}    q {float(t['q']):.4f}",
                    transform=ax.transAxes,ha='center',fontsize=10)
    for ax in axes.ravel():
        ax.set_ylim(0,max(8,np.ceil(fmax)))
        ax.set_rgrids([3,6],['3%','6%'],angle=45,fontsize=8)
    for i,y in enumerate([.646,.273]):
        fig.text(.036,y,['全部事件','孤立事件'][i],ha='center',va='center',rotation=90,
                 color=[GREEN,RUST][i],weight='bold',fontsize=13)
    fig.text(.045,.035,'0° 为记录电位波峰，180° 为波谷。ΔMRL 表示各 session 相位集中度相对时移均值的变化，q 为相位检验的 BH 校正值。',color=SUB)
    save(fig,'rose')

def rates():
    """Exposure-normalized phase rates and individual animal profiles."""
    fig,axes=plt.subplots(2,4,figsize=(14,8.1),sharex=True,sharey=True)
    fig.subplots_adjust(left=.085,right=.97,top=.75,bottom=.16,hspace=.38,wspace=.18)
    title(fig,'按海马相位占用时间校正后的 BLA ripple 发生率',
          '相对发生率 = 事件比例 / 有效时间比例。1 对应按时间占用预期的水平，灰色虚线为循环时移对照。')
    x=np.arange(-10,371,20)
    for i,g in enumerate(GROUPS):
        for j,b in enumerate(BANDS):
            ax=axes[i,j]
            for name,lw,c,ls in [('relative_rate',2.2,INK,'-'),('shift_rate',1.6,'#7b8991','--')]:
                z=by_rat(bin_data(g,b,name))
                z=np.c_[z[:,-1],z,z[:,0]]
                if name=='relative_rate':
                    for line,col in zip(z,COL): ax.plot(x,line,c=col,lw=1.2,alpha=.83)
                ax.plot(x,z.mean(0),c=c,lw=lw,ls=ls)
            ax.axvline(180,c=SUB,ls=':',alpha=.6)
            ax.set_xlim(0,360)
            ax.set_xticks([0,90,180,270,360])
            ax.grid(axis='y',alpha=.18)
            if not i: ax.set_title(b.replace('-','–')+' Hz',fontsize=13,weight='bold')
            if not j: ax.set_ylabel(NAMES[i]+'\n相对发生率')
            if i: ax.set_xlabel('相位 (°)')
    fig.legend([Line2D([],[],c=c) for c in COL+[INK]],RATS+['三鼠平均'],ncol=4,
               loc='upper left',bbox_to_anchor=(.04,.857),frameon=False)
    fig.text(.045,.044,'波峰为 0° / 360°，波谷为 180°。每个 session 在睡眠 epoch 内按事件数加权相位占用时间。曲线仅连接 20° 分箱中心。',color=SUB)
    save(fig,'phase_rate')

def heatmaps():
    """Plot each session on identical angle and rate scales."""
    fig,axes=plt.subplots(2,4,figsize=(15,14))
    fig.subplots_adjust(left=.139,right=.917,top=.83,bottom=.087,hspace=.24,wspace=.15)
    title(fig,'逐 session 的相位偏好','颜色表示相位占用校正后的相对发生率。黑点为 MRL 经 FDR 校正后达标的平均相位，星号为分期质控警告。')
    cmap=LinearSegmentedColormap.from_list('rates',['#2e67a2','#f7f7f3','#bd4824'])
    for i,g in enumerate(GROUPS):
        for j,b in enumerate(BANDS):
            ax=axes[i,j]
            z=bin_data(g,b,'relative_rate')
            im=ax.imshow(z,aspect='auto',cmap=cmap,vmin=.35,vmax=1.65,extent=(0,360,len(z)-.5,-.5),interpolation='nearest')
            t=sorted(select(S,g,b,'MRL'),key=lambda r:r['session'])
            for y,row in enumerate(t):
                if float(row['q'])<.05:
                    ax.scatter(float(row['preferred_deg']),y,s=18,c=INK,edgecolors='white',lw=.6)
                if y and sessions[y][:5]!=sessions[y-1][:5]: ax.axhline(y-.5,c=INK,lw=.8)
            ax.set_xticks([0,90,180,270,360])
            ax.set_yticks([])
            if not j: ax.set_yticks(range(len(t)),[r['session']+('*' if int(r['flagged']) else '') for r in t],fontsize=8.8)
            ax.set_title(b.replace('-','–')+' Hz',weight='bold')
    for i,y in enumerate([.865,.455]): fig.text(.045,y,NAMES[i],color=[GREEN,RUST][i],weight='bold',fontsize=13)
    fig.colorbar(im,cax=fig.add_axes([.936,.29,.012,.31]),extend='both',ticks=[.4,.7,1,1.3,1.6])
    fig.text(.045,.028,'同一色标用于所有面板。横坐标为海马相位 (°)。孤立事件及其对照均排除 ±50 ms 内有海马 ripple 峰的时间点。',color=SUB)
    save(fig,'heatmap')

def preferred():
    """Plot unpooled circular means, with radius equal to raw MRL."""
    fig,axes=plt.subplots(2,4,figsize=(14,8.7),subplot_kw={'projection':'polar'})
    fig.subplots_adjust(left=.082,right=.96,top=.76,bottom=.13,hspace=.39,wspace=.35)
    title(fig,'各 session 的偏好相位与集中度',
          '角度表示平均相位，半径表示 MRL。实心点为时移检验经 FDR 校正后 q < 0.05 的记录，空心点为其余记录。')
    lim=np.ceil(max(float(r['observed']) for r in S if r['metric']=='MRL')*10)/10
    for i,g in enumerate(GROUPS):
        for j,b in enumerate(BANDS):
            ax=axes[i,j]
            for r in select(S,g,b,'MRL'):
                col=COL[RATS.index(r['rat'])]
                ax.scatter(np.deg2rad(float(r['preferred_deg'])),float(r['observed']),
                            s=30,edgecolors=col,facecolors=col if float(r['q'])<.05 else 'white',lw=1,alpha=.9)
            ax.set_theta_direction(-1)
            ax.set_thetagrids([0,90,180,270],['0°','90°','180°','270°'])
            ax.set_ylim(0,lim)
            ax.set_rgrids(np.arange(.1,lim+.001,.1),angle=45,fontsize=8)
            ax.grid(alpha=.25)
            ax.tick_params(pad=0,labelsize=9)
            if not i: ax.set_title(b.replace('-','–')+' Hz',weight='bold',fontsize=13,pad=14)
    for j,r in enumerate(RATS):
        fig.text(.052+.123*j,.832,'●  '+r,color=COL[j],weight='bold')
    for i,y in enumerate([.63,.26]):
        fig.text(.037,y,['全部事件','孤立事件'][i],rotation=90,va='center',weight='bold',color=[GREEN,RUST][i],fontsize=13)
    fig.text(.045,.039,'所有面板使用同一尺度。事件较少时 MRL 可能偏大。统计检验使用与真实事件数相等的循环时移对照。',color=SUB)
    save(fig,'preferred')

def effects():
    """Paired session effects and within-animal means for both outcomes."""
    fig,axes=plt.subplots(1,2,figsize=(12.6,6.6))
    fig.subplots_adjust(left=.095,right=.969,top=.705,bottom=.225,wspace=.28)
    title(fig,'海马 2–8 Hz 功率与相位一致性的变化',
          'BLA ripple 包络峰前后 100 ms 内，真实事件减去 10,000 次时移均值。每条线连接同一 session，菱形为各鼠均值。')
    for j,r in enumerate(RATS): fig.text(.052+.14*j,.817,'●  '+r,color=COL[j],weight='bold')
    for ax,key,lab in zip(axes,['power','ITPC'],['功率差（NREM 标准差）','ITPC 差']):
        data=np.array([[float(r['delta']) for r in sorted(select(S,g,'2-8',key),key=lambda r:r['session'])] for g in GROUPS]).T
        ax.axhline(0,c=SUB,ls='--',lw=1)
        for j,rat in enumerate(RATS):
            ix=[q for q,s in enumerate(sessions) if s.startswith(rat)]
            x=np.arange(2)+.155*(j-1)
            for r,off in zip(ix,np.linspace(-.045,.045,len(ix))):
                ax.plot(x+off,data[r],'-o',c=COL[j],lw=.7,alpha=.43,ms=4)
            ax.scatter(x,data[ix].mean(0),marker='D',color=COL[j],edgecolors='white',s=80,zorder=4)
        ax.set_xlim(-.36,1.36)
        ax.set_ylabel(lab)
        ax.set_xticks([0,1],NAMES)
        ax.set_title('时频功率' if key=='power' else '相位一致性 (ITPC)',weight='bold',fontsize=13)
        for i,g in enumerate(GROUPS):
            t=group_row(g,'2-8',key)
            ax.text(i,-.175,f"Δ {float(t['delta']):+.4f}   q {float(t['q']):.4f}",
                    transform=ax.get_xaxis_transform(),ha='center',weight='bold')
    fig.text(.045,.04,'Δ 为三只动物等权的平均差。q 检验本批记录中相对于循环时移的增强，不能视为动物总体检验。两组事件存在重叠。',color=SUB)
    save(fig,'effects')

if __name__=='__main__':
    roses()
    rates()
    heatmaps()
    preferred()
    effects()
