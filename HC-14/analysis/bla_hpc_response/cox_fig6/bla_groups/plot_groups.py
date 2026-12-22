"""Plot BLA-triggered HPC triplets, session coverage and paired scalar comparisons."""
from pathlib import Path
import csv
import os
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from matplotlib.patches import Rectangle
import numpy as np
from scipy.io import loadmat

OUT = Path(os.environ['HC14_GROUP_OUTPUT'])
INK, MUTED = '#193347','#496777'
RATS = ['#007f86','#b56326','#7052a1']
GROUP = ['#506b80','#c0542b','#137c77']
NAMES = ['孤立','BLA 领先','HPC 领先']
TAGS = ['isolated','BLA_first','HPC_first']
HEAT = colors.LinearSegmentedColormap.from_list('heat',['#f6f5ef','#bedde0','#389d9c','#005066'])
DIV = colors.LinearSegmentedColormap.from_list('signed',['#255893','#83b8d2','#f9f8f4','#f4b172','#a22b22'])
plt.rcParams.update({'font.family':['DejaVu Sans','Hiragino Sans GB','Heiti SC'],
   'font.size':10,'text.color':INK,'axes.labelcolor':MUTED,'axes.titlecolor':INK,
   'axes.edgecolor':'#b9cbd3','axes.spines.top':False,'axes.spines.right':False,
   'xtick.color':MUTED,'ytick.color':MUTED,'axes.unicode_minus':False,'svg.fonttype':'path'})

def read(name):
    """Return the named MATLAB table as a sequence of text records."""
    with (OUT/(name+'.csv')).open(encoding='utf-8-sig') as src:
        return list(csv.DictReader(src))

def save(fig,name,vector=True):
    """Write PNGs for all panels and SVGs for the three overview figures."""
    fig.savefig(OUT/(name+'.png'),dpi=170 if vector else 120,facecolor='white')
    if vector:
        fig.savefig(OUT/(name+'.svg'),facecolor='white')
    plt.close(fig)

def title(fig,heading,sub):
    """Add a consistent title and methods subtitle."""
    fig.text(.052,.96,heading,fontsize=19,weight='bold',va='top')
    fig.text(.052,.913,sub,color=MUTED,fontsize=11,va='top')

def profiles(paths,overview):
    """Show full maps per session or equally weighted animal means of balanced maps."""
    data=[loadmat(p) for p in paths]
    first=data[0]
    rats=np.array([p.stem[:5] for p in paths])
    fmt='_equal' if overview else ''
    def arrays(key):
        """Average within animals first so each contributes one trace."""
        a=np.array([d[key+fmt] for d in data])
        return np.array([a[rats==r].mean(0) for r in np.unique(rats)])
    erp,power,itpc=[arrays(k) for k in ('erp','power','itpc')]
    freq,et,t=[first[k].ravel() for k in ('freq','erp_ms','tf_ms')]
    hi=freq>=100
    hp=power[:,:,hi,:].mean(2)
    fig,axs=plt.subplots(4,3,figsize=(15,12),gridspec_kw={'height_ratios':[1,1.13,1.13,.93]})
    fig.subplots_adjust(left=.075,right=.915,bottom=.12,top=.817,wspace=.15,hspace=.47)
    if overview:
        title(fig,'BLA ripple 峰附近的海马响应',
              f'{len(paths)} 个 session · 组内等量抽样 200 次，先在每只鼠内平均，再对三只鼠等权平均。细线为每只鼠，粗线为跨鼠均值。')
        for j,r in enumerate(np.unique(rats)):
            fig.text(.077+j*.117,.859,'━  '+r,color=RATS[j],weight='bold')
        fig.text(.461,.859,'虚线为 BLA 包络峰，灰色区域为分组窗口 ±50 ms',color=MUTED)
    else:
        title(fig,paths[0].stem+'    /    BLA ripple 触发的海马响应',
              '使用各组全部事件。组间事件数不同，原始 ITPC 和 ERP 幅度受样本量影响。单事件的 ITPC 不可估计。')
    vmax=max(.1,np.ceil(np.nanpercentile(abs(power.mean(0)),99.85)*10)/10)
    imax=min(1,np.ceil(np.nanpercentile(itpc.mean(0),99.85)*20)/20)
    for g in range(3):
        count='' if overview else f"   n = {first['N'][0,g]:,}"
        axs[0,g].set_title(NAMES[g]+count,fontsize=14,pad=13,weight='bold',color=GROUP[g])
        for row,wave,x,lim in [(0,erp,et,750),(3,hp,t,200)]:
            ax=axs[row,g]
            y=wave[:,:,abs(x)<=lim]
            if overview:
                for a,u in enumerate(wave):
                    ax.plot(x,u[g],lw=.8,color=RATS[a],alpha=.72)
            ax.plot(x,wave[:,g].mean(0),lw=1.55,color=INK if overview else GROUP[g])
            ax.axvspan(-50,50,color='#e8edef',zorder=-1)
            ax.axhline(0,lw=.65,color='#98acb4')
            ax.axvline(0,ls=':',lw=.9,color=INK)
            pad=.1*max(.01,np.ptp(y))
            ax.set(xlim=(-lim,lim),ylim=(min(0,y.min())-pad,max(0,y.max())+pad))
            ax.set_xticks(np.arange(-lim,lim+1,250 if row==0 else 50))
            if row==3:
                ax.set_xlabel('距 BLA 峰的时间 (ms)')
            if g==0:
                ax.set_ylabel('ERP (ADC)' if row==0 else '100–200 Hz 功率 (Z)')
            else:
                ax.tick_params(labelleft=False)
        step=np.diff(np.log2(freq))[0]/2
        for row,field,cmap,vmin,top,label in [(1,power,DIV,-vmax,vmax,'功率 (Z)'),(2,itpc,HEAT,0,imax,'ITPC')]:
            ax=axs[row,g]
            z=field[:,g].mean(0)
            im=ax.imshow(z,cmap=cmap,origin='lower',aspect='auto',interpolation='nearest',
              extent=[-750,750,np.log2(freq[0])-step,np.log2(freq[-1])+step],
              vmin=vmin,vmax=top,rasterized=True)
            if np.isnan(z).all():
                ax.text(.5,.5,'单事件，无法估计 ITPC',ha='center',transform=ax.transAxes)
            else:
                ax.axvline(0,ls=':',lw=1,color=INK)
            ticks=[.5,2,8,32,100,200]
            ax.set_yticks(np.log2(ticks),[str(v) for v in ticks])
            ax.set_xticks(np.arange(-750,751,250))
            if g==0:
                ax.set_ylabel(label+'   /   频率 (Hz)')
            else:
                ax.tick_params(labelleft=False)
            if g==2:
                p=ax.get_position()
                cb=fig.colorbar(im,cax=fig.add_axes([.93,p.y0,.011,p.height]),extend='both' if row==1 else 'max')
                cb.outline.set_visible(False)
    fig.text(.052,.06,'功率按各频点全部干净 NREM 标准化。各列共用色标，极端值截色。最下一行放大高频功率，注意横轴范围不同。',color=MUTED)
    fig.text(.052,.032,'分组依据 ±50 ms 内最近的海马 ripple。共现组的高频增强和峰值先后受分组定义约束，不能据此推断因果。',color=MUTED)
    save(fig,'profiles' if overview else 'sessions/'+paths[0].stem,overview)

def paired(records):
    """Display paired sessions, individual animal estimates and corrected test results."""
    records=[r for r in records if int(r['primary'])]
    tests={(r['metric'],r['unit']):r for r in read('omnibus') if r['subset']=='primary'}
    sessions=sorted(set(r['session'] for r in records))
    rats=sorted(set(r['rat'] for r in records))
    fields=[('erp_rms','ERP 均方根','ADC'),('power_low','低频功率','NREM Z'),
            ('power_high','高频功率','NREM Z'),('itpc_low','低频相位一致性','ITPC'),
            ('itpc_high','高频相位一致性','ITPC'),('high_post_pre','高频功率后窗减前窗','Δ NREM Z')]
    fig,axs=plt.subplots(2,3,figsize=(15.8,10.5))
    fig.subplots_adjust(left=.074,right=.968,bottom=.153,top=.75,wspace=.32,hspace=.62)
    title(fig,'海马响应的三组配对比较',
          f'{len(sessions)} 个 session · 线段连接同一次记录，圆点为 session，菱形为鼠内均值，黑色横线为三只鼠的等权均值。')
    for j,rat in enumerate(rats):
        fig.text(.06+j*.14,.85,'●  '+rat,color=RATS[j],weight='bold',fontsize=11)
    fig.text(.52,.85,'各面板标注 Friedman 检验经 Holm 校正后的 P 值',color=MUTED)
    for ax,(field,label,unit) in zip(axs.ravel(),fields):
        lookup={(r['session'],r['group']):float(r[field]) for r in records}
        v=np.array([[lookup[s,k] for k in TAGS] for s in sessions])
        agg=[]
        ax.grid(axis='y',color='#e0e9ec',lw=.75)
        ax.set_axisbelow(True)
        for a,rat in enumerate(rats):
            idx=[i for i,s in enumerate(sessions) if s.startswith(rat)]
            xx=np.arange(3)+.13*(a-1)
            for j,offset in zip(idx,np.linspace(-.042,.042,len(idx))):
                ax.plot(xx+offset,v[j],lw=.9,c=RATS[a],alpha=.29)
                ax.scatter(xx+offset,v[j],s=28,fc=RATS[a],ec='white',lw=.55,zorder=4)
            avg=v[idx].mean(0)
            agg.append(avg)
            ax.scatter(xx,avg,marker='D',s=73,fc=RATS[a],ec='white',lw=1.1,zorder=5)
        for i,avg in enumerate(np.mean(agg,axis=0)):
            ax.plot([i-.21,i+.21],[avg,avg],color=INK,lw=2,zorder=6)
        ax.set(xlim=(-.37,2.37),ylabel=unit)
        ax.set_xticks(range(3),NAMES)
        ax.margins(y=.12)
        ax.set_title(label,weight='bold',fontsize=13,pad=28)
        p1,p2=(float(tests[field,k]['holm']) for k in ['rat','session'])
        ax.text(.5,1.035,f'鼠级 {p1:.3g}     /     session 级 {p2:.3g}',transform=ax.transAxes,ha='center',color=MUTED)
    fig.text(.052,.073,'前五项取 BLA 峰 ±100 ms，低频 2–8 Hz，高频 100–200 Hz。右下为补充分析，比较 4 至 48 ms 与 −48 至 −4 ms。',color=MUTED)
    fig.text(.052,.042,'鼠级检验以 3 只鼠为独立单位。同鼠多次记录可能相关，session 级 P 值仅供探索。各组先等量抽样，重复 200 次。',color=MUTED)
    save(fig,'paired')

def inventory(records):
    """Give counts and selected values for every recorded session without exclusions."""
    counts=read('counts')
    lookup={(r['session'],r['group']):r for r in records}
    fields=[('events','事件数'),('erp_rms','ERP 均方根'),('power_low','低频功率'),
            ('power_high','高频功率'),('itpc_low','低频 ITPC'),('itpc_high','高频 ITPC')]
    fig=plt.figure(figsize=(17,10.3))
    title(fig,'全部 session 的事件数与海马响应',
          '每个指标从左至右依次为孤立、BLA 领先、HPC 领先。事件数是原始分组计数，其他指标在同次记录内等量抽取后计算。')
    ax=fig.add_axes([.043,.15,.92,.688])
    ax.set(xlim=(-4.7,20.2),ylim=(len(counts)-.38,-2.5))
    ax.axis('off')
    def put(x,y,value,**kw):
        ax.text(x,y,value,ha=kw.pop('ha','center'),va='center',**kw)
    put(-4.58,-1,'Session',ha='left',color=MUTED)
    put(-.72,-1,'每组 n',color=MUTED)
    for j,r in enumerate(counts):
        if j and counts[j-1]['rat']!=r['rat']:
            ax.axhline(j-.5,color='#819ba6',lw=.9)
        if not int(r['primary']):
            ax.add_patch(Rectangle((-4.65,j-.43),4.55,.86,fc='#fff0d9'))
        put(-4.56,j,r['session']+('*' if int(r['flagged']) else ''),ha='left',fontsize=10)
        put(-.72,j,r['n_equal'],weight='bold')
    for k,(key,label) in enumerate(fields):
        z=np.array([[float(lookup[r['session'],g][key]) for g in TAGS] for r in counts])
        x=3.36*k
        put(x+1.5,-2,label,fontsize=12,weight='bold')
        for i,lab in enumerate(['孤立','B 先','H 先']):
            put(x+i+.5,-1,lab,color=GROUP[i],weight='bold')
        top=np.nanmax(abs(z))
        for j,row in enumerate(z):
            for i,v in enumerate(row):
                pos=x+i
                col='#f0f3f4'
                if np.isfinite(v):
                    if key.startswith('power'):
                        col=DIV(.5+.32*v/top)
                    else:
                        col=HEAT(.05+.45*np.sqrt(max(0,v)/top))
                ax.add_patch(Rectangle((pos+.02,j-.445),.96,.89,fc=col))
                text=f'{v:.0f}' if k<2 else f'{v:.2f}' if k<4 else f'{v:.3f}'
                put(pos+.5,j,text if np.isfinite(v) else '—',fontsize=9.2)
    fig.text(.052,.089,'浅黄标记三组最小事件数不足 10 的记录。* 表示分期质控警告。每组只抽 1 个事件时，ITPC 无法估计。',color=MUTED)
    fig.text(.052,.058,'功率为 NREM Z，橙色为正、蓝色为负。其他列青色越深数值越大，各指标独立定标。ERP 单位为 ADC，ITPC 无量纲。',color=MUTED)
    save(fig,'all_sessions')

if __name__=='__main__':
    (OUT/'sessions').mkdir(exist_ok=True)
    if '--overview' not in sys.argv:
        for p in sorted((OUT/'maps').glob('*.mat')):
            if not (OUT/'sessions'/(p.stem+'.png')).exists():
                profiles([p],False)
    if '--sessions' not in sys.argv:
        selected=[OUT/'maps'/(r['session']+'.mat') for r in read('counts') if int(r['primary'])]
        profiles(selected,True)
        vals=read('session_metrics')
        paired(vals)
        inventory(vals)
