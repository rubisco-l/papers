"""Draw descriptive Cox panels from MATLAB exports without pooling events."""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors as colors
from matplotlib.patches import Rectangle
from matplotlib.ticker import FuncFormatter
import numpy as np
from scipy.io import loadmat

plt.rcParams.update({"font.family": ["DejaVu Sans", "Hiragino Sans GB", "Heiti SC"],
                     "text.color": "#162f40", "axes.labelcolor": "#334f61",
                     "xtick.color": "#455f6f", "ytick.color": "#455f6f",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b8c9d1", "axes.unicode_minus": False,
                     "font.size": 10, "svg.fonttype": "path"})
INK, SUB = "#162f40", "#516e7d"
ACCENT = ["#086e79", "#af502b"]
RATS = ["#1a8890", "#bd6533", "#735fa3"]
LABELS = ["HPC → BLA", "BLA → HPC"]
DIRS = ["HPC_to_BLA", "BLA_to_HPC"]
CM = colors.LinearSegmentedColormap.from_list("signed", ["#23558a","#72b4ce","#f8f8f3","#f2aa78","#9e3327"])

def records(path):
    """Return the tidy session rows produced by summarize_cox_all."""
    with path.open(encoding="utf-8-sig") as src:
        return list(csv.DictReader(src))

def finish(fig, out, name):
    """Save a high-resolution preview and a scalable copy."""
    fig.savefig(out/(name+'.png'), dpi=180, facecolor="white")
    fig.savefig(out/(name+'.svg'), facecolor="white")
    plt.close(fig)

def headline(fig, title, subtitle):
    """Set a common headline and explanatory line."""
    fig.text(.052,.96,title,fontsize=20,weight="bold",va="top")
    fig.text(.052,.918,subtitle,fontsize=11,va="top",color=SUB)

def matrix(rows, out):
    """Show counts and paired pass/fail outcomes under each control."""
    sessions = sorted({r['session'] for r in rows})
    keys = ["erp_max","spectrum_max","power","power_spw","power_ripple",
            "itpc","itpc_spw","itpc_ripple","pac","pac_roi"]
    n = len(sessions)
    fig = plt.figure(figsize=(15.2,max(10.6,4.3+.35*n)))
    headline(fig,"各 session 的跨区响应与耦合",
             f"{n} 个 session   /   左格为随机事件对照，右格为循环时移对照。深色表示达标，浅灰表示未达标。dPAC 单格为连续 NREM 检验。")
    for r,direction in enumerate(DIRS):
        ax = fig.add_axes([.047+.466*r,.16,.445,.68])
        data = {(s['session'],s['model']):s for s in rows if s['direction']==direction}
        ax.set(xlim=(-4.55,10.1),ylim=(n+1.6,-3.0))
        ax.axis("off")
        def put(x,y,text,**kwargs):
            ax.text(x,y,text,ha=kwargs.pop('ha','center'),va='center',**kwargs)
        put(-4.45,-2.5,LABELS[r],ha="left",color=ACCENT[r],fontsize=15,weight="bold")
        put(-4.45,-.96,"Session",ha="left",color=SUB)
        put(-.2,-.96,"事件数",ha="right",color=SUB)
        for x,label,width in [(.5,'ERP',1),(1.5,'频谱',1),(3.5,'功率',3),(6.5,'ITPC',3),(9,'dPAC',2)]:
            put(x,-1.85,label,weight="bold")
            ax.plot([x-width/2+.07,x+width/2-.07],[-1.49]*2,color="#bfcfd6",lw=1)
        for i,label in enumerate(["全时","全频","全图","低频","高频","全图","低频","高频","全图","指定"]):
            put(i+.5,-.93,label,fontsize=9,color=SUB)
        totals = np.zeros((len(keys),2),int)
        for j,s in enumerate(sessions):
            a = data[s,'random']
            if j and sessions[j-1][:5]!=s[:5]:
                ax.axhline(j-.5,color="#a0b6c0",lw=.85)
            put(-4.45,j,s+("*" if int(a['flagged']) else ""),ha="left",fontsize=9.2)
            put(-.22,j,f"{int(a['events']):,}",ha="right",fontsize=9.2,color=SUB)
            for i,key in enumerate(keys):
                for side,model in enumerate(['random'] if i>=8 else ['random','shift']):
                    hit = int(data[s,model][key])
                    totals[i,side] += hit
                    ax.add_patch(Rectangle((i+.08+.45*side,j-.375),.84 if i>=8 else .39,.75,
                                           fc=ACCENT[r] if hit else '#e2eaef',ec="none"))
        for u,lab in enumerate(["随机事件 / dPAC","循环时移"]):
            put(-.22,n+.13+u*.94,lab,ha="right",fontsize=9.2,color=SUB)
            for i in range(10 if u==0 else 8):
                put(i+.5,n+.13+u*.94,str(totals[i,u]),color=ACCENT[r],weight="bold",fontsize=10.5)
    fig.text(.052,.108,"ERP 和频谱按全轴最大统计量的经验 P < 0.05 着色。功率和 ITPC 全图采用 |Z| ≥ 5 的簇，低频与高频要求正簇与 ±100 ms 范围相交。",fontsize=10)
    fig.text(.052,.077,"低频为 2–8 Hz，高频为 100–200 Hz。dPAC 要求簇 P < 0.05，指定区域为低频相位 × 高频振幅。相交不代表整个区域显著。",fontsize=10)
    fig.text(.052,.046,"* 自动睡眠分期质控警告。箭头表示触发区 → 记录区，dPAC 中表示相位区 → 振幅区。每个方向单独计数。",color=SUB,fontsize=10)
    finish(fig,out,'session_matrix')

def profiles(out):
    """Display within-animal and across-animal medians of the main analysis."""
    maps = loadmat(out/'figure_data.mat',simplify_cells=True)['maps']
    assert int(maps['shift_draws'])==10000, 'Regenerate shift profiles first'
    rat = np.array([s.strip() for s in maps['rat']])
    rats = np.unique(rat)
    freq = maps['freq']
    assert list(maps['directions']) == DIRS
    fig,axes = plt.subplots(5,2,figsize=(13.2,15.3),gridspec_kw={'height_ratios':[1,1,1.25,1.25,1.38]})
    fig.subplots_adjust(left=.09,right=.91,top=.842,bottom=.09,hspace=.52,wspace=.24)
    headline(fig,"NREM 睡眠中的双向跨区响应","前四项使用 10,000 次循环时移，dPAC 单独检验。先取鼠内逐点中位数，再取三只鼠的中位数。")
    for j,s in enumerate(rats):
        fig.text(.09+.125*j,.88,"━  "+s,color=RATS[j],weight="bold")
    fig.text(.49,.88,"━  跨鼠中位数",weight="bold")
    def tick_log(ax,dim='y'):
        ticks = [.5,2,8,32,100,200]
        getattr(ax,'set_'+dim+'ticks')(np.log2(ticks),[str(v) for v in ticks])
    for k,(key,title) in enumerate(zip(["erp","spec","power","itpc","pac"],
                                        ["i   ERP 差值 · ADC","ii   频谱 Z","iii   功率 · Hz","iv   ITPC · Hz","v   振幅 · Hz"])):
        values = np.array([np.median(maps[key][rat==s],axis=0) for s in rats])
        med = np.median(values,axis=0)
        lim = max(.1,np.nanpercentile(abs(med),99.7))
        lim = np.ceil(lim*10)/10
        for r,ax in enumerate(axes[k]):
            ax.set_ylabel(title)
            if k == 0:
                ax.set_title(LABELS[r],color=ACCENT[r],fontsize=14,weight="bold",pad=10)
            if k<2:
                x = maps['erp_t']*1000 if k==0 else maps['spec_f']
                ax.axhline(0,c="#b9c6cb",lw=.8)
                if k==0:
                    ax.axvline(0,c="#9faeb5",ls=":",lw=.9)
                else:
                    ax.set_xscale("log")
                    ax.axvspan(2,8,color="#e7eff0")
                    ax.set_xticks([.5,1,2,4,8,16,32,64,128,200])
                    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:g}"))
                for j,v in enumerate(values):
                    ax.plot(x,v[...,r],color=RATS[j],lw=.95,alpha=.85)
                ax.plot(x,med[...,r],color=INK,lw=1.65)
                ax.set_xlim(x.min(),x.max())
                v0,v1 = np.nanmin(values),np.nanmax(values)
                ax.set_ylim(v0-.08*(v1-v0),v1+.08*(v1-v0))
                ax.set_xlabel("距触发峰时间 (ms)" if k==0 else "频率 (Hz)")
            else:
                dx = np.diff(np.log2(freq))[0]/2
                y0,y1 = np.log2(freq[[0,-1]])+[-dx,dx]
                x0,x1 = (-750,750) if k<4 else (y0,y1)
                im = ax.imshow(med[...,r],origin='lower',extent=[x0,x1,y0,y1],aspect='auto',
                               interpolation='nearest',cmap=CM,vmin=-lim,vmax=lim,rasterized=True)
                tick_log(ax)
                if k<4:
                    ax.axvline(0,c=INK,ls=":",lw=.85)
                    ax.set_xlabel("距触发峰时间 (ms)")
                else:
                    tick_log(ax,'x')
                    ax.set_xlabel("相位频率 (Hz)")
                    ax.add_patch(Rectangle((1,np.log2(100)),2,1,fill=False,ec=INK,lw=1.3))
                if r==1:
                    pos = ax.get_position()
                    cb = fig.colorbar(im,cax=fig.add_axes([.926,pos.y0,.011,pos.height]),extend='both')
                    cb.set_label("dPAC Z" if k==4 else "Z")
                    cb.outline.set_visible(False)
            if k in (0,2,3):
                ax.set_xticks([-750,-500,-250,0,250,500,750])
            ax.tick_params(labelsize=9,length=3)
    fig.text(.052,.033,"ERP 为观测减替代均值。频谱阴影标出 2–8 Hz。末行方框标出 2–8 Hz 相位与 100–200 Hz 振幅，白色为空缺的无效频率对。",color=SUB)
    finish(fig,out,'cox_profiles')

def effects(rows, out):
    """Show paired session data, marginal IQRs, and per-animal medians."""
    pac = {(x['direction'],x['session']):x['pac_roi_z'] for x in rows if x['model']=='random'}
    rows = [dict(x,pac_roi_z=pac[x['direction'],x['session']]) for x in rows if x['model']=='shift']
    sessions = sorted({x['session'] for x in rows})
    rats = sorted({x['rat'] for x in rows})
    fields = [('power_spw_delta','低频功率差','NREM 标准差'),
              ('power_ripple_delta','高频功率差','NREM 标准差'),
              ('pac_roi_z','低频相位 × 高频振幅','平均 dPAC Z'),
              ('itpc_spw_delta','低频 ITPC 差','ITPC'),
              ('itpc_ripple_delta','高频 ITPC 差','ITPC'),
              ('events','纳入触发事件','个数 · 对数刻度')]
    fig, axes = plt.subplots(2,3,figsize=(15,9.6))
    fig.subplots_adjust(left=.075,right=.97,bottom=.15,top=.803,hspace=.41,wspace=.32)
    headline(fig,"同一 session 两个方向的效应大小",
             "功率和 ITPC 取 ±100 ms 内观测与 10,000 次循环时移均值之差，按频点和时间点平均。dPAC 使用连续 NREM 的频率对均值。")
    for j,rat in enumerate(rats):
        fig.text(.052+.115*j,.851,'●  '+rat,color=RATS[j],weight="bold")
    fig.text(.43,.851,"细线连接同一 session，箱体为四分位距，横线为中位数，菱形为各鼠中位数",color=SUB)
    for ax,(key,title,unit) in zip(axes.flat,fields):
        lookup = {(x['direction'],x['session']):float(x[key]) for x in rows}
        vals = np.array([[lookup[d,s] for d in DIRS] for s in sessions])
        if key=='events':
            ax.set_yscale('log')
        else:
            ax.axhline(0,color="#aebfc5",lw=1,ls="--")
        ax.set_axisbelow(True)
        ax.grid(axis='y',alpha=.38,color='#cad7df')
        for i,rat in enumerate(rats):
            ix = [j for j,s in enumerate(sessions) if s.startswith(rat)]
            for j,off in zip(ix,np.linspace(-.04,.04,len(ix))):
                xx = np.array([0,1])+(i-1)*.125+off
                ax.plot(xx,vals[j],c=RATS[i],alpha=.28,lw=.9)
                ax.scatter(xx,vals[j],s=30,color=RATS[i],edgecolor="white",lw=.5,zorder=4)
            ax.scatter(np.arange(2)+(i-1)*.125,np.median(vals[ix],axis=0),s=69,marker='D',
                       color=RATS[i],edgecolor="white",lw=1.25,zorder=5)
        for j in [0,1]:
            q1,med,q3 = np.percentile(vals[:,j],[25,50,75],method='hazen')
            left = j+(-.36 if j==0 else .23)
            ax.add_patch(Rectangle((left,q1),.13,q3-q1,fc='#dce7eb',ec=INK,lw=1))
            ax.plot([left,left+.13],[med,med],c=INK,lw=2.1)
        ax.set(xlim=(-.48,1.48),ylabel=unit)
        ax.set_xticks([0,1],LABELS)
        ax.set_title(title,weight='bold',fontsize=13,pad=12)
        ax.margins(y=.12)
    fig.text(.052,.062,"低频为 2–8 Hz，高频为 100–200 Hz。不同方向的记录脑区和触发次数均不同，ITPC 差值已减去相同事件数的替代均值。",color=SUB)
    finish(fig,out,'paired_effects')

def bla_summary(out):
    """Display MATLAB counts for paired nulls and the independent PAC analysis."""
    data = records(out/'bla_hpc_counts.csv')
    counts = {(x['group'], x['measure']): x for x in data}
    n = int(counts['all','erp_max']['total'])
    labels = [('erp_max','ERP · 全时间轴'), ('spectrum_max','ERP 频谱 · 全频轴'),
              ('power_spw','功率 · 2–8 Hz'), ('power_ripple','功率 · 100–200 Hz'),
              ('itpc_spw','ITPC · 2–8 Hz'), ('itpc_ripple','ITPC · 100–200 Hz'),
              ('pac_roi','dPAC · 显著簇交叠'), ('pac_peak_roi','dPAC · 全图峰值落入')]
    fig = plt.figure(figsize=(12,8))
    fig.text(.055,.935,'BLA 与海马的跨区关联',fontsize=21,weight='bold')
    fig.text(.055,.88,f'NREM   /   {n} 个 session   /   前六行以 BLA ripple 峰为零点，后两行使用连续信号',fontsize=12,color=SUB)
    ax = fig.add_axes([.05,.20,.90,.62])
    ax.set(xlim=(0,100),ylim=(7.7,-1.15))
    ax.axis('off')
    for x,title in zip([23,33,43,76,85,94],['随机','时移','共同','Rat08','Rat10','Rat11']):
        ax.text(x,-.85,title,ha='center',color=SUB)
    ax.text(59,-.85,'共同达标比例',ha='center',color=SUB)
    for i,(key,label) in enumerate(labels):
        pac = key.startswith('pac')
        col = '#775498' if pac else '#087377'
        field = 'first' if pac else 'both'
        row = counts['all',key]
        if i in [2,4,6]:
            ax.axhline(i-.5,color='#c7d3db',lw=.7)
        ax.text(.3,i,label,va='center',weight='bold',color=INK)
        if pac:
            ax.text(28,i,'独立统计',ha='center',va='center',color=SUB)
        else:
            for x,f in [(23,'first'),(33,'second')]:
                ax.text(x,i,row[f],ha='center',va='center')
        ax.text(43,i,row[field],ha='center',va='center',color=col,weight='bold',fontsize=13)
        for length,fill in [(1,'#e7eef0'),(int(row[field])/n,col)]:
            ax.add_patch(Rectangle((48,i-.14),length*22,.28,fc=fill,ec='none'))
        for x,rat in zip([76,85,94],['Rat08','Rat10','Rat11']):
            cell = counts[rat,key]
            ax.text(x,i,cell[field]+'/'+cell['total'],ha='center',va='center',color=col)
    fig.text(.055,.145,'共同指同一 session 在两种对照下均达标。右侧按动物列出达标数 / 记录数。dPAC 各列为单独计数。',color=SUB)
    fig.text(.055,.103,'ERP 与频谱使用全轴最大统计量 P < 0.05。功率和 ITPC 要求 Z ≥ 5 的正簇与指定频带及 ±100 ms 窗口交叠。',color=SUB)
    fig.text(.055,.061,'dPAC 区域为 BLA 2–8 Hz 相位 × 海马 100–200 Hz 振幅。分别统计显著簇与区域交叠、全图最大 t 落入区域的记录数。',color=SUB)
    finish(fig,out,'bla_hpc_summary')

if __name__ == "__main__":
    root = Path(sys.argv[1])
    table = records(root/'metrics.csv')
    if (root/'bla_hpc_counts.csv').exists():
        bla_summary(root)
    matrix(table,root)
    profiles(root)
    effects(table,root)
