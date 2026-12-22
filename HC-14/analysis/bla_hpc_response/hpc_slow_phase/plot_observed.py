"""Plot the verified observed MATLAB arrays independently of any shift count."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.io import loadmat

folder=Path(sys.argv[1])
a=loadmat(folder/'observed.mat',simplify_cells=True)
colors=['#008078','#c06329','#7c57b0','#172f41']
plt.rcParams.update({'font.family':['DejaVu Sans','Hiragino Sans GB','Heiti SC'],
                    'font.size':10,'text.color':colors[-1],'axes.labelcolor':colors[-1],
                    'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#93a8b2',
                    'xtick.color':'#456378','ytick.color':'#456378','axes.unicode_minus':False})
fig=plt.figure(figsize=(14,9))
grid=fig.add_gridspec(2,6,left=.078,right=.967,top=.79,bottom=.15,wspace=.88,hspace=.66)
fig.text(.044,.943,'BLA ripple 附近的海马场电位与低频相位',fontsize=20,weight='bold')
fig.text(.044,.893,'29 个 session   /   NREM   /   仅展示真实观测值。每只鼠内各 session 等权，深色线为三只鼠的平均值。',fontsize=11)
for j,name in enumerate(['Rat08','Rat10','Rat11','三鼠平均']):
    fig.text(.045+.134*j,.844,'━  '+name,color=colors[j],weight='bold',fontsize=11)

def traces(ax,x,vals):
    """Render individual rats and their equally weighted profile."""
    for y,c in zip(vals,colors):
        ax.plot(x,y,lw=1.15,c=c,alpha=.86)
    ax.plot(x,vals.mean(0),lw=2.05,c=colors[-1])
    ax.grid(axis='y',alpha=.18)
    ax.margins(x=0,y=.13)

for j,(lab,label) in enumerate([('A    海马 ERP','平均电位 (ADC)'),('B    2–8 Hz 功率','NREM 标准差'),('C    2–8 Hz ITPC','相位一致性')]):
    ax=fig.add_subplot(grid[0,j*2:j*2+2])
    ax.set_title(lab,loc='left',weight='bold',pad=10)
    ax.axvspan(-100,100,color='#e5f1f1')
    ax.axvline(0,c='#607985',ls=':',lw=1)
    traces(ax,a['ms'] if j else a['t'],a['roi'][:,j-1] if j else a['waves'])
    ax.set(xlabel='距 BLA ripple 峰值 (ms)',ylabel=label,xticks=[-600,-300,0,300,600])
for j,g in enumerate(['全部事件','孤立事件']):
    ax=fig.add_subplot(grid[1,3*j:3*j+3])
    ax.set_title(('D' if not j else 'E')+'    海马 1.5–4 Hz 相位与 BLA ripple 发生率  ·  '+g,loc='left',weight='bold',pad=10)
    ax.axhline(1,c='#637c89',ls='--',lw=1)
    ax.axvline(180,c='#607985',ls=':',lw=1)
    z=a['curves'][:,j,1,:]
    traces(ax,np.r_[-10.,a['deg'].astype(float),370.],np.c_[z[:,-1],z,z[:,0]])
    ax.set(xlim=(0,360),ylim=(.52,1.58),xticks=[0,90,180,270,360],xlabel='海马相位 (°)',ylabel='占用时间校正后的相对发生率')
fig.text(.044,.06,'上排阴影为 ±100 ms。下排 0° 为波峰，180° 为波谷，水平虚线为按相位占用时间预期的发生率。孤立事件要求 ±50 ms 内无海马 ripple 峰。')
fig.text(.044,.027,'上排纳入 33,600 个事件。下排剔除连续片段边缘后纳入 32,304 个事件，其中 30,480 个为孤立事件。图中不包含时移对照或显著性检验。',color='#456378')
for ext in ['png','svg']:
    fig.savefig(folder/('observed.'+ext),dpi=180,facecolor='white')
