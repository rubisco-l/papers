"""Plot paired raw/filtered traces in events.csv order. Argument: result directory."""
import csv
import sys
import hashlib
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

out = Path(sys.argv[1])
rows = list(csv.DictReader((out/'events.csv').open()))
x = np.loadtxt(out/'traces.csv',delimiter=',')
t = x[:,0]
assert x.shape==(375,13) and t[187]==0 and np.allclose(np.diff(t),.8)
plt.rcParams.update({'pdf.fonttype':42,'font.size':11,'text.color':'#233444'})
fig,axes=plt.subplots(4,3,figsize=(14,8.3))
fig.subplots_adjust(left=.134,right=.98,top=.83,bottom=.144,wspace=.12,hspace=.18)
fig.text(.036,.94,'Ripple waveforms',weight='bold',size=21)
fig.text(.98,.944,rows[0]['session']+'    /    Single events',ha='right',size=12)
for j,title in enumerate(['NREM','REM','RUN']):
    axes[0,j].set_title(title,size=15,weight='bold',pad=12)
for i,r in enumerate(rows):
    group,j=divmod(i,3)
    color=['#C93B47','#2267AD'][group]
    start,peak,end=[float(r[k+'_s']) for k in ['start','peak','stop']]
    a,b=(start-peak)*1000,(end-peak)*1000
    assert a<=0<=b and np.isclose(b-a,float(r['duration_ms']))
    for k in range(2):
        ax=axes[group*2+k,j]
        pos=ax.get_position()
        if group==1:
            ax.set_position([pos.x0,pos.y0-.04,pos.width,pos.height])
        y=x[:,1+2*i+k]
        span=[1150,270][k]
        mid=(max(y)+min(y))/2
        assert np.ptp(y)<span
        ax.set(xlim=(-150,150),ylim=(mid-span/2,mid+span/2))
        ax.axvspan(a,b,color=color,alpha=.11,lw=0)
        ax.axvline(0,c='#81909a',lw=.75,ls=(0,(3,3)))
        ax.plot(t,y,c=color if k else '#161b20',lw=1.05)
        ax.spines[:].set_visible(False)
        ax.set_yticks([])
        ax.set_xticks([])
        if not j:
            if not k:
                ax.text(-.39,.95,r['region'],transform=ax.transAxes,color=color,size=17,weight='bold')
            ax.text(-.39,.65,'Raw LFP' if not k else '100–%s Hz'%r['high_hz'],transform=ax.transAxes,size=11)
            scale=[200,50][k]
            ax.plot([-159,-159],[mid-scale/2,mid+scale/2],color='#233444',lw=1.6,clip_on=False)
            ax.text(-167,mid,str(scale)+' µV',ha='right',va='center',size=10)
        if k:
            ax.spines['bottom'].set_visible(True)
            ax.spines['bottom'].set_color('#BDCAD1')
            ax.set_xticks(np.arange(-150,151,50))
            ax.tick_params(axis='x',colors='#526575',labelsize=9,length=3)
fig.text(.557,.043,'Time from ripple trough (ms)',ha='center',size=12,weight='bold')
fig.text(.557,.012,'Shading marks detected onset to offset. Each panel shows an independent event.',ha='center',size=10)
for ext in ('png','pdf'):
    fig.savefig(out/('waveforms.'+ext),dpi=300,bbox_inches='tight',pad_inches=.25)
(out/'plot_sha256.txt').write_text(hashlib.sha256(Path(__file__).read_bytes()).hexdigest()+'  draw.py\n')
